#!/usr/bin/env python3
"""Calculate weak-probe TE/TM electroabsorption for InP-based quantum wells."""

import argparse
import csv
import json
from dataclasses import asdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from BasicMQWDesign import (
    DEVICE_LOSS_KEYS,
    design_default,
    load_design_input_sections,
    load_design_json,
    make_algainas,
    strain_parallel,
)
from CriticalFilmStress import film_stress_gpa
from eam import absorption_spectrum, track_states
from eam_junction import inp_depletion
from eam_open import open_spectrum
from json_utils import json_safe
from kp_solver import build_profile_from_design, material_from_dict
from spectrum_io import write_rows_csv


def build_arg_parser():
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group()
    source.add_argument("--design-input", type=Path)
    source.add_argument("--design-json", type=Path)
    p.add_argument(
        "--eg-bowing-c0-eV",
        type=float,
        help="Override AlGaInAs C0 [eV] in --design-input (0 disables surface bowing)",
    )
    p.add_argument(
        "--sch-nm", type=float, help="Thickness of each lattice-matched AlGaInAs SCH"
    )
    p.add_argument(
        "--sch-al", type=float, help="Al mole fraction of both SCH layers on InP"
    )
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--fields-kv-cm", type=float, nargs="+", help="Signed growth-axis fields"
    )
    mode.add_argument("--vf-csv", type=Path, help="Columns: voltage_V,field_kV_cm")
    mode.add_argument("--vbi-V", dest="vbi", type=float)
    mode.add_argument(
        "--inp-doping-cm3",
        type=float,
        nargs=2,
        metavar=("ND", "NA"),
        help="Depleted InP p-i-n with n- and p-side concentrations at the SCHs [cm^-3]",
    )
    p.add_argument(
        "--voltages-V",
        type=float,
        nargs="+",
        help="Exact quasi-static terminal voltages to evaluate in a voltage mode",
    )
    p.add_argument(
        "--solver",
        choices=("confined", "open"),
        help="Open SCH leads for --inp-doping-cm3, confined states otherwise",
    )
    p.add_argument(
        "--save-wavefunctions",
        action="store_true",
        help="Save open e1 and HH1 complex envelopes on the MQW grid (NPZ)",
    )
    p.add_argument(
        "--depletion-nm", type=float, help="Effective voltage drop thickness (+z field)"
    )
    p.add_argument("--dc-V", dest="dc", type=float, default=-0.75)
    p.add_argument("--vpp", type=float, default=1.5)
    p.add_argument("--calibration", type=Path, help="EAM absorption calibration JSON")
    p.add_argument(
        "--fwhm-meV",
        type=float,
        help="Residual Gaussian FWHM (default 12 meV, or the spectral calibration)",
    )
    p.add_argument(
        "--exciton-model",
        choices=("fixed", "variational"),
        default="fixed",
        help="Fixed shifted spectrum (default) or field-dependent open e1-HH1 excitons",
    )
    p.add_argument("--binding-meV", type=float, help="Fixed model only (default 7)")
    p.add_argument(
        "--exciton-weight-meV", type=float, help="Fixed model only (default 10)"
    )
    p.add_argument("--dz-nm", type=float, default=0.1)
    p.add_argument("--kt-max-nm", type=float, default=0.5)
    p.add_argument("--kt-points", type=int, default=81)
    p.add_argument(
        "--electron-states",
        type=int,
        help="Override automatic field-dependent search size",
    )
    p.add_argument(
        "--hole-states", type=int, help="Override automatic field-dependent search size"
    )
    p.add_argument("--wavelength-min-nm", type=float, default=1240)
    p.add_argument("--wavelength-max-nm", type=float, default=1360)
    p.add_argument("--wavelength-points", type=int, default=241)
    p.add_argument(
        "--gamma",
        type=float,
        help="Total optical confinement in all wells (fraction, e.g. 0.05)",
    )
    p.add_argument(
        "--length-um",
        type=float,
        help="Device length along the waveguide in micrometres",
    )
    p.add_argument(
        "--background-loss-cm",
        type=float,
        default=0.0,
        help="Distributed background loss in cm^-1",
    )
    p.add_argument(
        "--input-coupling-loss-db",
        type=float,
        help="Si to III-V input transition loss in dB (default 0)",
    )
    p.add_argument(
        "--output-coupling-loss-db",
        type=float,
        help="III-V to Si output transition loss in dB (default 0)",
    )
    p.add_argument(
        "--common-loss-db",
        type=float,
        help="Other lumped device loss excluding input and output coupling, in dB (default 0)",
    )
    p.add_argument(
        "--report-reference-il",
        action="store_true",
        help="Also report TE IL with the calibration's reference offset instead of design losses",
    )
    p.add_argument("--dynamic-er-target-db", type=float)
    p.add_argument("--static-er-target-db", type=float)
    p.add_argument(
        "--max-il-db", type=float, help="Maximum ON loss including lumped device losses"
    )
    p.add_argument("--well-widths-nm", type=float, nargs="+")
    p.add_argument("--out-dir", type=Path, default=Path("out/eam"))
    return p


def _operating_rows(args, design):
    if (args.vbi is None) != (args.depletion_nm is None):
        raise ValueError("--vbi-V and --depletion-nm must be supplied together")
    if args.vbi is None and args.vf_csv is None and args.inp_doping_cm3 is None:
        if args.voltages_V:
            raise ValueError("--voltages-V requires a voltage-to-field model")
        return [
            dict(voltage_V=None, field_kV_cm=f)
            for f in sorted(set(args.fields_kv_cm or [0.0, 30.0, 60.0]))
        ]
    voltages = dict.fromkeys(
        args.voltages_V or [args.dc + args.vpp / 2, args.dc - args.vpp / 2, -0.75, -5.0]
    )
    if max(voltages) > 0:
        raise ValueError("The depletion model requires nonpositive terminal voltages")
    if args.inp_doping_cm3 is not None:
        if design is None:
            raise ValueError("InP depletion requires the layer design")
        return inp_depletion(design, args.inp_doping_cm3, voltages)
    if args.vbi is not None:
        if args.vbi <= 0 or args.depletion_nm <= 0:
            raise ValueError(
                "Built-in voltage and depletion thickness must be positive"
            )
        return [
            dict(voltage_V=v, field_kV_cm=1e4 * (args.vbi - v) / args.depletion_nm)
            for v in voltages
        ]
    with args.vf_csv.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if not {"voltage_V", "field_kV_cm"} <= set(reader.fieldnames or ()):
            raise ValueError("V-F table requires voltage_V and field_kV_cm columns")
        table = sorted(
            (float(row["voltage_V"]), float(row["field_kV_cm"])) for row in reader
        )
    if len(table) < 2 or not np.isfinite(table).all():
        raise ValueError("V-F table needs at least two finite rows")
    voltage, field = np.array(table).T
    if np.any(np.diff(voltage) == 0):
        raise ValueError("V-F table voltages must be unique")
    return [
        dict(
            voltage_V=v,
            field_kV_cm=float(np.interp(v, voltage, field))
            if voltage[0] <= v <= voltage[-1]
            else None,
        )
        for v in voltages
    ]


def operating_points(args, design=None):
    """Voltage and MQW mean field pairs, retaining the original public API."""
    return [(r["voltage_V"], r["field_kV_cm"]) for r in _operating_rows(args, design)]


def load_scale(path):
    if path is None:
        return None
    data = json.loads(path.read_text())
    for key in ("source", "scale_cm", "field_min_kv_cm", "field_max_kv_cm"):
        if key not in data:
            raise ValueError(f"Missing EAM calibration parameter {key}")
    lo, hi, scale = (
        float(data[k]) for k in ("field_min_kv_cm", "field_max_kv_cm", "scale_cm")
    )
    if not (
        isinstance(data["source"], str)
        and data["source"].strip()
        and np.isfinite([lo, hi, scale]).all()
        and lo <= hi
        and scale > 0
    ):
        raise ValueError("Invalid EAM scale, field range or source")
    if "reference_offset_dB" in data:
        offset = float(data["reference_offset_dB"])
        if not np.isfinite(offset) or offset < 0:
            raise ValueError("Invalid reference loss in EAM calibration")
        data["reference_offset_dB"] = offset
    if "edge_shift_meV" in data or "fwhm_meV" in data:
        if not {"edge_shift_meV", "fwhm_meV"} <= data.keys():
            raise ValueError("A spectral calibration needs both edge shift and FWHM")
        shift, width = float(data["edge_shift_meV"]), float(data["fwhm_meV"])
        if not np.isfinite([shift, width]).all() or width <= 0:
            raise ValueError("Invalid optical edge shift or FWHM")
        data.update(edge_shift_meV=shift, fwhm_meV=width)
    return dict(data, scale_cm=scale, field_min_kv_cm=lo, field_max_kv_cm=hi)


def reference_offset(calibration, args):
    """The optional reference comparison is independent of the design loss budget."""
    if not args.report_reference_il:
        return None
    if (
        calibration
        and "reference_offset_dB" in calibration
        and calibration.get("polarization") == "TE"
        and calibration.get("wavelength_nm") == 1300
        and calibration.get("length_um") == args.length_um
        and calibration.get("gamma_wells") == args.gamma
        and calibration.get("solver") == args.solver
        and calibration.get("exciton_model") == args.exciton_model
        and not args.background_loss_cm
    ):
        return calibration["reference_offset_dB"]
    raise ValueError(
        "--report-reference-il requires a 1300 nm TE reference offset, matching "
        "length, confinement, solver and exciton model, and zero background loss"
    )


def fixed_loss_db(args):
    """Power loss across both transitions and other length-independent elements."""
    return sum(getattr(args, key) or 0.0 for key in DEVICE_LOSS_KEYS)


def propagation_db_per_mm(alpha, args):
    """Distributed waveguide loss only, from well absorption in cm^-1."""
    return 10 / np.log(10) * 0.1 * (args.gamma * alpha + args.background_loss_cm)


def device_metrics(losses, args):
    """Convert propagation rates to dB before adding the fixed loss once to IL."""
    on, off = args.dc + args.vpp / 2, args.dc - args.vpp / 2
    pairs = {"dynamic_er": (on, off), "static_er": (-0.75, -5.0)}
    rates = {
        name: losses[b] - losses[a] if a in losses and b in losses else None
        for name, (a, b) in pairs.items()
    }
    rates["on_il"] = losses.get(on)
    values = {
        key: (
            rate * args.length_um / 1000
            if args.length_um is not None and rate is not None
            else None
        )
        for key, rate in rates.items()
    }
    fixed = fixed_loss_db(args)
    propagation_on = values["on_il"]
    if propagation_on is not None:
        values["on_il"] = propagation_on + fixed
    targets = {
        "dynamic_er": args.dynamic_er_target_db,
        "static_er": args.static_er_target_db,
    }
    meets = {
        k: values[k] >= t if t is not None and values[k] is not None else None
        for k, t in targets.items()
    }
    meets["on_il"] = (
        values["on_il"] <= args.max_il_db
        if values["on_il"] is not None and args.max_il_db is not None
        else None
    )
    requested = [(rates[k], t) for k, t in targets.items() if t is not None]
    minimum = None
    if requested and all(r is not None and r > 0 for r, _ in requested):
        minimum = max(1000 * t / r for r, t in requested)
    return {
        "dB_per_mm": rates,
        "dB": values,
        "propagation_on_il_dB": propagation_on,
        "fixed_loss_dB": fixed,
        "meets_target": meets,
        "minimum_length_um": minimum,
        "il_at_minimum_length_db": (
            minimum * rates["on_il"] / 1000 + fixed
            if minimum is not None and rates["on_il"] is not None
            else None
        ),
    }


def _solve_fields(profile, wavelength, points, kwargs, calibration, solve, waves):
    curves = {}
    previous = None
    previous_field = None
    for f in sorted({f for _, f in points if f is not None}):
        if (
            calibration
            and not calibration["field_min_kv_cm"]
            <= f
            <= calibration["field_max_kv_cm"]
        ):
            curves[f] = (
                None,
                None,
                "Field outside the supplied absorption calibration",
            )
            continue
        spectrum, info, vectors, valid = solve(profile, wavelength, f, **kwargs)
        if waves is not None:
            waves[f] = vectors
        if previous is not None:
            track_states(previous, vectors, profile.dz_nm, info)
            info["previous_field_kV_cm"] = previous_field
        previous_field = f
        previous = vectors
        reason = (
            None if valid else "Insufficient confined-state coverage across the wells"
        )
        if calibration:
            spectrum *= calibration["scale_cm"]
        curves[f] = (spectrum, info, reason)
    return curves


def write_poles(results, directory):
    """Per-well pole diagnostics, separate from maxima of the optical spectrum."""
    rows = []
    for point in results:
        info = point.get("zone_center")
        if not info:
            continue
        for el, hh, tr in zip(info["electron"], info["hole"], info["transitions"]):
            row = dict(
                voltage_V=point["voltage_V"],
                field_kV_cm=point["field_kV_cm"],
                well=tr["well"],
                e1_hh1_eV=tr["energy_eV"],
                pair_escape_fwhm_meV=tr["escape_fwhm_meV"],
            )
            for band, state in (("e1", el), ("hh1", hh)):
                for key in (
                    "energy_eV",
                    "relative_to_well_center_meV",
                    "escape_fwhm_meV",
                    "lifetime_ps",
                    "well_fraction",
                    "residual_eV",
                ):
                    row[f"{band}_{key}"] = state[key]
            rows.append(row)
    if rows:
        write_rows_csv(rows, directory / "poles.csv")


def write_excitons(results, directory, calibration):
    """Keep component strengths in raw absorption units, even for calibrated runs."""
    rows, sweep = [], []
    for point in results:
        if point["status"] != "evaluated":
            continue
        coord = {k: point[k] for k in ("voltage_V", "field_kV_cm")}
        states = point["zone_center"]["excitons"]
        rows.extend({**coord, **x} for x in states)
        total = point["absorption_at_1300"]["TE"]
        if calibration:
            total /= calibration["scale_cm"]
        signal = sum(x["TE_1300_au"] for x in states)
        lifetimes = [x["dissociation_lifetime_ps"] for x in states]
        sweep.append(
            dict(
                **coord,
                **{
                    f"mean_{k}": np.mean([x[k] for x in states])
                    for k in (
                        "binding_meV",
                        "radius_nm",
                        "exciton_nm",
                        "overlap_sq",
                        "oscillator_proxy_nm2_inv",
                        "dissociation_fwhm_meV",
                        "dissociation_rate_ps_inv",
                    )
                },
                median_dissociation_lifetime_ps=(
                    np.median(lifetimes) if None not in lifetimes else None
                ),
                wells_width_ge_binding=sum(
                    x["width_over_binding"] >= 1 for x in states
                ),
                TE_1300_au=total,
                TE_1300_exciton_au=signal,
                TE_1300_continuum_au=total - signal,
            )
        )
    if rows:
        ref = min(sweep, key=lambda r: abs(r["field_kV_cm"]))
        strength = ref["mean_oscillator_proxy_nm2_inv"]
        for row in sweep:
            row["reference_field_kV_cm"] = ref["field_kV_cm"]
            row["oscillator_relative"] = (
                row["mean_oscillator_proxy_nm2_inv"] / strength if strength else None
            )
        write_rows_csv(rows, directory / "excitons.csv")
        write_rows_csv(sweep, directory / "exciton_summary.csv")


def write_field_response(results, args, unit, offset, directory):
    """Apply the declared optical overlap and length to the 1300 nm field sweep."""
    field_rows = [
        {
            "voltage_V": p["voltage_V"],
            "field_kV_cm": p["field_kV_cm"],
            "status": p["status"],
            f"alpha_TE_{unit}": p.get("absorption_at_1300", {}).get("TE"),
        }
        for p in sorted(
            results, key=lambda p: (p["field_kV_cm"] is None, p["field_kV_cm"])
        )
    ]
    with_device = args.gamma is not None and args.length_um is not None
    fig, axes = plt.subplots(
        2 if with_device else 1, 1, squeeze=False, sharex=True, layout="constrained"
    )
    ax = axes[0, 0]
    ax.plot(
        [p["field_kV_cm"] for p in field_rows],
        [p[f"alpha_TE_{unit}"] for p in field_rows],
        "o-",
    )
    ax.set(
        ylabel=f"TE well absorption ({unit})",
        title="TE absorption at 1300 nm",
    )
    ax.grid(alpha=0.2)
    if with_device:
        calibrated = unit == "cm-1"
        fixed = fixed_loss_db(args)
        key = "device_TE_loss_dB" if calibrated else "well_TE_weighted_absorption_au_cm"
        for row in field_rows:
            alpha = row[f"alpha_TE_{unit}"]
            if not calibrated:
                row[key] = (
                    args.gamma * alpha * args.length_um * 1e-4
                    if alpha is not None
                    else None
                )
                continue
            propagation = (
                propagation_db_per_mm(alpha, args) * args.length_um / 1000
                if alpha is not None
                else None
            )
            row["propagation_TE_loss_dB"] = propagation
            row[key] = propagation + fixed if propagation is not None else None
            if offset is not None:
                row["reference_TE_IL_dB"] = (
                    propagation + offset if propagation is not None else None
                )
        device_ax = axes[1, 0]
        device_ax.plot(
            [r["field_kV_cm"] for r in field_rows],
            [r[key] for r in field_rows],
            "o-",
            label="Device IL",
        )
        if calibrated and fixed:
            device_ax.plot(
                [r["field_kV_cm"] for r in field_rows],
                [r["propagation_TE_loss_dB"] for r in field_rows],
                "--",
                label="Propagation only",
            )
            device_ax.legend()
        device_ax.set(
            title=f"All wells Γ = {args.gamma:.2%}, L = {args.length_um:g} µm",
            ylabel="Device IL (dB)" if calibrated else "Γ L α$_{well}$ (a.u. cm)",
        )
        device_ax.grid(alpha=0.2)
    axes[-1, 0].set_xlabel("MQW field (kV/cm)")
    write_rows_csv(field_rows, directory / "field_1300nm.csv")
    fig.savefig(directory / "field_1300nm.png", dpi=160)
    plt.close(fig)


def evaluate(design, args, calibration, directory):
    offset = reference_offset(calibration, args)
    if args.sch_nm is not None:
        design = dict(
            design,
            sch={
                "n_nm": args.sch_nm,
                "p_nm": args.sch_nm,
                "material": asdict(
                    make_algainas(
                        args.sch_al, eg_bowing_c0_eV=design.get("eg_bowing_c0_eV", 0.0)
                    )
                ),
            },
        )
    bias_rows = _operating_rows(args, design)
    points = [(r["voltage_V"], r["field_kV_cm"]) for r in bias_rows]
    profile = build_profile_from_design(design, args.dz_nm)
    wavelength = np.unique(
        np.r_[
            np.linspace(
                args.wavelength_min_nm, args.wavelength_max_nm, args.wavelength_points
            ),
            1300.0,
        ]
    )
    target = np.searchsorted(wavelength, 1300.0)
    kwargs = dict(
        wells=design["wells"],
        kt_max=args.kt_max_nm,
        kt_points=args.kt_points,
        fwhm_meV=args.fwhm_meV,
        binding_meV=args.binding_meV,
        exciton_weight_meV=args.exciton_weight_meV,
    )
    solve = open_spectrum if args.solver == "open" else absorption_spectrum
    if args.solver == "open":
        kwargs["exciton_model"] = args.exciton_model
        if calibration and "edge_shift_meV" in calibration:
            kwargs["edge_shift_meV"] = calibration["edge_shift_meV"]
    if args.solver == "confined":
        kwargs.update(
            barrier_nm=design["barrier_nm"],
            electron_states=args.electron_states,
            hole_states=args.hole_states,
        )
    unit = "cm-1" if calibration else "a.u."
    waves = {} if args.save_wavefunctions else None
    curves = _solve_fields(
        profile, wavelength, points, kwargs, calibration, solve, waves
    )

    fig, ax = plt.subplots(layout="constrained")
    # For long sweeps encode the field continuously instead of covering
    # the spectrum with a legend entry for every operating point.
    colors = None
    if len(curves) > 8:
        colors = plt.cm.ScalarMappable(
            plt.Normalize(min(curves), max(curves)), "viridis"
        )
    results, rows, omitted = [], [], []
    modal_losses = {"TE": {}, "TM": {}}
    for voltage, f in points:
        label = f"{voltage:g} V" if voltage is not None else ""
        reason = "Voltage outside V-F table"
        item = {"voltage_V": voltage, "field_kV_cm": f}
        if f is not None:
            spectrum, info, reason = curves[f]
            item["zone_center"] = info
            # Move an open matching plane into the same SCH, preserving the
            # physical barriers. The legacy box uses the outer-barrier check.
            if (
                voltage == -5
                and reason is None
                and (args.solver == "confined" or profile.sch_layers is not None)
            ):
                if args.solver == "open":
                    pad = min(5.0, *(t for _, t in profile.sch_layers))
                    check, _, _, covered = solve(
                        profile, np.array([1300.0]), f, pad_nm=pad, **kwargs
                    )
                    key = "sch_match_relative_change"
                else:
                    wider = build_profile_from_design(
                        design, args.dz_nm, outer_barrier_nm=1.25 * design["barrier_nm"]
                    )
                    check, _, _, covered = solve(wider, np.array([1300.0]), f, **kwargs)
                    key = "outer_barrier_relative_change"
                check *= calibration["scale_cm"] if calibration else 1
                sensitivity = abs(check[:, 0] - spectrum[:, target]) / np.maximum(
                    np.maximum(check[:, 0], spectrum[:, target]), 1e-30
                )
                item[key] = sensitivity
                if not covered or max(sensitivity) > 0.1:
                    reason = (
                        "1300 nm absorption sensitive to outer boundary or confinement"
                    )
        item["status"] = reason or "evaluated"
        results.append(item)
        if reason:
            omitted.append(f"{label or str(f) + ' kV/cm'}: {reason}")
            continue
        label = f"{label} ({f:g} kV/cm)" if label else f"{f:g} kV/cm"
        color = colors.to_rgba(f) if colors else None
        (line,) = ax.plot(wavelength, spectrum[0], label=label, color=color)
        ax.plot(
            1300,
            spectrum[0, target],
            "o",
            ms=3 if colors else 5,
            color=line.get_color(),
        )
        item["absorption_at_1300"] = dict(zip(("TE", "TM"), spectrum[:, target]))
        for wl, te, tm in zip(wavelength, *spectrum):
            rows.append(
                {
                    "voltage_V": voltage,
                    "field_kV_cm": f,
                    "wavelength_nm": wl,
                    f"alpha_TE_{unit}": te,
                    f"alpha_TM_{unit}": tm,
                }
            )
        if calibration and voltage is not None and args.gamma is not None:
            for pol, value in item["absorption_at_1300"].items():
                modal_losses[pol][voltage] = propagation_db_per_mm(value, args)

    directory.mkdir(parents=True, exist_ok=True)
    ax.axvline(1300, color="gray", linestyle="--", linewidth=0.8)
    ax.set(xlabel="Wavelength (nm)", ylabel=f"TE well absorption ({unit})")
    if rows and colors:
        fig.colorbar(colors, ax=ax, label="MQW field (kV/cm)")
    elif rows:
        ax.legend()
    if omitted:
        ax.set_title("\n".join(omitted), fontsize=8, wrap=True)
    fig.savefig(directory / "te_absorption.png", dpi=150)
    plt.close(fig)
    write_field_response(results, args, unit, offset, directory)
    if waves:
        np.savez_compressed(
            directory / "wavefunctions.npz",
            z_nm=profile.z_nm[profile.layer_kind != "sch"],
            field_kV_cm=list(waves),
            electron=np.stack([w["electron"] for w in waves.values()]),
            hh=np.stack([w["hole"] for w in waves.values()]),
        )
    if rows:
        write_rows_csv(rows, directory / "spectrum.csv")
    else:
        (directory / "spectrum.csv").write_text(
            f"voltage_V,field_kV_cm,wavelength_nm,alpha_TE_{unit},alpha_TM_{unit}\n"
        )
    amplitudes = {
        p["voltage_V"]: p["absorption_at_1300"]
        for p in results
        if "absorption_at_1300" in p and p["voltage_V"] is not None
    }
    pairs = {
        "dynamic": (args.dc + args.vpp / 2, args.dc - args.vpp / 2),
        "static": (-0.75, -5.0),
    }
    differences = {
        name: {pol: amplitudes[b][pol] - amplitudes[a][pol] for pol in ("TE", "TM")}
        if a in amplitudes and b in amplitudes
        else None
        for name, (a, b) in pairs.items()
    }
    first = results[0].get("absorption_at_1300")
    if first:
        for point in results:
            if "absorption_at_1300" in point:
                point["delta_from_first_at_1300"] = {
                    pol: point["absorption_at_1300"][pol] - first[pol] for pol in first
                }
    # Older computed designs can contain undefined transitions or infinite critical thickness.
    design_metadata = json.loads(json.dumps(design), parse_constant=lambda value: None)
    result = {
        "model": "300 K weak-probe MQW QCSE; no bulk FK",
        "unit": unit,
        "temperature_K": 300,
        "design": design_metadata,
        "calibration": calibration,
        "settings": {
            k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()
        },
        "voltage_pairs_V": pairs,
        "delta_absorption_at_1300": differences,
        "solver": kwargs,
        "points": results,
        "device": {
            pol: device_metrics(losses, args) for pol, losses in modal_losses.items()
        },
    }
    on_il = result["device"]["TE"]["propagation_on_il_dB"]
    if offset is not None and on_il is not None:
        result["device"]["TE"]["reference_on_il_dB"] = on_il + offset
    if args.exciton_model == "variational":
        result["model"] += (
            "; variational direct e1-HH1 1s (TE only); constant Bloch dipole; "
            "independent tunneling widths and residual Gaussian broadening"
        )
        write_excitons(results, directory, calibration)
    else:
        result["model"] += "; fixed exciton binding and weight"
    if args.solver == "open":
        result["model"] += (
            "; outgoing Airy leads; local open spectral functions; "
            "parabolic in-plane HH/LH; e1/HH1 complex poles at kt=0"
        )
        write_poles(results, directory)
    if args.inp_doping_cm3 is not None:
        result["junction"] = bias_rows
        write_rows_csv(result["junction"], directory / "fields_by_layer.csv")
    if profile.sch_layers is not None:
        n_sch, p_sch = profile.sch_layers
        layers = []
        for kind, material, count, thickness in (
            ("n_sch", n_sch[0], 1, n_sch[1]),
            (
                "well",
                material_from_dict(design["well"]),
                design["wells"],
                design["well_nm"],
            ),
            (
                "barrier",
                material_from_dict(design["barrier"]),
                design["wells"] + 1,
                design["barrier_nm"],
            ),
            ("p_sch", p_sch[0], 1, p_sch[1]),
        ):
            strain = strain_parallel(material)
            stress = film_stress_gpa(strain, material.C11_GPa, material.C12_GPa)
            layers.append(
                dict(
                    kind=kind,
                    material=material.name,
                    count=count,
                    thickness_nm=thickness,
                    strain=strain,
                    stress_GPa=stress,
                    stress_thickness_N_m=count * thickness * stress,
                )
            )
        result["field_region"] = dict(
            model=(
                "constant displacement through n-SCH / MQW / p-SCH (+z), MQW mean field"
                if args.solver == "open"
                else "uniform field through n-SCH / MQW / p-SCH (+z)"
            ),
            total_nm=profile.total_nm,
            wells_total_nm=profile.active_nm,
            mqw_total_nm=profile.total_nm - n_sch[1] - p_sch[1],
            layers=layers,
            mqw_stress_thickness_N_m=sum(
                r["stress_thickness_N_m"]
                for r in layers
                if r["kind"] in ("well", "barrier")
            ),
            stress_thickness_N_m=sum(r["stress_thickness_N_m"] for r in layers),
        )
    (directory / "summary.json").write_text(
        json.dumps(json_safe(result), indent=2, allow_nan=False)
    )
    return result


def validate(args):
    if args.exciton_model == "variational":
        if args.solver != "open":
            raise ValueError("Variational excitons require --solver open")
        if args.binding_meV is not None or args.exciton_weight_meV is not None:
            raise ValueError(
                "--binding-meV and --exciton-weight-meV require --exciton-model fixed"
            )
    else:
        if args.binding_meV is None:
            args.binding_meV = 7.0
        if args.exciton_weight_meV is None:
            args.exciton_weight_meV = 10.0
    if args.solver == "open" and (
        args.electron_states is not None or args.hole_states is not None
    ):
        raise ValueError("State counts only apply to the confined solver")
    if args.save_wavefunctions and args.solver != "open":
        raise ValueError("--save-wavefunctions requires the open solver")
    for key, value in vars(args).items():
        if isinstance(value, (float, list)) and not np.all(np.isfinite(value)):
            raise ValueError(f"{key} must contain finite numbers")
    for key in DEVICE_LOSS_KEYS:
        if getattr(args, key) < 0:
            raise ValueError(f"--{key.replace('_', '-')} must be nonnegative")
    if (args.sch_nm is None) != (args.sch_al is None) or (
        args.sch_nm is not None and args.sch_nm <= 0
    ):
        raise ValueError("Supply a positive --sch-nm and --sch-al together")
    if not 0 < args.wavelength_min_nm <= 1300 <= args.wavelength_max_nm or (
        args.wavelength_min_nm == args.wavelength_max_nm
    ):
        raise ValueError(
            "Wavelength range must include 1300 nm and have positive width"
        )
    if (
        args.vpp < 0
        or (args.binding_meV is not None and args.binding_meV < 0)
        or (args.exciton_weight_meV is not None and args.exciton_weight_meV < 0)
        or args.background_loss_cm < 0
    ):
        raise ValueError(
            "Vpp, binding, exciton weight and background loss must be nonnegative"
        )
    if min(args.fwhm_meV, args.kt_max_nm, args.dz_nm) <= 0:
        raise ValueError("Linewidth, kt range and dz must be positive")
    if min(args.kt_points, args.wavelength_points) < 2:
        raise ValueError("At least two k points and wavelength points are required")
    for n in (args.electron_states, args.hole_states, args.length_um):
        if n is not None and n <= 0:
            raise ValueError("State counts and device length must be positive")
    if args.gamma is not None and not 0 < args.gamma <= 1:
        raise ValueError("--gamma must be in (0, 1]")
    if args.well_widths_nm and (args.design_json or min(args.well_widths_nm) <= 0):
        raise ValueError(
            "Sweep positive well widths using a parameter design, not a computed design"
        )
    for t in (args.dynamic_er_target_db, args.static_er_target_db, args.max_il_db):
        if t is not None and t < 0:
            raise ValueError("ER and IL targets must be nonnegative")


def main(argv=None):
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    if args.solver is None:
        args.solver = "open" if args.inp_doping_cm3 else "confined"
    try:
        loaded_design = load_design_json(args.design_json) if args.design_json else None
        params, device = {}, {}
        if loaded_design is not None:
            device = loaded_design.get("device", {})
        elif args.design_input:
            params, device = load_design_input_sections(args.design_input)
        if args.eg_bowing_c0_eV is not None:
            if not args.design_input:
                raise ValueError("--eg-bowing-c0-eV requires --design-input")
            params["eg_bowing_c0_eV"] = args.eg_bowing_c0_eV
        if args.gamma is None:
            args.gamma = device.get("gamma_wells")
        if args.length_um is None:
            args.length_um = device.get("length_um")
        for key in DEVICE_LOSS_KEYS:
            if getattr(args, key) is None:
                setattr(args, key, device.get(key, 0.0))
        calibration = load_scale(args.calibration)
        if calibration and "edge_shift_meV" in calibration:
            if (args.solver, args.exciton_model) != ("open", "variational"):
                raise ValueError(
                    "Spectral calibration requires open variational excitons"
                )
            if args.fwhm_meV is not None and args.fwhm_meV != calibration["fwhm_meV"]:
                raise ValueError("Explicit FWHM conflicts with spectral calibration")
            args.fwhm_meV = calibration["fwhm_meV"]
        if args.fwhm_meV is None:
            args.fwhm_meV = 12.0
        validate(args)
        widths = args.well_widths_nm or [None]
        sweep = []
        for index, width in enumerate(widths):
            directory = args.out_dir
            if width is not None:
                params["well_nm"] = width
                directory = directory / f"candidate_{index + 1}"
            design = (
                loaded_design if loaded_design is not None else design_default(**params)
            )
            result = evaluate(design, args, calibration, directory)
            if width is not None:
                row = {
                    "candidate": index + 1,
                    "well_nm": width,
                    "wells": design["wells"],
                    "barrier_nm": design["barrier_nm"],
                    "unit": result["unit"],
                    "well_material": design["well"]["name"],
                    "barrier_material": design["barrier"]["name"],
                    "average_strain": design["strain_balance"]["average_strain"],
                    "well_critical_thickness_nm": design[
                        "critical_thickness_well_nm_est"
                    ],
                    "summary": str(directory / "summary.json"),
                }
                for point in result["points"]:
                    tag = (
                        f"{point['voltage_V']:g}V"
                        if point["voltage_V"] is not None
                        else f"{point['field_kV_cm']:g}kV_cm"
                    )
                    row[f"field_kV_cm_{tag}"] = point["field_kV_cm"]
                    row[f"status_{tag}"] = point["status"]
                    row[f"alpha_TE_{tag}"] = point.get("absorption_at_1300", {}).get(
                        "TE"
                    )
                for key, delta in result["delta_absorption_at_1300"].items():
                    row[f"delta_TE_{key}"] = None if delta is None else delta["TE"]
                for key, value in result["device"]["TE"]["dB"].items():
                    row[f"TE_{key}_dB"] = value
                row["TE_propagation_on_il_dB"] = result["device"]["TE"][
                    "propagation_on_il_dB"
                ]
                row["fixed_loss_dB"] = result["device"]["TE"]["fixed_loss_dB"]
                sweep.append(row)
            print(f"Wrote {directory} ({result['unit']})")
            for point in result["points"]:
                if point["status"] != "evaluated":
                    print(
                        f"  V={point['voltage_V']}, F={point['field_kV_cm']} kV/cm: {point['status']}"
                    )
        if sweep:
            write_rows_csv(sweep, args.out_dir / "candidates.csv")
    except (ValueError, OSError) as error:
        parser.exit(2, f"EAM input/calculation error: {error}\n")


if __name__ == "__main__":
    main()
