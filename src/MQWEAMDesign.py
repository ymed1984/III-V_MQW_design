#!/usr/bin/env python3
"""Calculate weak-probe TE/TM electroabsorption for InP-based quantum wells."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from BasicMQWDesign import design_default, load_design_input, load_design_json
from eam import absorption_spectrum, track_states
from json_utils import json_safe
from kp_solver import build_profile_from_design
from spectrum_io import write_rows_csv


def build_arg_parser():
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group()
    source.add_argument("--design-input", type=Path)
    source.add_argument("--design-json", type=Path)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--fields-kv-cm", type=float, nargs="+", help="Signed growth-axis fields"
    )
    mode.add_argument("--vf-csv", type=Path, help="Columns: voltage_V,field_kV_cm")
    mode.add_argument("--vbi-V", dest="vbi", type=float)
    p.add_argument(
        "--depletion-nm", type=float, help="Effective voltage drop thickness (+z field)"
    )
    p.add_argument("--dc-V", dest="dc", type=float, default=-0.75)
    p.add_argument("--vpp", type=float, default=1.5)
    p.add_argument("--calibration", type=Path, help="EAM absorption calibration JSON")
    p.add_argument("--fwhm-meV", type=float, default=12.0)
    p.add_argument("--binding-meV", type=float, default=7.0)
    p.add_argument("--exciton-weight-meV", type=float, default=10.0)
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
    p.add_argument("--gamma", type=float, help="Optical confinement in wells")
    p.add_argument("--length-um", type=float)
    p.add_argument("--background-loss-cm", type=float, default=0.0)
    p.add_argument("--dynamic-er-target-db", type=float)
    p.add_argument("--static-er-target-db", type=float)
    p.add_argument("--max-il-db", type=float)
    p.add_argument("--well-widths-nm", type=float, nargs="+")
    p.add_argument("--out-dir", type=Path, default=Path("out/eam"))
    return p


def operating_points(args):
    if (args.vbi is None) != (args.depletion_nm is None):
        raise ValueError("--vbi-V and --depletion-nm must be supplied together")
    if args.vbi is None and args.vf_csv is None:
        return [(None, f) for f in sorted(set(args.fields_kv_cm or [0.0, 30.0, 60.0]))]
    voltages = dict.fromkeys(
        [args.dc + args.vpp / 2, args.dc - args.vpp / 2, -0.75, -5.0]
    )
    if max(voltages) > 0:
        raise ValueError("The depletion model requires nonpositive terminal voltages")
    if args.vbi is not None:
        if args.vbi <= 0 or args.depletion_nm <= 0:
            raise ValueError(
                "Built-in voltage and depletion thickness must be positive"
            )
        return [(v, 1e4 * (args.vbi - v) / args.depletion_nm) for v in voltages]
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
        (
            v,
            float(np.interp(v, voltage, field))
            if voltage[0] <= v <= voltage[-1]
            else None,
        )
        for v in voltages
    ]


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
    return dict(
        source=data["source"], scale_cm=scale, field_min_kv_cm=lo, field_max_kv_cm=hi
    )


def device_metrics(losses, args):
    """Signed modal power losses in dB/mm at each available voltage."""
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
        "meets_target": meets,
        "minimum_length_um": minimum,
        "il_at_minimum_length_db": (
            minimum * rates["on_il"] / 1000
            if minimum is not None and rates["on_il"] is not None
            else None
        ),
    }


def _solve_fields(profile, wavelength, points, kwargs, calibration):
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
        spectrum, info, vectors, valid = absorption_spectrum(
            profile, wavelength, f, **kwargs
        )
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


def evaluate(design, args, points, calibration, directory):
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
        barrier_nm=design["barrier_nm"],
        kt_max=args.kt_max_nm,
        kt_points=args.kt_points,
        electron_states=args.electron_states,
        hole_states=args.hole_states,
        fwhm_meV=args.fwhm_meV,
        binding_meV=args.binding_meV,
        exciton_weight_meV=args.exciton_weight_meV,
    )
    unit = "cm-1" if calibration else "a.u."
    curves = _solve_fields(profile, wavelength, points, kwargs, calibration)

    fig, ax = plt.subplots(layout="constrained")
    results, rows, omitted = [], [], []
    modal_losses = {"TE": {}, "TM": {}}
    for voltage, f in points:
        label = f"{voltage:g} V" if voltage is not None else ""
        reason = "Voltage outside V-F table"
        item = {"voltage_V": voltage, "field_kV_cm": f}
        if f is not None:
            spectrum, info, reason = curves[f]
            item["zone_center"] = info
            # At the high reverse-bias point check sensitivity to artificial box boundaries.
            if voltage == -5 and reason is None:
                extra = 1.25 * design["barrier_nm"]
                wider = build_profile_from_design(
                    design, args.dz_nm, outer_barrier_nm=extra
                )
                check, _, _, covered = absorption_spectrum(
                    wider, np.array([1300.0]), f, **kwargs
                )
                check *= calibration["scale_cm"] if calibration else 1
                sensitivity = abs(check[:, 0] - spectrum[:, target]) / np.maximum(
                    np.maximum(check[:, 0], spectrum[:, target]), 1e-30
                )
                item["outer_barrier_relative_change"] = sensitivity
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
        (line,) = ax.plot(wavelength, spectrum[0], label=label)
        ax.plot(1300, spectrum[0, target], "o", color=line.get_color())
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
                modal_losses[pol][voltage] = (
                    (10 / np.log(10))
                    * 0.1
                    * (args.gamma * value + args.background_loss_cm)
                )

    directory.mkdir(parents=True, exist_ok=True)
    ax.axvline(1300, color="gray", linestyle="--", linewidth=0.8)
    ax.set(xlabel="Wavelength (nm)", ylabel=f"TE well absorption ({unit})")
    if rows:
        ax.legend()
    if omitted:
        ax.set_title("\n".join(omitted), fontsize=8, wrap=True)
    fig.savefig(directory / "te_absorption.png", dpi=150)
    plt.close(fig)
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
        "model": "300 K weak-probe MQW QCSE; phenomenological exciton; no bulk FK",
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
    (directory / "summary.json").write_text(
        json.dumps(json_safe(result), indent=2, allow_nan=False)
    )
    return result


def validate(args):
    for key, value in vars(args).items():
        if isinstance(value, (float, list)) and not np.all(np.isfinite(value)):
            raise ValueError(f"{key} must contain finite numbers")
    if not 0 < args.wavelength_min_nm <= 1300 <= args.wavelength_max_nm or (
        args.wavelength_min_nm == args.wavelength_max_nm
    ):
        raise ValueError(
            "Wavelength range must include 1300 nm and have positive width"
        )
    if (
        args.vpp < 0
        or args.binding_meV < 0
        or args.exciton_weight_meV < 0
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
    try:
        validate(args)
        calibration = load_scale(args.calibration)
        points = operating_points(args)
        params = load_design_input(args.design_input) if args.design_input else {}
        widths = args.well_widths_nm or [None]
        sweep = []
        for index, width in enumerate(widths):
            directory = args.out_dir
            if width is not None:
                params["well_nm"] = width
                directory = directory / f"candidate_{index + 1}"
            design = (
                load_design_json(args.design_json)
                if args.design_json
                else design_default(**params)
            )
            result = evaluate(design, args, points, calibration, directory)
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
