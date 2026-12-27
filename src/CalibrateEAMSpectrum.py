"""Fit a shared optical shift and residual Gaussian width to TE transmission."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from BasicMQWDesign import HC_EV_UM
from CalibrateEAM import drive_comparison, plot_comparison
from json_utils import json_safe


def fit_edge(spectra, loss, base_width, k):
    """Match IL [dB] at all non-missing cells, indexed by voltage and wavelength.

    spectra contains unscaled TE absorption with a known Gaussian FWHM in meV.
    Adding Gaussian variance leaves the field-dependent Lorentzian widths intact.
    """
    energy = 1e6 * HC_EV_UM / spectra.columns.to_numpy(float)
    photons = 1e6 * HC_EV_UM / loss.columns.to_numpy(float)
    signal = np.ascontiguousarray(spectra.loc[loss.index].to_numpy())
    valid = loss.notna().to_numpy()
    y = loss.to_numpy()[valid]
    if (
        not np.isfinite(signal).all()
        or np.any(signal < 0)
        or not np.isfinite(y).all()
        or not np.isfinite(photons).all()
        or not np.isfinite(energy).all()
        or not np.isfinite(k)
        or k <= 0
        or np.count_nonzero(valid.any(axis=0)) < 2
        or len(y) < 5
    ):
        raise ValueError(
            "Need finite TE spectra, positive confinement and multiple measured wavelengths"
        )
    # Resolve the narrowest extra Gaussian and cover both tails at all trial shifts.
    shift_limit, max_width = 24.0, 45.0
    min_width = base_width + 0.5
    if not 0 < base_width < max_width - 0.5 or len(energy) < 3:
        raise ValueError("Use a narrower, densely sampled input spectrum")
    sigma_min, sigma_max = np.sqrt(
        (np.array([min_width, max_width]) ** 2 - base_width**2) / (8 * np.log(2))
    )
    margin = shift_limit + 5 * sigma_max
    if (
        np.any(np.diff(energy) >= 0)
        or np.max(-np.diff(energy)) > sigma_min / 2
        or energy[-1] > photons.min() - margin
        or energy[0] < photons.max() + margin
    ):
        raise ValueError(
            "Extend or refine the ascending wavelength grid (e.g. 1100–1550 nm in 0.5 nm steps)"
        )
    weights = -np.gradient(energy)
    weights[[0, -1]] *= 0.5
    detuning = energy[:, None] - photons

    def evaluate(params):
        shift, width = params
        sigma_sq = (width**2 - base_width**2) / (8 * np.log(2))
        kernel = weights[:, None] * np.exp(-0.5 * (detuning + shift) ** 2 / sigma_sq)
        alpha = signal @ (kernel / kernel.sum(axis=0))
        # Eliminate the two linear parameters at each nonlinear trial.
        x = k * alpha[valid]
        dx = x - x.mean()
        if dx @ dx <= 0:
            raise ValueError("Insufficient spectral contrast")
        scale = (dx @ (y - y.mean())) / (dx @ dx)
        offset = y.mean() - scale * x.mean()
        return scale * x + offset - y, scale, offset, alpha

    results = [
        least_squares(
            lambda p: evaluate(p)[0],
            (start, np.clip(width, min_width, max_width)),
            bounds=([-shift_limit, min_width], [shift_limit, max_width]),
        )
        for start, width in ((-8, 25), (0, 12), (12, 19), (-18, 25))
    ]
    best = min(results, key=lambda r: r.cost)
    residual, scale, offset, alpha = evaluate(best.x)
    if not best.success or best.active_mask.any() or scale <= 0 or offset < 0:
        raise ValueError("No physical interior optimum for the edge and linewidth")
    params = dict(
        edge_shift_meV=best.x[0],
        fwhm_meV=best.x[1],
        scale_cm=scale,
        reference_offset_dB=offset,
        fit_wavelengths_nm=loss.columns[valid.any(axis=0)].tolist(),
        fit_count=len(y),
        fit_IL_rmse_dB=np.sqrt(np.mean(residual**2)),
    )
    return params, pd.DataFrame(
        offset + k * scale * alpha, index=loss.index, columns=loss.columns
    )


def load_inputs(raw_dir, reference, others):
    summary = json.loads((raw_dir / "summary.json").read_text())
    settings = summary["settings"]
    if summary["unit"] != "a.u." or (settings["solver"], settings["exciton_model"]) != (
        "open",
        "variational",
    ):
        raise ValueError("Use an uncalibrated open sweep with variational excitons")
    if not settings["gamma"] or not settings["length_um"]:
        raise ValueError("Supply gamma and length for the TE calibration")
    field = pd.Series(
        {
            p["voltage_V"]: p["field_kV_cm"]
            for p in summary["points"]
            if p["status"] == "evaluated" and p["voltage_V"] is not None
        }
    )
    spectra = pd.read_csv(raw_dir / "spectrum.csv").pivot(
        index="voltage_V", columns="wavelength_nm", values="alpha_TE_a.u."
    )
    target = pd.read_csv(reference).set_index("voltage_V").transmission_dB
    data = pd.read_csv(others).set_index("voltage_V")
    data.columns = data.columns.astype(int)
    if (
        1300 in data
        or not data.index.is_unique
        or not target.index.is_unique
        or set(data.index) != set(target.index)
        or (data.index > 0).any()
        or not np.isfinite(target).all()
        or not data.index.isin(field.index).all()
        or not data.index.isin(spectra.index).all()
    ):
        raise ValueError(
            "Use distinct measured wavelengths and matching evaluated voltage samples"
        )
    data[1300] = target
    loss = -data.sort_index(ascending=False).sort_index(axis=1)
    return settings, spectra, field.loc[loss.index], loss


def calibrate(settings, spectra, field, loss, exclude_target):
    k = (10 / np.log(10)) * settings["gamma"] * settings["length_um"] * 1e-4
    # The supplemental voltage samples for drive pairs do not overweight high bias.
    fit = loss.copy()
    tenths = 10 * loss.index.to_numpy()
    fit.loc[~np.isclose(tenths, np.rint(tenths), rtol=0, atol=1e-8)] = np.nan
    if exclude_target:
        fit[1300] = np.nan
    params, model = fit_edge(spectra, fit, settings["fwhm_meV"], k)
    check = fit[1300].isna()
    error = model[1300] - loss[1300]
    params.update(
        field_min_kv_cm=field.min(),
        field_max_kv_cm=field.max(),
        gamma_wells=settings["gamma"],
        length_um=settings["length_um"],
        solver=settings["solver"],
        exciton_model=settings["exciton_model"],
        wavelength_nm=1300,
        polarization="TE",
        fit_voltage_step_V=0.1,
        check_count=int(check.sum()),
        check_IL_rmse_dB=np.sqrt(np.mean(error[check] ** 2)) if check.any() else None,
        IL_rmse_1300nm_dB=np.sqrt(np.mean(error**2)),
    )
    table = pd.DataFrame(
        dict(
            field_kV_cm=field,
            role=np.where(check, "check", "fit"),
            IL_measured_dB=loss[1300],
            IL_model_dB=model[1300],
            IL_error_dB=error,
        )
    )
    table.index.name = "voltage_V"
    table["alpha_TE_cm-1"] = (model[1300] - params["reference_offset_dB"]) / k
    if 0 in table.index:
        for key in ("measured", "model"):
            il = table[f"IL_{key}_dB"]
            table[f"ER_0V_{key}_dB"] = il - il.loc[0]
    return params, model, fit.notna(), table


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, required=True)
    parser.add_argument(
        "--transmission-csv",
        type=Path,
        required=True,
        help="1300 nm reference transmission",
    )
    parser.add_argument(
        "--other-wavelengths-csv",
        type=Path,
        required=True,
        help="Voltage and one transmission [dB] column per wavelength [nm]",
    )
    parser.add_argument("--source", required=True)
    parser.add_argument("--vpp", nargs="+", type=float, default=[2.0, 2.2])
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    settings, spectra, field, loss = load_inputs(
        args.raw_dir, args.transmission_csv, args.other_wavelengths_csv
    )
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    for exclude in (False, True):
        params, model, used, table = calibrate(settings, spectra, field, loss, exclude)
        params["source"] = args.source
        dest = out / "without_1300" if exclude else out
        dest.mkdir(exist_ok=True)
        (dest / "calibration.json").write_text(
            json.dumps(json_safe(params), indent=2, allow_nan=False) + "\n"
        )
        comparisons = []
        for wl in loss:
            comparisons.append(
                pd.DataFrame(
                    dict(
                        wavelength_nm=wl,
                        field_kV_cm=field,
                        used_in_fit=used[wl],
                        IL_measured_dB=loss[wl],
                        IL_model_dB=model[wl],
                        IL_error_dB=model[wl] - loss[wl],
                    ),
                    index=loss.index,
                )
            )
        pd.concat(comparisons).to_csv(
            dest / "spectral_comparison.csv", float_format="%.10g"
        )
        table.to_csv(dest / "comparison_1300nm.csv", float_format="%.10g")
        drives = drive_comparison(table, args.vpp)
        drives.to_csv(dest / "drive_1300nm.csv", index=False, float_format="%.10g")
        if 0 in table.index:
            plot_comparison(table, drives, dest / "comparison_1300nm.png")
        print(
            f"{dest}: shift {params['edge_shift_meV']:+.3f} meV, "
            f"FWHM {params['fwhm_meV']:.3f} meV, "
            f"1300 nm RMSE {params['IL_rmse_1300nm_dB']:.3f} dB"
        )


if __name__ == "__main__":
    main()
