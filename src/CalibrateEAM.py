"""Calibrate a 1300 nm TE EAM sweep against reference-normalized transmission."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from json_utils import json_safe


def fit_transmission(summary, measured):
    """Anchor the common device loss at 0 V, fit only the specified dB differences."""
    if summary["unit"] != "a.u.":
        raise ValueError("An uncalibrated EAM summary is required")
    settings = summary["settings"]
    gamma, length = settings["gamma"], settings["length_um"]
    if not gamma or not length or not 0 < gamma <= 1 or length <= 0:
        raise ValueError("Specify well confinement and device length in the simulation")
    # K converts material absorption in cm^-1 to propagation loss in dB.
    k = 10 / np.log(10) * gamma * length * 1e-4
    model = {
        p["voltage_V"]: (p["field_kV_cm"], p["absorption_at_1300"]["TE"])
        for p in summary["points"]
        if p["status"] == "evaluated" and p["voltage_V"] is not None
    }
    table = measured.set_index("voltage_V").sort_index(ascending=False)
    if (
        table.empty
        or not table.index.is_unique
        or not table.role.isin(["reference", "fit", "check"]).all()
        or table.index[table.role == "reference"].tolist() != [0.0]
        or (table.index > 0).any()
    ):
        raise ValueError("Use 0 V as reference and mark other rows as fit or check")
    if missing := sorted(set(table.index) - model.keys()):
        raise ValueError(f"Missing evaluated simulation voltages: {missing}")
    field, a = np.array([model[v] for v in table.index]).T
    loss = -table.transmission_dB.to_numpy()
    if not np.isfinite([field, a, loss]).all() or np.any(a < 0):
        raise ValueError("Non-finite data or negative absorption")
    fit = (table.role == "fit").to_numpy()
    x, y = k * (a - a[0]), loss - loss[0]
    norm = x[fit] @ x[fit]
    if norm <= 0:
        raise ValueError("Calibration requires a nonzero simulated absorption change")
    scale = x[fit] @ y[fit] / norm
    offset = loss[0] - k * scale * a[0]
    if scale <= 0 or offset < 0:
        raise ValueError("Inconsistent transmission sign or negative common loss")
    table["field_kV_cm"] = field
    table["alpha_TE_cm-1"] = scale * a
    table["delta_alpha_from_transmission_cm-1"] = y / k
    table["well_loss_dB"] = k * scale * a
    table["IL_measured_dB"] = loss
    table["IL_model_dB"] = offset + k * scale * a
    table["IL_error_dB"] = table.IL_model_dB - loss
    table["ER_0V_measured_dB"] = y
    table["ER_0V_model_dB"] = scale * x
    table["fit_weight"] = np.where(fit, x**2 / norm, 0)
    return table, scale, offset


def drive_comparison(table, swings):
    """Match exact endpoints. The two static transmissions do not predict RF response."""
    rows = []
    for vpp in swings:
        if not np.isfinite(vpp) or vpp <= 0:
            raise ValueError("Voltage swings must be finite and positive")
        for on, a in table.iterrows():
            off = round(on - vpp, 10)
            if off not in table.index:
                continue
            b = table.loc[off]
            measured = b.IL_measured_dB - a.IL_measured_dB
            model = b.IL_model_dB - a.IL_model_dB
            rows.append(
                dict(
                    dc_V=round((on + off) / 2, 10),
                    vpp_V=vpp,
                    on_V=on,
                    off_V=off,
                    both_held_out=a.role == b.role == "check",
                    ON_IL_measured_dB=a.IL_measured_dB,
                    ON_IL_model_dB=a.IL_model_dB,
                    ER_measured_dB=measured,
                    ER_model_dB=model,
                    ER_error_dB=model - measured,
                )
            )
        if not rows or rows[-1]["vpp_V"] != vpp:
            raise ValueError(f"No voltage pairs match {vpp:g} Vpp")
    return pd.DataFrame(rows)


def plot_comparison(table, pairs, path):
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.5), layout="constrained")
    measured, model = "#007c6f", "#1b5a99"
    v = -table.index
    il, er, bias, residual = axs.flat
    for ax, name, title in (
        (il, "IL", "Insertion loss relative to the Si reference"),
        (er, "ER_0V", "Static extinction relative to 0 V"),
    ):
        ax.plot(
            v,
            table[f"{name}_measured_dB"],
            color=measured,
            lw=2,
            label="Transmission data",
        )
        ax.plot(
            v, table[f"{name}_model_dB"], color=model, lw=2, label="Calibrated model"
        )
        ax.set(title=title, xlabel="Reverse bias magnitude (V)", ylabel="dB")
    used = table.role != "check"
    if used.any():
        il.scatter(
            v[used],
            table.IL_measured_dB[used],
            color=measured,
            s=36,
            edgecolor="white",
            zorder=3,
            label="Calibration points",
        )
    il.legend(frameon=False, fontsize=9)
    for i, (swing, curve) in enumerate(pairs.groupby("vpp_V")):
        for key, color in (("measured", measured), ("model", model)):
            bias.plot(
                -curve.dc_V,
                curve[f"ER_{key}_dB"],
                color=color,
                ls=("-", "--", ":", "-.")[i % 4],
                lw=2,
                label=f"{key.capitalize()}  {swing:g} Vpp",
            )
    bias.set(
        title="Quasi-static ER at fixed drive swing",
        xlabel="DC reverse bias magnitude (V)",
        ylabel="ER (dB)",
    )
    bias.legend(frameon=False, fontsize=8)
    residual.axhline(0, color="#607784", lw=1)
    residual.plot(v, table.IL_error_dB, color="#bf492f", lw=2)
    residual.set(
        title="Insertion loss error",
        xlabel="Reverse bias magnitude (V)",
        ylabel="Model − measurement (dB)",
    )
    for ax in axs.flat:
        ax.grid(axis="y", alpha=0.22)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle(
        "1300 nm TE  |  Measured transmission and calibrated MQW absorption",
        fontsize=15,
        weight="bold",
    )
    fig.savefig(path, dpi=165)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--transmission-csv", type=Path, required=True)
    parser.add_argument("--source", required=True)
    parser.add_argument("--vpp", nargs="+", type=float, default=[2.0, 2.2])
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    raw = json.loads(args.summary.read_text())
    table, scale, offset = fit_transmission(raw, pd.read_csv(args.transmission_csv))
    pairs = drive_comparison(table, args.vpp)
    check = table.loc[table.role == "check", "IL_error_dB"]
    settings = raw["settings"]
    calibration = dict(
        source=args.source,
        scale_cm=scale,
        field_min_kv_cm=table.field_kV_cm.min(),
        field_max_kv_cm=table.field_kV_cm.max(),
        wavelength_nm=1300,
        polarization="TE",
        solver=settings["solver"],
        exciton_model=settings["exciton_model"],
        gamma_wells=settings["gamma"],
        length_um=settings["length_um"],
        reference_offset_dB=offset,
        fit_voltages_V=table.index[table.role == "fit"].tolist(),
        reference_voltage_V=0,
        check_count=len(check),
        check_IL_rmse_dB=float(np.sqrt((check**2).mean())) if len(check) else None,
    )
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    (out / "calibration.json").write_text(
        json.dumps(json_safe(calibration), indent=2, allow_nan=False) + "\n"
    )
    table.to_csv(out / "comparison_1300nm.csv", float_format="%.10g")
    pairs.to_csv(out / "drive_1300nm.csv", index=False, float_format="%.10g")
    plot_comparison(table, pairs, out / "comparison_1300nm.png")
    print(f"TE 1300 nm: scale = {scale:.6g} cm^-1/a.u., common loss = {offset:.3f} dB")


if __name__ == "__main__":
    main()
