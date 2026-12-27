import csv
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from BasicMQWDesign import (
    HBAR,
    HBAR2_OVER_2M0_EV_NM2,
    HC_EV_UM,
    design_default,
    load_design_input,
    make_algainas,
    strain_parallel,
)
from CalibrateEAM import drive_comparison, fit_transmission
from CalibrateEAMSpectrum import calibrate
from CriticalFilmStress import film_stress_gpa
from MQWEAMDesign import device_metrics, build_arg_parser, main
from eam import absorption_spectrum, field_profile
from eam_exciton import variational_1s
from eam_open import OpenBand
from kp_solver import build_profile_from_design, material_from_dict


def test_stress_balanced_algainas_field_region():
    source = (
        Path(__file__).resolve().parents[1] / "designs/algainas_eam_1300_5qw_input.json"
    )
    design = design_default(**load_design_input(source))
    profile = build_profile_from_design(design, 0.25, sch=(make_algainas(0.35), 100))
    starts = np.r_[True, profile.layer_kind[1:] != profile.layer_kind[:-1]]
    assert profile.layer_kind[starts].tolist() == [
        "sch",
        "barrier",
        *(["well", "barrier"] * 5),
        "sch",
    ]
    assert profile.total_nm == 287.5
    tilted = field_profile(profile, 20)
    np.testing.assert_allclose(tilted.V_e_eV - profile.V_e_eV, 0.002 * profile.z_nm)
    force = 0.0
    for kind in ("well", "barrier"):
        mat = material_from_dict(design[kind])
        thickness = np.count_nonzero(profile.layer_kind == kind) * profile.dz_nm
        force += thickness * film_stress_gpa(
            strain_parallel(mat), mat.C11_GPa, mat.C12_GPa
        )
    assert force == pytest.approx(0, abs=1e-7)


def test_hybrid_eam_layer_order_and_composition():
    source = (
        Path(__file__).resolve().parents[1] / "designs/algainas_eam_1300_input.json"
    )
    design = design_default(**load_design_input(source))
    profile = build_profile_from_design(design, 0.25)
    boundaries = np.flatnonzero(profile.layer_kind[1:] != profile.layer_kind[:-1]) + 1
    thicknesses = np.diff(np.r_[0, boundaries, len(profile.z_nm)]) * profile.dz_nm
    assert thicknesses.tolist() == [75, 6, *([9, 6] * 12), 150]
    assert profile.active_nm == 108
    assert (
        profile.material_names[0]
        == profile.material_names[-1]
        == "Al0.2830Ga0.1831In0.5339As"
    )
    assert profile.material_names[boundaries[0]] == "Al0.2900Ga0.2412In0.4688As"
    assert profile.material_names[boundaries[1]] == "Al0.1870Ga0.2409In0.5721As"
    c0 = design["eg_bowing_c0_eV"]
    assert make_algainas(0.30, eg_bowing_c0_eV=c0).Eg_eV == pytest.approx(1.180)
    for layer in (design["well"], design["barrier"], design["sch"]["material"]):
        x, y, z = layer["x_Al"], layer["y_Ga"], layer["z_In"]
        baseline = make_algainas(x, y_Ga=y).Eg_eV
        assert layer["Eg_eV"] == pytest.approx(baseline + c0 * x * y * z)


def test_open_well_bound_state_and_outgoing_flux():
    design = design_default(wells=1, well_nm=6, barrier_nm=5)
    profile = build_profile_from_design(design, 0.1)
    flat = OpenBand(profile, 0, "e")
    state, _ = flat.pole(flat.wells[0])
    # Even ground state of a finite well with mass-dependent matching.
    mw, mb = profile.me_z[len(profile.z_nm) // 2], profile.me_z[0]
    energy = state["energy_eV"]
    k = np.sqrt(mw * energy / HBAR2_OVER_2M0_EV_NM2)
    decay = np.sqrt(mb * (flat.v[0] - energy) / HBAR2_OVER_2M0_EV_NM2)
    assert k * np.tan(k * design["well_nm"] / 2) / mw == pytest.approx(
        decay / mb, rel=5e-4
    )
    assert state["escape_fwhm_meV"] == 0

    tilted = OpenBand(profile, 125, "e")
    state, psi = tilted.pole(tilted.wells[0])
    width = state["escape_fwhm_meV"] * 1e-3
    assert width > 0
    sigma, _ = tilted.boundary(state["energy_eV"] - 0.5j * width)
    flux = -2 * profile.dz_nm * np.sum(sigma.imag * abs(psi[[0, -1]]) ** 2)
    assert flux == pytest.approx(width, rel=1e-6)
    assert state["lifetime_ps"] == pytest.approx(HBAR * 1e12 / flux)


def test_exciton_zero_thickness_limit():
    # Coincident sheets have the exact 2D hydrogen energy beta/a² - 2g/a.
    sheet = np.array([0.0, 1.0, 0.0])
    beta, g = 1.4, 0.105
    binding, radius = variational_1s(sheet, sheet, 0.1, beta, g)
    assert radius == pytest.approx(beta / g, rel=1e-6)
    assert binding == pytest.approx(g**2 / beta, rel=1e-9)


def test_bowers_open_voltage_response(tmp_path):
    source = (
        Path(__file__).resolve().parents[1] / "designs/algainas_eam_1300_input.json"
    )
    main(
        [
            "--design-input",
            str(source),
            "--inp-doping-cm3",
            "3e18",
            "1e18",
            "--voltages-V",
            "-4",
            "0",
            "--exciton-model",
            "variational",
            "--dz-nm",
            "0.125",
            "--save-wavefunctions",
            "--wavelength-points",
            "11",
            "--out-dir",
            str(tmp_path),
        ]
    )
    result = json.loads((tmp_path / "summary.json").read_text())
    junction = result["junction"][0]
    assert junction["field_kV_cm"] == pytest.approx(127.867628)
    assert junction["V_MQW"] + junction["V_SCH"] + junction[
        "V_claddings"
    ] == pytest.approx(junction["Vbi_V"] + 4)
    with (tmp_path / "exciton_summary.csv").open() as handle:
        dc, zero = csv.DictReader(handle)
    assert float(zero["oscillator_relative"]) == 1.0
    assert float(dc["reference_field_kV_cm"]) == result["junction"][1]["field_kV_cm"]
    for key in ("mean_binding_meV", "mean_oscillator_proxy_nm2_inv"):
        assert 0 < float(dc[key]) < float(zero[key])
    assert float(dc["mean_dissociation_fwhm_meV"]) > float(
        zero["mean_dissociation_fwhm_meV"]
    )
    assert float(dc["TE_1300_au"]) > float(dc["TE_1300_continuum_au"]) > 0
    with (tmp_path / "excitons.csv").open() as handle:
        x = next(csv.DictReader(handle))
    tr = result["points"][0]["zone_center"]["transitions"][0]
    assert float(x["exciton_eV"]) == pytest.approx(
        tr["energy_eV"] - 1e-3 * float(x["binding_meV"])
    )
    assert float(x["dissociation_lifetime_ps"]) * tr[
        "escape_fwhm_meV"
    ] == pytest.approx(HBAR * 1e15)
    with np.load(tmp_path / "wavefunctions.npz") as data:
        for key in ("electron", "hh"):
            waves = data[key]
            assert waves.shape == (2, 12, 186 / 0.125)
            np.testing.assert_allclose(0.125 * np.sum(abs(waves) ** 2, axis=2), 1)


def test_qcse_symmetry_reference_energy_and_redshift():
    design = design_default(wells=1, well_nm=6.0)
    profile = build_profile_from_design(design, 0.1)
    settings = dict(
        wells=1,
        barrier_nm=10,
        kt_max=0.2,
        kt_points=5,
        electron_states=4,
        hole_states=8,
        fwhm_meV=12,
        binding_meV=7,
        exciton_weight_meV=10,
    )

    def solve(profile, field):
        spectrum, info, _, valid = absorption_spectrum(
            profile, np.array([1290.0, 1300.0]), field, **settings
        )
        assert valid
        bright = [t for t in info["transitions"] if t["strength_TE"] > 0.1]
        return spectrum, min(t["energy_eV"] for t in bright)

    zero, e0 = solve(profile, 0.0)
    positive, e1 = solve(profile, 40.0)
    negative, _ = solve(profile, -40.0)
    shifted, _ = solve(replace(profile, V_e_eV=profile.V_e_eV + 0.4), 40.0)
    assert e0 == pytest.approx(design["transition"]["E_transition_hh_eV"], abs=0.003)
    assert e1 < e0
    assert np.all(zero >= 0)
    np.testing.assert_allclose(positive, negative, rtol=1e-6)
    np.testing.assert_allclose(positive, shifted, rtol=1e-6)


def test_voltage_cli_partial_table_preserves_dynamic_er(tmp_path):
    table = tmp_path / "vf.csv"
    table.write_text("voltage_V,field_kV_cm\n-1.5,40\n0,10\n")
    calibration = tmp_path / "cal.json"
    calibration.write_text(
        json.dumps(
            dict(
                source="synthetic test",
                scale_cm=100.0,
                field_min_kv_cm=0.0,
                field_max_kv_cm=50.0,
                reference_offset_dB=4.9,
                gamma_wells=0.1,
                length_um=100,
                polarization="TE",
                wavelength_nm=1300,
                solver="confined",
                exciton_model="fixed",
            )
        )
    )
    structure = tmp_path / "well.json"
    structure.write_text(
        '{"wells":1,"well_nm":6,"device":{"gamma_wells":0.05,"length_um":100,'
        '"input_coupling_loss_db":0.6,"output_coupling_loss_db":0.9,"common_loss_db":0.25}}'
    )
    main(
        [
            "--design-input",
            str(structure),
            "--vf-csv",
            str(table),
            "--calibration",
            str(calibration),
            "--gamma",
            ".1",
            "--output-coupling-loss-db",
            "0",
            "--max-il-db",
            "0.75",
            "--report-reference-il",
            "--kt-points",
            "5",
            "--dz-nm",
            ".2",
            "--wavelength-points",
            "11",
            "--out-dir",
            str(tmp_path),
        ]
    )
    result = json.loads((tmp_path / "summary.json").read_text())
    assert result["points"][-1]["status"] == "Voltage outside V-F table"
    with (tmp_path / "spectrum.csv").open() as f:
        alpha = {
            float(r["voltage_V"]): float(r["alpha_TE_cm-1"])
            for r in csv.DictReader(f)
            if float(r["wavelength_nm"]) == 1300.0
        }
    assert alpha[0.0] == result["points"][0]["absorption_at_1300"]["TE"]
    assert result["device"]["TE"]["dB"]["dynamic_er"] == pytest.approx(
        10 / np.log(10) * 0.1 * 0.01 * (alpha[-1.5] - alpha[0.0])
    )
    assert result["device"]["TE"]["dB"]["static_er"] is None
    # Explicit zero overrides the output transition. The reference is a separate path.
    propagation = 10 / np.log(10) * 0.1 * 0.01 * alpha[0.0]
    te = result["device"]["TE"]
    assert te["dB"]["on_il"] == pytest.approx(propagation + 0.85)
    assert te["meets_target"]["on_il"] is False
    assert te["reference_on_il_dB"] == pytest.approx(propagation + 4.9)
    field = pd.read_csv(tmp_path / "field_1300nm.csv").set_index("voltage_V")
    assert field.loc[0, "propagation_TE_loss_dB"] == pytest.approx(propagation)
    assert field.loc[0, "device_TE_loss_dB"] == pytest.approx(te["dB"]["on_il"])
    assert field.loc[0, "reference_TE_IL_dB"] == pytest.approx(te["reference_on_il_dB"])
    assert pd.isna(field.loc[-5, "device_TE_loss_dB"])
    assert (tmp_path / "te_absorption.png").read_bytes().startswith(b"\x89PNG")


def test_transmission_calibration_separates_common_loss_and_held_out_points():
    # K * scale = 2 dB/a.u.; the well already absorbs at 0 V.
    summary = dict(
        unit="a.u.",
        settings=dict(gamma=0.25, length_um=100),
        points=[
            dict(
                voltage_V=-i,
                field_kV_cm=30 + i * 25,
                status="evaluated",
                absorption_at_1300={"TE": 1 + i},
            )
            for i in range(4)
        ],
    )
    measured = pd.DataFrame(
        dict(
            voltage_V=[-1, 0, -2, -3],
            transmission_dB=[-8, -6, -11, -15],
            role=["fit", "reference", "check", "check"],
        )
    )
    table, scale, offset = fit_transmission(summary, measured)
    assert scale == pytest.approx(2 * np.log(10) / (10 * 0.25 * 0.01))
    assert offset == pytest.approx(4)
    row = drive_comparison(table, [1]).iloc[-1]
    assert row.both_held_out
    assert row.ON_IL_model_dB == pytest.approx(10)
    assert row.ER_model_dB == pytest.approx(2)
    assert row.ER_measured_dB == pytest.approx(4)


def test_spectral_fit_recovers_shift_and_total_width_without_target_wavelength():
    # A Gaussian of constant area has an analytic broadened spectrum.
    voltage = [0, -1, -2, -3]
    centers = np.array([975, 965, 955, 945])[:, None]

    def spectrum(wavelengths, shift, width):
        delta = 1e6 * HC_EV_UM / wavelengths - centers - shift
        values = np.exp(-4 * np.log(2) * (delta / width) ** 2) / width
        return pd.DataFrame(values, index=voltage, columns=wavelengths)

    raw = spectrum(np.arange(1100, 1550.1, 0.5), 0, 8)
    loss = 4 + 300 * spectrum(np.array([1285, 1290, 1300, 1310, 1315]), 3.25, 26)
    expected = loss[1300].copy()
    loss[1300] = 100.0  # This entire trace must be invisible to the fit.
    loss.loc[-1, 1310] = np.nan
    settings = dict(
        gamma=0.24,
        length_um=100,
        fwhm_meV=8,
        solver="open",
        exciton_model="variational",
    )
    params, model, _, _ = calibrate(
        settings, raw, pd.Series([30, 55, 80, 105], index=voltage), loss, True
    )
    assert params["fit_count"] == 15
    assert params["edge_shift_meV"] == pytest.approx(3.25, abs=1e-4)
    assert params["fwhm_meV"] == pytest.approx(26, abs=1e-4)
    np.testing.assert_allclose(model[1300], expected, atol=1e-5)


def test_device_er_pairs_and_length_scaling():
    args = build_arg_parser().parse_args(["--length-um", "100"])
    losses = {0.0: 1.0, -0.75: 3.0, -1.5: 5.0, -5.0: 12.0}
    expected = dict(dynamic_er=0.4, static_er=0.9, on_il=0.1)
    assert device_metrics(losses, args)["dB"] == pytest.approx(expected)
    args.input_coupling_loss_db, args.output_coupling_loss_db = 0.3, 0.5
    args.dynamic_er_target_db = 0.8
    metrics = device_metrics(losses, args)
    assert metrics["minimum_length_um"] == pytest.approx(200)
    assert metrics["il_at_minimum_length_db"] == pytest.approx(1.0)
    args.length_um *= 2
    args.vpp = 0.0
    assert device_metrics(losses, args)["dB"] == pytest.approx(
        dict(dynamic_er=0.0, static_er=1.8, on_il=1.4)
    )
