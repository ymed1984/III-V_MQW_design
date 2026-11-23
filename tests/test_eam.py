import csv
import json
from dataclasses import replace

import numpy as np
import pytest

from BasicMQWDesign import design_default
from MQWEAMDesign import device_metrics, build_arg_parser, main
from eam import absorption_spectrum
from kp_solver import build_profile_from_design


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
            )
        )
    )
    structure = tmp_path / "well.json"
    structure.write_text('{"wells":1,"well_nm":6}')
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
            "--length-um",
            "100",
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
    assert (tmp_path / "te_absorption.png").read_bytes().startswith(b"\x89PNG")


def test_device_er_pairs_and_length_scaling():
    args = build_arg_parser().parse_args(["--length-um", "100"])
    losses = {0.0: 1.0, -0.75: 3.0, -1.5: 5.0, -5.0: 12.0}
    expected = dict(dynamic_er=0.4, static_er=0.9, on_il=0.1)
    assert device_metrics(losses, args)["dB"] == pytest.approx(expected)
    args.length_um *= 2
    args.vpp = 0.0
    assert device_metrics(losses, args)["dB"] == pytest.approx(
        dict(dynamic_er=0.0, static_er=1.8, on_il=0.6)
    )
