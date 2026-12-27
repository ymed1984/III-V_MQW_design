"""Weak-probe QCSE absorption from confined states of the full MQW stack at 300 K."""

from dataclasses import replace

import numpy as np
from scipy.optimize import linear_sum_assignment

from BasicMQWDesign import HBAR2_OVER_2M0_EV_NM2, HC_EV_UM
from kp_solver import MQWProfile, solve_scalar_states, solve_valence_kp_states


def field_profile(profile: MQWProfile, field_kv_cm: float) -> MQWProfile:
    # Common reference: Ec + Vhole gives the corresponding local strained gap.
    # 1 kV/cm across 1 nm is 1e-4 V. Opposite charges cancel the potential origin.
    conduction = profile.V_e_eV + 1e-4 * field_kv_cm * profile.z_nm
    return replace(
        profile,
        V_e_eV=conduction,
        V_hh_eV=profile.Eg_hh_eV - conduction,
        V_lh_eV=profile.Eg_lh_eV - conduction,
    )


def _localization(density, wells, edge, dz):
    probabilities = [float(density[indices].sum() * dz) for indices in wells]
    boundary = float(density[edge].sum() * dz)
    return {
        "per_well": probabilities,
        "edge": boundary,
        "confined": sum(probabilities) >= 0.5 and boundary < 0.05,
    }


def _gaussian(delta, sigma):
    return np.exp(-0.5 * (delta / sigma) ** 2) / (np.sqrt(2 * np.pi) * sigma)


def _states_below(potential, mass, cutoff, dz):
    """1D phase-space estimate for selecting a sufficiently wide eigenvalue window."""
    k_z = np.sqrt(np.maximum(cutoff - potential, 0) * mass / HBAR2_OVER_2M0_EV_NM2)
    return int(np.ceil(dz * np.sum(k_z) / np.pi))


def absorption_spectrum(
    base,
    wavelength_nm,
    field_kv_cm,
    *,
    wells,
    barrier_nm,
    kt_max,
    kt_points,
    electron_states,
    hole_states,
    fwhm_meV,
    binding_meV,
    exciton_weight_meV,
):
    """Continuum k dk integration plus broadened 1s resonances at k=0.

    Relative strength per total well thickness. Exciton integrated weight is
    an adjustable equivalent width times the parabolic pair's 2D joint DOS.
    """
    profile = field_profile(base, field_kv_cm)
    dz = profile.dz_nm
    mask = profile.layer_kind == "well"
    indices = np.flatnonzero(mask)
    well_grids = np.split(indices, np.flatnonzero(np.diff(indices) > 1) + 1)
    if len(well_grids) != wells or any(len(grid) < 2 for grid in well_grids):
        raise ValueError("z grid does not resolve all wells; reduce --dz-nm")
    # Include states of wells at the high-potential end of the tilted stack.
    # Budget a margin for discretization and the two valence ladders.
    if electron_states is None:
        cutoff = profile.V_e_eV[mask].max() + 0.15
        electron_states = max(
            3 * wells, _states_below(profile.V_e_eV, profile.me_z, cutoff, dz) + wells
        )
    if hole_states is None:
        cutoff = max(profile.V_hh_eV[mask].max(), profile.V_lh_eV[mask].max()) + 0.12
        hole_states = max(
            6 * wells,
            _states_below(profile.V_hh_eV, profile.mhh_z, cutoff, dz)
            + _states_below(profile.V_lh_eV, profile.mlh_z, cutoff, dz)
            + 2 * wells,
        )
    edge = np.abs(profile.z_nm) > profile.total_nm / 2 - barrier_nm / 4
    energy = 1000 * HC_EV_UM / wavelength_nm
    sigma = fwhm_meV * 0.001 / np.sqrt(8 * np.log(2))
    spectrum = np.zeros((2, len(energy)))
    kt_grid = np.linspace(0, kt_max, kt_points)
    dk = kt_grid[1] - kt_grid[0]
    zone_center = {}
    wavefunctions = {}
    for i, kt in enumerate(kt_grid):
        # Shift-invert below the lower spectral bound even when bands tilt below zero.
        e = solve_scalar_states(
            profile.V_e_eV,
            profile.me_z,
            dz,
            electron_states,
            kt,
            profile.me_xy,
            float(profile.V_e_eV.min() - 0.01),
        )
        mix_bound = (
            np.sqrt(3) * HBAR2_OVER_2M0_EV_NM2 * max(abs(profile.gamma2)) * kt**2
        )
        lower = min(profile.V_hh_eV.min(), profile.V_lh_eV.min()) - mix_bound
        h = solve_valence_kp_states(profile, kt, hole_states, float(lower - 0.01))
        eloc = [_localization(s.psi**2, well_grids, edge, dz) for s in e]
        hloc = [_localization(s.hh**2 + s.lh**2, well_grids, edge, dz) for s in h]
        if i == 0:
            zone_center = {
                "electron": [dict(m, energy_eV=s.energy_eV) for m, s in zip(eloc, e)],
                "hole": [
                    dict(m, energy_eV=s.energy_eV, hh_weight=s.hh_weight)
                    for m, s in zip(hloc, h)
                ],
                "transitions": [],
            }
            wavefunctions = {
                "electron": np.stack([s.psi for s in e]),
                "hole": np.stack([np.r_[s.hh, s.lh] for s in h]),
            }
        radial_weight = kt * dk * (0.5 if i == kt_points - 1 else 1.0)
        for ei, electron in enumerate(e):
            if not eloc[ei]["confined"]:
                continue
            for hi, hole in enumerate(h):
                if not hloc[hi]["confined"]:
                    continue
                hh = (dz * np.dot(electron.psi, hole.hh)) ** 2
                lh = (dz * np.dot(electron.psi, hole.lh)) ** 2
                strength = np.array([hh + lh / 3, 4 * lh / 3])
                transition = electron.energy_eV + hole.energy_eV
                line = radial_weight * _gaussian(energy - transition, sigma)
                if i == 0:
                    zone_center["transitions"].append(
                        {
                            "electron_index": ei,
                            "hole_index": hi,
                            "energy_eV": transition,
                            "strength_TE": strength[0],
                            "strength_TM": strength[1],
                        }
                    )
                    inv_mu = dz * (
                        np.sum(electron.psi**2 / profile.me_xy)
                        + np.sum(
                            hole.hh**2 / profile.mhh_xy + hole.lh**2 / profile.mlh_xy
                        )
                    )
                    joint_dos = 1 / (2 * HBAR2_OVER_2M0_EV_NM2 * inv_mu)
                    line += (
                        joint_dos
                        * exciton_weight_meV
                        * 0.001
                        * _gaussian(energy - transition + binding_meV * 0.001, sigma)
                    )
                spectrum += strength[:, None] * line
    # Trace coverage is independent of the choice of basis in a degenerate multiplet.
    coverage = {}
    for species in wavefunctions:
        retained = [s["per_well"] for s in zone_center[species] if s["confined"]]
        coverage[species] = np.sum(retained, axis=0) if retained else np.zeros(wells)
    zone_center["well_coverage"] = coverage
    valid = all(np.min(p) >= 0.5 for p in coverage.values())
    return spectrum / profile.active_nm, zone_center, wavefunctions, valid


def track_states(previous, current, dz, diagnostics):
    """Record a one-to-one maximum-overlap assignment between adjacent fields."""
    for species, vectors in current.items():
        overlap = np.abs(previous[species].conj() @ vectors.T * dz) ** 2
        old, new = linear_sum_assignment(-overlap)
        for a, b in zip(old, new):
            diagnostics[species][b].update(
                previous_index=int(a), overlap_squared=float(overlap[a, b])
            )
