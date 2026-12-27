"""Direct e1–HH1 excitons in an open MQW. See docs/eam_physics.md."""

import numpy as np
from scipy.constants import elementary_charge, epsilon_0
from scipy.optimize import minimize_scalar
from scipy.signal import correlate
from scipy.special import roots_legendre, voigt_profile

from BasicMQWDesign import HBAR, HBAR2_OVER_2M0_EV_NM2 as T, HC_EV_UM


def variational_1s(p_e, p_h, dz_nm, beta, coulomb, order=64):
    """Return binding [eV] and exponential radius [nm] for cell probabilities.

    beta = hbar²/(2 mu) [eV nm²], coulomb = e²/(4 pi epsilon) [eV nm].
    The Hankel transform of the 1s density is (1 + (q a/2)²)^(-3/2).
    Integrating in q avoids the singular kernel at z_e = z_h, rho = 0.
    """
    # Fold the cross-correlation onto nonnegative electron-hole separations.
    pair = correlate(p_e, p_h, mode="full", method="fft")
    mid = len(p_h) - 1
    prob = pair[mid:].copy()
    prob[1:] += pair[:mid][::-1]
    distance = dz_nm * np.arange(len(prob))
    # q = (2/a_2D) tan(theta). The z form factor is independent of trial a.
    a_2d = beta / coulomb
    nodes, weights = roots_legendre(order)
    theta = (nodes + 1) * np.pi / 4
    q = 2 * np.tan(theta) / a_2d
    dq = weights * np.pi / (2 * a_2d * np.cos(theta) ** 2)
    kernel = dq * (np.exp(-q[:, None] * distance) @ prob)

    def energy(a):
        return beta / a**2 - coulomb * (kernel @ (1 + (q * a / 2) ** 2) ** -1.5)

    result = minimize_scalar(
        energy,
        bounds=(0.5 * a_2d, 30 * a_2d),
        method="bounded",
        options={"xatol": 1e-6},
    )
    if not result.success or result.fun >= 0 or result.x >= 29.99 * a_2d:
        raise ValueError("Could not resolve a bound variational 1s state")
    return -result.fun, result.x


def direct_excitons(
    profile, transitions, vectors, photons, fwhm_meV, edge_shift_meV=0.0
):
    """TE contribution and per-well diagnostics, using outgoing e1 and HH1 poles."""
    mqw = profile.layer_kind != "sch"
    wells = profile.layer_kind == "well"
    beta = T * np.mean(1 / profile.me_xy[wells] + 1 / profile.mhh_xy[wells])
    eps = profile.eps_static[wells].mean()
    coulomb = elementary_charge * 1e9 / (4 * np.pi * epsilon_0 * eps)
    reference = profile.Eg_hh_eV[wells].mean()
    sigma = 1e-3 * fwhm_meV / np.sqrt(8 * np.log(2))
    # Use the MQW grid returned by pole(), independent of SCH matching planes.
    edges = np.diff(wells[mqw].astype(int), prepend=0, append=0)
    starts, stops = np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)
    # Round down on both sides if a barrier spans an odd number of cells.
    left = starts - (starts - np.r_[0, stops[:-1]]) // 2
    right = stops + (np.r_[starts[1:], mqw.sum()] - stops) // 2
    total = np.zeros_like(photons)
    rows = []
    for i, tr in enumerate(transitions):
        # Condition on one period (well plus half of both barriers). The far
        # outgoing tails of a Siegert state are not a bound-state density.
        cell = slice(left[i], right[i])
        well = slice(starts[i] - left[i], stops[i] - left[i])
        ue = vectors["electron"][i, cell]
        uh = vectors["hole"][i, cell]
        ue = ue / np.linalg.norm(ue)
        uh = uh / np.linalg.norm(uh)
        binding, radius = variational_1s(
            abs(ue) ** 2, abs(uh) ** 2, profile.dz_nm, beta, coulomb
        )
        bare_energy = tr["energy_eV"] - binding
        energy = bare_energy + 1e-3 * edge_shift_meV
        if not np.isfinite(energy) or energy <= 0:
            raise ValueError("Invalid direct exciton energy")
        # Coincident electron and hole coordinates. Discrete envelopes already
        # include sqrt(dz). The dipole is restricted to the well, as in Tr[Ae Ah].
        overlap_sq = abs(ue[well] @ uh[well]) ** 2
        contact = 2 / (np.pi * radius**2)
        oscillator = (bare_energy / reference) * overlap_sq * contact
        # 2 pi converts the 2D contact density to the continuum's k dk convention.
        area = 2 * np.pi * oscillator / profile.active_nm
        width = tr["escape_fwhm_meV"]
        rate = width / (1e15 * HBAR)
        hwhm = 0.5e-3 * width
        total += area * voigt_profile(photons - energy, sigma, hwhm)
        rows.append(
            dict(
                well=i + 1,
                e1_hh1_eV=tr["energy_eV"],
                binding_meV=1e3 * binding,
                radius_nm=radius,
                unshifted_exciton_eV=bare_energy,
                exciton_eV=energy,
                exciton_nm=1e3 * HC_EV_UM / energy,
                overlap_sq=overlap_sq,
                contact_nm2_inv=contact,
                oscillator_proxy_nm2_inv=oscillator,
                dissociation_fwhm_meV=width,
                dissociation_rate_ps_inv=rate,
                dissociation_lifetime_ps=1 / rate if rate else None,
                width_over_binding=width / (1e3 * binding),
                TE_1300_au=area
                * voigt_profile(1e3 * HC_EV_UM / 1300 - energy, sigma, hwhm),
            )
        )
    return total, rows
