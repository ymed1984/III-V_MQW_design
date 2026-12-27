"""Open-boundary QCSE on the full MQW at 300 K.

The pole search and optical spectral functions use the same retarded resolvent.
Energies are in eV and distances in nm. See docs/eam_physics.md.
"""

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.signal import fftconvolve
from scipy.special import airye

from BasicMQWDesign import HBAR2_OVER_2M0_EV_NM2 as T, HBAR, HC_EV_UM
from eam_exciton import direct_excitons
from eam_junction import layer_tilt


class OpenBand:
    """BenDaniel-Duke chain with outgoing or decaying exterior solutions."""

    def __init__(self, profile, field_kv_cm, band, pad_nm=0.0):
        shift, slope = layer_tilt(profile, field_kv_cm)
        if band == "e":
            mass = profile.me_z
            potential = profile.V_e_eV + shift
        else:
            mass = {"hh": profile.mhh_z, "lh": profile.mlh_z}[band]
            gap = profile.Eg_hh_eV if band == "hh" else profile.Eg_lh_eV
            potential = gap - profile.V_e_eV - shift
            slope = -slope

        self.dz = profile.dz_nm
        left, right = np.flatnonzero(profile.layer_kind != "sch")[[0, -1]]
        # The exterior SCH has a linear potential. Its analytic solution can
        # be matched at the interface or further into the SCH for convergence.
        pad = round(pad_nm / self.dz)
        if pad_nm < 0 or (pad_nm and not pad) or pad > min(left, len(mass) - 1 - right):
            raise ValueError("Matching distance must fit inside both SCH layers")
        domain = slice(left - pad, right + 1 + pad)
        edge = np.array([domain.start, domain.stop - 1])
        outside = edge + np.array([-1, 1])
        # With no SCH, continue the outer barrier material instead.
        out = np.clip(outside, 0, len(mass) - 1)
        self.slope = slope[out] * np.array([-1, 1])
        self.face = (
            potential[out] + np.where(out == edge, 0.5, -0.5) * self.dz * self.slope
        )
        self.lead_t = T / mass[out]
        self.end_t = T / mass[edge]
        self.mqw = profile.layer_kind[domain] != "sch"
        self.v = potential[domain]
        m = mass[domain]
        self.hop = 2 * T / (m[:-1] + m[1:]) / self.dz**2
        self.diag = self.v + np.r_[0, self.hop] + np.r_[self.hop, 0]
        indices = np.flatnonzero(profile.layer_kind[domain] == "well")
        grids = np.split(indices, np.flatnonzero(np.diff(indices) > 1) + 1)
        self.wells = [slice(g[0], g[-1] + 1) for g in grids if len(g)]

    def boundary(self, energy):
        """Self-energy and its energy derivative at both outer cell faces."""
        t, f = self.lead_t, self.slope
        delta = self.face - np.asarray(energy, dtype=complex)[..., None]
        if np.all(f == 0):
            r = np.where(delta.real >= 0, -np.sqrt(delta / t), 1j * np.sqrt(-delta / t))
            dr = -1 / (2 * t * r)
        else:
            # Outward coordinate s. Ai decays uphill, Bi+i Ai is outgoing
            # downhill, proportional to Ai(exp(2πi/3) x). Scaling cancels.
            length = np.cbrt(t / abs(f))
            rotation = np.where(f < 0, np.exp(2j * np.pi / 3), 1)
            x = delta / (abs(f) * length)
            ai, aip, _, _ = airye(rotation * x)
            r = np.sign(f) * rotation * (aip / ai) / length
            dr = (r * r - delta / t) / f
        # Match psi and (1/m) dpsi/ds across the half-cell to the face.
        den = 1 - 0.5 * self.dz * t * r / self.end_t
        return -t * r / (self.dz * den), -t * dr / (self.dz * den**2)

    def pole(self, well):
        """Complex ground resonance from the zero of 1/<u|G(E)|u>."""
        # The small Dirichlet solve supplies only a local trial vector.
        n = min(round(2.5 / self.dz), well.start, len(self.v) - well.stop)
        a, b = well.start - n, well.stop + n
        e, u = eigh_tridiagonal(
            self.diag[a:b], -self.hop[a : b - 1], select="i", select_range=(0, 0)
        )
        seed = np.zeros_like(self.v)
        seed[a:b] = u[:, 0]
        energy = e[0] - 1e-7j
        mat = np.zeros((3, len(seed)), complex)
        mat[0, 1:] = mat[2, :-1] = self.hop
        for _ in range(24):
            sigma, dsigma = self.boundary(energy)
            mat[1] = energy - self.diag
            mat[1, [0, -1]] -= sigma
            v = solve_banded((1, 1), mat, seed)
            g = seed @ v
            v /= g
            residual = abs(1 / g)
            if residual < 1e-11:
                break
            # G is complex symmetric. Here the derivative needs a transpose,
            # not the Hermitian norm used for the finite-region density.
            derivative = v @ v - dsigma @ v[[0, -1]] ** 2
            energy -= 1 / (g * derivative)
        else:
            raise ValueError("Open-boundary pole iteration did not converge")
        width = -2 * energy.imag
        if width < -1e-10 or not np.isfinite(energy):
            raise ValueError("Non-decaying pole on the wrong energy sheet")
        # A width below the root tolerance has no resolved lifetime.
        width = width if width > 1e-11 else 0.0
        # Normalize only on the MQW. Siegert states need not be square
        # integrable in the semi-infinite exterior.
        v /= np.sqrt(self.dz) * np.linalg.norm(v[self.mqw])
        density = abs(v) ** 2 * self.dz
        return dict(
            energy_eV=energy.real,
            relative_to_well_center_meV=1e3 * (energy.real - self.v[well].mean()),
            escape_fwhm_meV=1e3 * width,
            lifetime_ps=1e12 * HBAR / width if width else None,
            well_fraction=density[well].sum(),
            residual_eV=residual,
        ), v[self.mqw]

    def _surface(self, energy, starts, step):
        """Eliminate the exterior up to each well using tridiagonal Schur complements."""
        sigma = self.boundary(energy)[0][:, 0 if step == 1 else 1]
        i = 0 if step == 1 else len(self.diag) - 1
        for j in range(len(starts))[::step]:
            pos, energy_slice = starts[j]
            while i != pos:
                hop = self.hop[i if step == 1 else i - 1]
                sigma = hop**2 / (energy - self.diag[i] - sigma)
                i += step
            yield j, sigma[energy_slice].copy()

    def spectral(self, grid, eta, kernel, modes):
        """Well-projected, Gaussian-smoothed spectral matrices of the open chain."""
        step = grid[1] - grid[0]
        centers = np.array([self.v[w].mean() for w in self.wells])
        anchors = np.rint((centers - centers.min()) / step).astype(int)
        energy = (
            centers.min()
            + grid[0]
            + step * np.arange(anchors.max() + len(grid))
            + 1j * eta
        )
        slices = [slice(i, i + len(grid)) for i in anchors]
        left = dict(
            self._surface(energy, [(w.start, s) for w, s in zip(self.wells, slices)], 1)
        )
        right = dict(
            self._surface(
                energy, [(w.stop - 1, s) for w, s in zip(self.wells, slices)], -1
            )
        )
        greens = np.empty((len(slices), len(grid), modes, modes), complex)
        for j, (w, s) in enumerate(zip(self.wells, slices)):
            n = w.stop - w.start
            # Orthonormal local cosine modes include a constant at the
            # interfaces. They compress the dipole vertex, not the Hamiltonian.
            basis = np.cos(np.pi * (np.arange(n)[:, None] + 0.5) * np.arange(modes) / n)
            basis *= np.sqrt(2 / n)
            basis[:, 0] /= np.sqrt(2)
            mat = np.zeros((3, n), complex)
            mat[0, 1:] = mat[2, :-1] = self.hop[w.start : w.stop - 1]
            for i, z in enumerate(energy[s]):
                mat[1] = z - self.diag[w]
                mat[1, [0, -1]] -= (left[j][i], right[j][i])
                greens[j, i] = basis.T @ solve_banded(
                    (1, 1), mat, basis, check_finite=False
                )
        # Shift the integration contour back in the analytic Gaussian.
        # There is no numerical Lorentzian tail from the positive imaginary shift.
        spectra = (
            -fftconvolve(greens, kernel[None, :, None, None], mode="valid", axes=1).imag
            / np.pi
        )
        return centers.min() + step * anchors, spectra


def _joint_spectrum(electron, hole, step):
    """Per-well Tr[A_e * A_h], including resonances and the continuum."""
    n = electron.shape[1]
    size = next_fast_len(2 * n - 1)
    a = rfft(electron, size, axis=1)
    b = rfft(hole, size, axis=1)
    pair = irfft(np.einsum("wimn,winm->wi", a, b), size, axis=1)[:, : 2 * n - 1] * step
    if not np.isfinite(pair).all() or np.min(pair) < -1e-8 * np.max(pair):
        raise ValueError("Unresolved open spectral density")
    return np.maximum(pair, 0)


def open_spectrum(
    base,
    wavelength_nm,
    field_kv_cm,
    *,
    wells,
    kt_max,
    kt_points,
    fwhm_meV,
    binding_meV=None,
    exciton_weight_meV=None,
    exciton_model="fixed",
    edge_shift_meV=0.0,
    pad_nm=0.0,
    modes=8,
    window_eV=0.32,
    samples_per_sigma=3,
):
    """Open continuum with either a shifted spectrum or direct 1s excitons."""
    if exciton_model not in ("fixed", "variational"):
        raise ValueError("Unknown exciton model")
    if exciton_model == "variational" and (
        binding_meV is not None or exciton_weight_meV is not None
    ):
        raise ValueError(
            "Fixed binding and weight cannot be used with variational excitons"
        )
    if exciton_model == "fixed" and (binding_meV is None or exciton_weight_meV is None):
        raise ValueError("Fixed excitons require binding and weight")
    photons = 1000 * HC_EV_UM / wavelength_nm
    # A positive shift raises all optical transition energies. The carrier
    # potentials, resonance poles, dipole areas and tunneling widths stay fixed.
    unshifted_photons = photons - 1e-3 * edge_shift_meV
    sigma = 1e-3 * fwhm_meV / np.sqrt(16 * np.log(2))  # half the variance per carrier
    step = sigma / samples_per_sigma
    # Keep the single-particle windows wider than the requested excess energy.
    window_eV = max(window_eV, unshifted_photons.max() - base.Eg_hh_eV.min() + 0.18)
    half = int(np.ceil(window_eV / step))
    pad = int(np.ceil(9 * samples_per_sigma))
    eta = 1.5 * sigma
    t = np.arange(-pad, pad + 1) * step
    gaussian = (
        np.exp(-0.5 * ((t - 1j * eta) / sigma) ** 2)
        * step
        / (np.sqrt(2 * np.pi) * sigma)
    )
    grid = np.arange(-half - pad, half + pad + 1) * step
    pair_grid = np.arange(-2 * half, 2 * half + 1) * step
    e = OpenBand(base, field_kv_cm, "e", pad_nm)
    if len(e.wells) != wells or min(w.stop - w.start for w in e.wells) < modes:
        raise ValueError("z grid does not resolve the well projection basis")
    e0, ae = e.spectral(grid, eta, gaussian, modes)
    hh = OpenBand(base, field_kv_cm, "hh", pad_nm)
    lh = OpenBand(base, field_kv_cm, "lh", pad_nm)
    response = np.zeros((2, len(photons)))
    mask = base.layer_kind == "well"
    ks = np.linspace(0, kt_max, kt_points)
    for h, strength, mass in (
        (hh, (1.0, 0.0), base.mhh_xy),
        (lh, (1 / 3, 4 / 3), base.mlh_xy),
    ):
        h0, ah = h.spectral(grid, eta, gaussian, modes)
        pairs = _joint_spectrum(ae, ah, step)
        beta = T * np.mean(1 / base.me_xy[mask] + 1 / mass[mask])
        # Parabolic in-plane dispersion, using the well masses. Sum dipole
        # intensities between wells, retaining propagation through the full stack.
        total = np.zeros_like(photons)
        for threshold, pair in zip(e0 + h0, pairs):
            detuning = unshifted_photons - threshold
            line = CubicSpline(pair_grid, pair, extrapolate=False)
            radial = np.nan_to_num(line(detuning[None, :] - beta * ks[:, None] ** 2))
            total += np.trapezoid(ks[:, None] * radial, ks, axis=0)
            if exciton_model == "fixed":
                total += (
                    1e-3
                    * exciton_weight_meV
                    / (2 * beta)
                    * np.nan_to_num(line(detuning + 1e-3 * binding_meV))
                )
        response += np.array(strength)[:, None] * total

    # One search per well gives representative poles, not a complete basis.
    # In a coupled miniband several seeds may converge to the same pole.
    info = {
        "transitions": [],
        "projection_modes": modes,
        "single_particle_half_window_eV": half * step,
        "energy_step_eV": step,
        "sch_match_nm": pad_nm,
    }
    vectors = {}
    for key, chain in (("electron", e), ("hole", hh)):
        states, waves = zip(*(chain.pole(w) for w in chain.wells))
        info[key] = list(states)
        vectors[key] = np.array(waves)
    for i, (el, hole) in enumerate(zip(info["electron"], info["hole"])):
        info["transitions"].append(
            dict(
                well=i + 1,
                energy_eV=el["energy_eV"] + hole["energy_eV"],
                escape_fwhm_meV=el["escape_fwhm_meV"] + hole["escape_fwhm_meV"],
            )
        )
    response = np.maximum(response, 0) / base.active_nm
    if exciton_model == "variational":
        contribution, info["excitons"] = direct_excitons(
            base, info["transitions"], vectors, photons, fwhm_meV, edge_shift_meV
        )
        response[0] += contribution
    return response, info, vectors, True
