"""Dark, fully depleted InP p-i-n with charge-free SCHs and MQW at 300 K."""

import numpy as np
from scipy.constants import Boltzmann, elementary_charge as q, epsilon_0
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit

from BasicMQWDesign import BIN


def _fermi_level(ratio):
    """Inverse of the normalized Fermi-Dirac integral F_{1/2}."""

    def residual(eta):
        integral, _ = quad(lambda x: np.sqrt(x) * expit(eta - x), 0, np.inf)
        return 2 * integral / np.sqrt(np.pi) - ratio

    return brentq(residual, -100, 100)


def inp_depletion(design, doping_cm3, voltages):
    """Return the previous Bowers V-F model, recomputed for this layer stack.

    The InP doping on each side is approximated by its value at the i-layer.
    No mobile charge, background doping or sheet charge inside the i-region.
    """
    nd, na = doping_cm3
    if min(nd, na) <= 0:
        raise ValueError("InP donor and acceptor concentrations must be positive")
    inp = BIN["InP"]
    # InP effective densities of states, cm^-3 (Lim, U. Michigan, Table 3.5).
    kT = Boltzmann * 300 / q
    vbi = inp.Eg_eV + kT * (_fermi_level(nd / 5.7e17) + _fermi_level(na / 1.1e19))
    dw = design["wells"] * design["well_nm"] * 1e-9
    db = (design["wells"] + 1) * design["barrier_nm"] * 1e-9
    ew = epsilon_0 * design["well"]["eps_static"]
    eb = epsilon_0 * design["barrier"]["eps_static"]
    sch = design.get("sch")
    ds = (sch["n_nm"] + sch["p_nm"]) * 1e-9 if sch else 0
    es = epsilon_0 * sch["material"]["eps_static"] if sch else None
    si = dw / ew + db / eb + (ds / es if sch else 0)
    # D is charge/area in SI. The two triangular InP drops give the D² term.
    b = (1 / (nd * 1e6) + 1 / (na * 1e6)) / (2 * q * epsilon_0 * inp.eps_static)
    rows = []
    for v in voltages:
        u = vbi - v
        if v > 0 or u <= 0:
            raise ValueError(
                "Use nonpositive terminal voltages and positive junction drop"
            )
        displacement = 2 * u / (si + np.sqrt(si**2 + 4 * b * u))
        vm = displacement * (dw / ew + db / eb)
        rows.append(
            dict(
                voltage_V=v,
                field_kV_cm=vm / (dw + db) / 1e5,
                well_kV_cm=displacement / ew / 1e5,
                barrier_kV_cm=displacement / eb / 1e5,
                sch_kV_cm=displacement / es / 1e5 if sch else None,
                Vbi_V=vbi,
                V_MQW=vm,
                V_SCH=displacement * ds / es if sch else 0,
                V_claddings=b * displacement**2,
                depletion_n_nm=displacement / (q * nd * 1e6) * 1e9,
                depletion_p_nm=displacement / (q * na * 1e6) * 1e9,
            )
        )
    return rows


def layer_tilt(profile, field_kv_cm):
    """Energy shift in eV for electrons. The input field is the MQW average."""
    mqw = profile.layer_kind != "sch"
    inverse_eps = 1 / profile.eps_static
    slope = 1e-4 * field_kv_cm * inverse_eps / inverse_eps[mqw].mean()
    shift = (np.cumsum(slope) - 0.5 * slope) * profile.dz_nm
    return shift - shift[mqw].mean(), slope
