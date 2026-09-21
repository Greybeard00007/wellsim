"""Exit (critical flow) condition for single-phase gas (spec 4.5).

The exit is choked when the gas would have to leave faster than its sonic velocity
to discharge at ambient pressure. Then the exit pressure floats above ambient to the
value that makes Mach = 1 at the exit area.

Sonic velocity of a real gas, isentropic:
    c^2 = k * g_c * (dp/drho)_T      with k = cp/cv
which reduces to the textbook c = sqrt(k Z R T g_c / M) when Z is constant. The
isothermal derivative (drho/dp)_T is taken from the PVT model by finite difference,
so any PVT model that gives gas density works. k is the ideal-gas cp0/cv0 of the gas at
the local temperature from the PVT model (``pvt.k_ratio(t)``, heat_capacity.py, M2.5-2)
unless a fixed value is passed (``Exit.k_override`` in the case schema reproduces the
pre-M2.5-2 constant 1.28). The real-gas isentropic exponent at high pressure is not
modelled (docs/TODO-M3.md).

The same Mach number is used in the marching integrator's acceleration term so that
the integrator's singularity and the choke criterion coincide.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING

from wellsim.core.numerics import bracket_upward, brent
from wellsim.core.pvt.base import M_AIR, P_SC, R_PSIA_FT3, T_SC_R

if TYPE_CHECKING:
    from wellsim.core.pvt.base import PVTModel, PVTState

__all__ = [
    "G_C",
    "gas_mass_rate",
    "drho_dp_isothermal",
    "sonic_velocity",
    "sonic_pressure",
    "ExitState",
    "exit_state",
]

G_C = 32.174  # lbm ft / (lbf s2)


def gas_mass_rate(q_mscfd: float, gas_sg: float) -> float:
    """lbm/s from a standard gas rate in Mscf/d (Z = 1 at standard conditions)."""
    rho_sc = P_SC * M_AIR * gas_sg / (R_PSIA_FT3 * T_SC_R)  # lbm/scf
    return q_mscfd * 1000.0 * rho_sc / 86400.0


def drho_dp_isothermal(pvt: "PVTModel", p: float, t: float, rho: float | None = None) -> float:
    """(drho/dp)_T in lbm/ft3 per psi, the inverse of the analytic (dp/drho)_T carried on
    the PVT state (M2.5-3a: (R T / M)(Z + rho_r dZ/drho_r) for DAK). ``rho`` is accepted for
    backward compatibility and unused."""
    return 1.0 / pvt.state(p, t).dp_drho_t


def sonic_velocity(
    pvt: "PVTModel",
    p: float,
    t: float,
    k: float | None = None,
    rho: float | None = None,
    state: "PVTState | None" = None,
) -> float:
    """Isentropic real-gas sonic velocity, ft/s: c^2 = k g_c (dp/drho)_T. ``k`` None means
    the PVT model's ideal-gas cp0/cv0 at ``t``; a number is used as given (override).
    Pass ``state`` (from ``pvt.state(p, t)``) to reuse an existing Z solve; ``rho`` is
    accepted for backward compatibility and unused."""
    if k is None:
        k = pvt.k_ratio(t)
    st = state if state is not None else pvt.state(p, t)
    d = st.dp_drho_t
    if d is None or d <= 0.0:
        raise ValueError(f"non-positive (dp/drho)_T at p = {p} psia, T = {t} degF")
    return math.sqrt(k * G_C * 144.0 * d)


@dataclass(frozen=True)
class ExitState:
    p: float  # psia at the exit
    t: float  # degF
    p_ambient: float  # psia
    rho: float  # lbm/ft3
    v: float  # ft/s
    c: float  # sonic velocity, ft/s
    mach: float
    choked: bool
    area: float  # ft2

    def as_dict(self) -> dict:
        return {
            "p": self.p, "t": self.t, "p_ambient": self.p_ambient, "rho": self.rho, "v": self.v,
            "sonic_velocity": self.c, "mach": self.mach, "choked": self.choked, "area_ft2": self.area,
        }


def _mach(pvt, p, t, w, area, k):
    st = pvt.state(p, t)  # one Z solve for density and sonic velocity
    rho = st.rho_g
    v = w / (rho * area)
    c = sonic_velocity(pvt, p, t, k, state=st)
    return v / c, rho, v, c


def sonic_pressure(pvt: "PVTModel", w: float, t: float, area: float, p_lo: float, k: float | None = None) -> float:
    """Pressure at which mass rate ``w`` (lbm/s) through ``area`` (ft2) at ``t`` is exactly
    Mach 1. ``p_lo`` must be a pressure at which Mach >= 1 (the bracket grows upward from it).
    Used for a choked exit and for a choked internal restriction."""
    ma0 = _mach(pvt, p_lo, t, w, area, k)[0]
    if ma0 < 1.0:
        raise ValueError(f"sonic_pressure: Mach {ma0:.4f} < 1 at p_lo {p_lo:.2f} psia; nothing to solve")
    if ma0 == 1.0:
        return p_lo

    def g(p: float) -> float:
        return _mach(pvt, p, t, w, area, k)[0] - 1.0

    a, fa, b, fb = bracket_upward(g, p_lo, ma0 - 1.0)
    return brent(g, a, b, fa=fa, fb=fb, xtol=1e-6, rtol=1e-10)


def exit_state(
    pvt: "PVTModel",
    q_mscfd: float,
    p_ambient: float,
    t_exit: float,
    area: float,
    k: float | None = None,
) -> ExitState:
    """Exit pressure and Mach number for a gas rate ``q_mscfd`` discharging into ``p_ambient``.

    If Mach at ambient pressure is <= 1 the exit is unchoked at ambient pressure.
    Otherwise the exit pressure is raised until Mach = 1 (Mach falls monotonically with
    pressure because density rises faster than sonic velocity).
    """
    w = gas_mass_rate(q_mscfd, pvt.gas_sg)
    if w <= 0.0:
        rho = pvt.gas_density(p_ambient, t_exit)
        return ExitState(p_ambient, t_exit, p_ambient, rho, 0.0, sonic_velocity(pvt, p_ambient, t_exit, k, rho),
                         0.0, False, area)
    ma, rho, v, c = _mach(pvt, p_ambient, t_exit, w, area, k)
    if ma <= 1.0:
        return ExitState(p_ambient, t_exit, p_ambient, rho, v, c, ma, False, area)
    p_star = sonic_pressure(pvt, w, t_exit, area, p_ambient, k)
    ma, rho, v, c = _mach(pvt, p_star, t_exit, w, area, k)
    return ExitState(p_star, t_exit, p_ambient, rho, v, c, ma, True, area)
