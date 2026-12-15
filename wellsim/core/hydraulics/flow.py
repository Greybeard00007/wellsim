"""Frictional gradient in an annulus (inner wall moving) or a pipe bore, laminar to turbulent (D2).

Laminar is the exact Herschel-Bulkley solution of ``laminar.py``. Turbulence enters through a
generalised Reynolds number built from that solution itself: the apparent viscosity is the
Newtonian viscosity that would give the same gradient at the same stationary-wall mean
velocity V_e (slot mu_a = G h^2 / (12 V_e), pipe mu_a = G R^2 / (8 V_e)), so

    Re = rho V_e D_h / mu_a,   D_h = 2 h (slot) or D (pipe).

For the annulus V_e is the mean velocity of the stationary-wall flow at the laminar gradient,
which folds the clinging of mud to the moving pipe into the turbulent velocity the same way
Burkhardt's effective velocity does, but computed rather than read from a chart.

Above transition (MEMORY, API RP 13D style, NEEDS HAND CHECK):

    laminar below Re_1 = 3470 - 1370 n, turbulent above Re_2 = 4270 - 1370 n, linear in Re between
    Fanning f = a / Re^b,  a = (log10 n + 3.93) / 50,  b = (1.75 - log10 n) / 7
    G_turb = 2 f rho V_e^2 / (g_c D_h)

The turbulent value is never allowed below the laminar one (a turbulent flow does not have
less friction than the laminar solution at the same rate). The annulus is CONCENTRIC: an
eccentric pipe lowers the laminar loss, so concentric is the conservative side for surge and
the non-conservative side for swab is avoided only by the trip margin; stated on every result.
"""

from __future__ import annotations

import functools
import math
from dataclasses import dataclass

from wellsim.core.hydraulics import laminar as L
from wellsim.core.hydraulics.rheology import HerschelBulkley
from wellsim.core.constants import G_C

__all__ = ["FlowState", "annulus", "pipe", "G_C", "critical_re"]



@dataclass(frozen=True)
class FlowState:
    g: float  # frictional driving gradient, lbf/ft3 (psi/ft = g / 144); sign = direction of the push
    g_laminar: float
    regime: str  # laminar | transitional | turbulent | static
    re: float
    v_e: float  # ft/s, the stationary-wall mean velocity carrying the same laminar gradient
    d_h: float  # ft

    @property
    def psi_per_ft(self) -> float:
        return self.g / 144.0


def critical_re(n: float) -> tuple[float, float]:
    return 3470.0 - 1370.0 * n, 4270.0 - 1370.0 * n


def _turbulent(hb: HerschelBulkley, rho: float, v_e: float, d_h: float, g_lam: float, mu_a: float) -> tuple:
    if v_e == 0.0 or g_lam == 0.0 or mu_a <= 0.0:
        return g_lam, "laminar" if v_e else "static", 0.0
    re = rho * abs(v_e) * d_h / (mu_a * G_C)
    re1, re2 = critical_re(hb.n)
    if re <= re1:
        return g_lam, "laminar", re
    ln = math.log10(hb.n)
    a, b = (ln + 3.93) / 50.0, (1.75 - ln) / 7.0
    f = a / re ** b
    g_t = max(2.0 * f * rho * v_e * v_e / (G_C * d_h), abs(g_lam))
    if re >= re2:
        return math.copysign(g_t, g_lam), "turbulent", re
    w = (re - re1) / (re2 - re1)
    g = (1.0 - w) * abs(g_lam) + w * g_t
    return math.copysign(g, g_lam), "transitional", re


@functools.lru_cache(maxsize=262144)  # pure; the transient's friction and drag tables (Q6) ask for the same points
def annulus(hb: HerschelBulkley, rho: float, q: float, vp: float, d_outer_in: float, d_inner_in: float) -> FlowState:
    """``q`` ft3/s up the annulus (fixed frame), ``vp`` ft/s pipe velocity (+ up), diameters in
    inches, ``rho`` lbm/ft3. Slot representation of the concentric annulus."""
    do, di = d_outer_in / 12.0, d_inner_in / 12.0
    h = 0.5 * (do - di)
    w = 0.5 * math.pi * (do + di)
    g_lam = L.slot_gradient(hb, q / w, vp, h)
    q_stat = L.slot_flow(hb, g_lam, 0.0, h)  # same gradient, pipe at rest
    v_e = q_stat / h
    mu_a = abs(g_lam) * h * h / (12.0 * abs(v_e)) if v_e else 0.0
    g, regime, re = _turbulent(hb, rho, v_e, 2.0 * h, g_lam, mu_a)
    return FlowState(g, g_lam, regime, re, v_e, 2.0 * h)


def pipe(hb: HerschelBulkley, rho: float, q_rel: float, d_in: float) -> FlowState:
    """``q_rel`` ft3/s relative to the pipe wall (+ up), bore diameter in inches."""
    r = d_in / 24.0
    g_lam = L.pipe_gradient(hb, q_rel, r)
    v_e = q_rel / (math.pi * r * r)
    mu_a = abs(g_lam) * r * r / (8.0 * abs(v_e)) if v_e else 0.0
    g, regime, re = _turbulent(hb, rho, v_e, 2.0 * r, g_lam, mu_a)
    return FlowState(g, g_lam, regime, re, v_e, 2.0 * r)
