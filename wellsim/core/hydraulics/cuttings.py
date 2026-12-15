"""Cuttings slip and transport in the annulus (D4).

Slip velocity of a cutting taken as a sphere of diameter d (conservative: discs and chips
settle slower than the sphere of the same size), from the force balance

    V_s = sqrt(4 g d (rho_c - rho_m) / (3 C_d rho_m)),

with the drag coefficient of Schiller and Naumann (MEMORY), C_d = 24/Re (1 + 0.15 Re^0.687)
for Re < 1000 and 0.44 above, at a particle Reynolds number built from the mud's apparent
viscosity at the characteristic particle shear rate V_s / d (MEMORY choice, common in the
non-Newtonian settling literature). Solved by bisection on V_s.

The yield stress is NOT credited with holding cuttings up while the mud is flowing (the
flow shears it out); a static-suspension indicator Y = tau_y / (g d (rho_c - rho_m)) is
reported, with Y > 0.048 as the sphere-suspension threshold (Beris et al. 1985, MEMORY).

Transport ratio R_t = 1 - V_s / V_a with V_a the mean annular velocity up. The ECD from a
cuttings load C (volume fraction in the annulus) is rho_m (1 - C) + rho_c C; C is an input
assumption, because backreaming generates cuttings at a rate nothing here predicts.
Valid for near-vertical hole only: above about 30 degrees cuttings form beds and this model
does not apply (warned).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from wellsim.core.hydraulics.rheology import HerschelBulkley
from wellsim.core.constants import G_C

__all__ = ["slip_velocity", "SlipResult", "suspension_number", "BERIS_Y"]

BERIS_Y = 0.048


@dataclass(frozen=True)
class SlipResult:
    v_slip: float  # ft/s
    re_p: float
    cd: float
    mu_app_cp: float


def _cd(re: float) -> float:
    if re <= 0.0:
        return math.inf
    return 24.0 / re * (1.0 + 0.15 * re ** 0.687) if re < 1000.0 else 0.44


def slip_velocity(hb: HerschelBulkley, rho_m: float, rho_c: float, d_in: float) -> SlipResult:
    """Terminal slip velocity (ft/s) of a sphere ``d_in`` inches across, densities lbm/ft3."""
    d = d_in / 12.0
    drho = rho_c - rho_m
    if drho <= 0.0:
        return SlipResult(0.0, 0.0, math.inf, math.nan)

    def mismatch(v):
        gam = v / d
        mu = hb.stress(gam) / 100.0 / gam  # lbf s/ft2
        re = rho_m * v * d / (mu * G_C)
        cd = _cd(re)
        return v - math.sqrt(4.0 * G_C * d * drho / (3.0 * cd * rho_m)), re, cd, mu

    lo, hi = 1e-8, 50.0
    if mismatch(lo)[0] >= 0.0:
        return SlipResult(0.0, 0.0, math.inf, math.nan)
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if mismatch(mid)[0] < 0.0:
            lo = mid
        else:
            hi = mid
        if hi / lo - 1.0 < 1e-10:
            break
    _, re, cd, mu = mismatch(hi)
    return SlipResult(hi, re, cd, mu / 2.0885434e-5)


def suspension_number(hb: HerschelBulkley, rho_m: float, rho_c: float, d_in: float) -> float:
    """Y = tau_y / (g d (rho_c - rho_m)), dimensionless (stress and weight per area in lbf/ft2)."""
    drho = rho_c - rho_m
    if drho <= 0.0:
        return math.inf
    return hb.tau_y_psf / ((d_in / 12.0) * drho)  # g/g_c = 1 lbf/lbm
