"""Drift-flux holdup closure (M3-1): gas fraction from a Zuber-Findlay slip model
with Hasan-Kabir regime coefficients.

Standalone module: nothing in the march calls it yet (M3-2 integrates it into the
multiphase gradient). Inputs and outputs are in the march's oilfield units (ft/s,
lbm/ft3, cp, in); the surface tension is in dyne/cm. The correlations themselves are
evaluated in SI inside this module because every published constant (1.53, 0.35,
3.1, 4.0, ...) is stated in SI.

Zuber-Findlay (1965):

    v_g = C0 v_m + v_d          v_m = v_sg + v_sl
    alpha_g = v_sg / v_g        H_l = 1 - alpha_g

With C0 >= 1 and v_d >= 0 the closure gives 0 <= alpha_g < 1 for every v_sg > 0 except
annular (C0 = 1, v_d = 0), where alpha_g = v_sg / v_m.

Regime coefficients (Hasan and Kabir 1988, SPEPE May 1988 p. 263, and the 1992
annulus paper; every line MEMORY unless noted, see docs/PROVENANCE.md, M3-1):

    bubbly     C0 = 1.2   v_d = 1.53 [g sigma (rho_l - rho_g) / rho_l^2]^0.25 sin theta
                          (Harmathy 1960; the sin theta is the axial component of the
                          rise velocity, Hasan-Kabir deviated wells 1988, MEMORY; added in
                          M3-1b so that horizontal flow has v_d = 0 in every regime)
    slug       C0 = 1.2   v_d = v_TB sqrt(sin theta) (1 + cos theta)^1.2
                          pipe:    v_TB = 0.35 sqrt(g d_o (rho_l - rho_g) / rho_l)
                          annulus: v_TB = (0.30 + 0.22 d_i / d_o) sqrt(g d_o (rho_l - rho_g) / rho_l)
    churn      C0 = 1.15  v_d as slug
    annular    C0 = 1.0   v_d = 0

theta is the inclination from horizontal in degrees (90 = vertical), so sin theta is the
march's sin_theta. The bubbly and slug rise velocities, the 0.25 transition and the
annulus v_TB form are FETCHED from a secondary source (arXiv physics/0504083, which
restates Hasan-Kabir for pumping wells); the churn and annular criteria are MEMORY.

Transitions, in the order tested:

    1. v_sg <= 0                                   -> "liquid" (alpha_g = 0)
    2. v_sg > 3.1 [g sigma (rho_l - rho_g) / rho_g^2]^0.25   -> annular
       (Taitel, Barnea and Dukler 1980, adopted by Hasan-Kabir; MEMORY)
    3. v_m > 4.0 d^0.429 (sigma/rho_l)^0.089 nu_l^-0.072 [g (rho_l - rho_g)/rho_l]^0.446
       and alpha_bubbly < 0.52                      -> dispersed_bubbly (bubbly closure)
       (Taitel et al. 1980 dispersed-bubble line; MEMORY; d is the hydraulic diameter)
    4. alpha_bubbly <= 0.25                          -> bubbly
       (owner-specified rule; equivalent to Hasan-Kabir's v_sg = 0.429 v_sl + 0.357 v_d
       at vertical; inclined, the sin theta sits on v_d only, where Hasan-Kabir's
       deviated-well form multiplies the whole right-hand side)
    5. v_sg > CHURN_VSG_OVER_VSL * v_sl              -> churn, else slug
       (Hasan-Kabir 1988 as recalled from Brill and Mukherjee; MEMORY, NEEDS HAND CHECK;
       the constant is exposed so it can be corrected in one place)

The result carries the regime, the C0 and v_d used, and a warning when the surface
tension was defaulted. No input is clamped; out-of-range inputs raise ValueError.

Known properties (M3-1b, tests/test_holdup_crosscheck.py): alpha_g is discontinuous
at every regime switch (piecewise-constant C0 and v_d; air-water 6 in vertical at
v_sl = 1 ft/s: -17% bubbly to slug, +3% slug to churn, +18% churn to annular), and
with v_sl -> 0 only annular flow reaches alpha_g = 1; slug and churn saturate below
1/C0. Beggs-Brill (1973) disagrees by more than 20% on gas fraction at the bubbly and
slug check points. All reported to the owner; nothing smoothed or loosened.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

__all__ = ["Holdup", "holdup", "NAME", "DEFAULT_SIGMA_DYNE_CM", "CHURN_VSG_OVER_VSL"]

NAME = "hasan_kabir_drift_flux"

# --- constants ---------------------------------------------------------------------
G_SI = 9.80665  # m/s2
_M_PER_FT = 0.3048
_KG_M3_PER_LBM_FT3 = 16.018463
_PA_S_PER_CP = 1.0e-3
_N_M_PER_DYNE_CM = 1.0e-3
_M_PER_IN = 0.0254

DEFAULT_SIGMA_DYNE_CM = 30.0  # used when sigma is None; always warned (owner rule, M3-1)

C0_BUBBLY = 1.2  # MEMORY: Hasan-Kabir 1988
C0_SLUG = 1.2  # MEMORY: Hasan-Kabir 1988 (FETCHED via arXiv physics/0504083 eq. 6)
C0_CHURN = 1.15  # MEMORY: Hasan-Kabir 1988
C0_ANNULAR = 1.0  # MEMORY: Hasan-Kabir 1988 (no slip in the core)
HARMATHY_COEF = 1.53  # MEMORY: Harmathy 1960 (FETCHED via arXiv physics/0504083 eq. 4)
TB_PIPE_COEF = 0.35  # MEMORY: Davies-Taylor / Nicklin (FETCHED via arXiv physics/0504083 eq. 6)
TB_ANNULUS_A, TB_ANNULUS_B = 0.30, 0.22  # MEMORY: Hasan-Kabir 1992 annulus (FETCHED via arXiv)
ALPHA_BUBBLY_TO_SLUG = 0.25  # owner rule; Hasan et al. 1988 (FETCHED via arXiv)
ALPHA_DISPERSED_MAX = 0.52  # MEMORY: Taitel et al. 1980
DISPERSED_COEF = 4.0  # MEMORY: Taitel et al. 1980 eq. for the dispersed-bubble line
ANNULAR_COEF = 3.1  # MEMORY: Taitel et al. 1980 (Kutateladze-type criterion)
CHURN_VSG_OVER_VSL = 1.08  # MEMORY, NEEDS HAND CHECK: Hasan-Kabir 1988 slug-churn line

REGIMES = ("liquid", "bubbly", "dispersed_bubbly", "slug", "churn", "annular")


@dataclass(frozen=True)
class Holdup:
    alpha_g: float  # in-situ gas volume fraction
    regime: str  # one of REGIMES
    c0: float  # distribution parameter used
    v_d: float  # drift velocity used, ft/s
    v_m: float  # mixture superficial velocity, ft/s
    v_g: float  # in-situ gas velocity C0 v_m + v_d, ft/s (v_m in the liquid regime)
    sigma: float  # surface tension used, dyne/cm
    warnings: tuple[str, ...] = ()

    @property
    def h_l(self) -> float:
        return 1.0 - self.alpha_g


def harmathy_rise_velocity(rho_g: float, rho_l: float, sigma: float) -> float:
    """Small-bubble terminal rise velocity, ft/s: 1.53 [g sigma (rho_l - rho_g)/rho_l^2]^0.25.
    rho in lbm/ft3, sigma in dyne/cm (MEMORY: Harmathy 1960)."""
    rl, rg = rho_l * _KG_M3_PER_LBM_FT3, rho_g * _KG_M3_PER_LBM_FT3
    s = sigma * _N_M_PER_DYNE_CM
    return HARMATHY_COEF * (G_SI * s * (rl - rg) / rl**2) ** 0.25 / _M_PER_FT


def taylor_bubble_velocity(rho_g: float, rho_l: float, d_o: float, d_i: float = 0.0) -> float:
    """Vertical Taylor-bubble rise velocity, ft/s. Pipe (d_i = 0): 0.35 sqrt(g d_o dr/rho_l);
    annulus: (0.30 + 0.22 d_i/d_o) sqrt(g d_o dr/rho_l), d_o the outer (casing ID) and d_i
    the inner (string OD) diameter in inches (MEMORY: Hasan-Kabir 1988 / 1992)."""
    rl, rg = rho_l * _KG_M3_PER_LBM_FT3, rho_g * _KG_M3_PER_LBM_FT3
    base = math.sqrt(G_SI * d_o * _M_PER_IN * (rl - rg) / rl)
    coef = TB_PIPE_COEF if d_i <= 0.0 else TB_ANNULUS_A + TB_ANNULUS_B * d_i / d_o
    return coef * base / _M_PER_FT


def inclination_factor(theta_deg: float) -> float:
    """Hasan-Kabir slug drift correction sqrt(sin theta) (1 + cos theta)^1.2, theta from
    horizontal in degrees (MEMORY; = 1 at vertical)."""
    t = math.radians(theta_deg)
    return math.sqrt(math.sin(t)) * (1.0 + math.cos(t)) ** 1.2


def dispersed_bubble_velocity(rho_g: float, rho_l: float, mu_l: float, sigma: float, d_hyd: float) -> float:
    """Mixture velocity above which bubbles stay dispersed (Taitel et al. 1980, MEMORY), ft/s:
    4.0 d^0.429 (sigma/rho_l)^0.089 nu_l^-0.072 [g (rho_l - rho_g)/rho_l]^0.446 in SI."""
    rl, rg = rho_l * _KG_M3_PER_LBM_FT3, rho_g * _KG_M3_PER_LBM_FT3
    s = sigma * _N_M_PER_DYNE_CM
    nu = mu_l * _PA_S_PER_CP / rl
    d = d_hyd * _M_PER_IN
    v = DISPERSED_COEF * d**0.429 * (s / rl) ** 0.089 * nu ** (-0.072) * (G_SI * (rl - rg) / rl) ** 0.446
    return v / _M_PER_FT


def annular_transition_velocity(rho_g: float, rho_l: float, sigma: float) -> float:
    """Superficial gas velocity above which the flow is annular (Taitel et al. 1980,
    MEMORY), ft/s: 3.1 [g sigma (rho_l - rho_g)/rho_g^2]^0.25 in SI."""
    rl, rg = rho_l * _KG_M3_PER_LBM_FT3, rho_g * _KG_M3_PER_LBM_FT3
    s = sigma * _N_M_PER_DYNE_CM
    return ANNULAR_COEF * (G_SI * s * (rl - rg) / rg**2) ** 0.25 / _M_PER_FT


def _zuber_findlay(v_sg: float, v_m: float, c0: float, v_d: float) -> tuple[float, float]:
    v_g = c0 * v_m + v_d
    return v_sg / v_g, v_g


def holdup(
    v_sg: float,
    v_sl: float,
    rho_g: float,
    rho_l: float,
    mu_l: float,
    sigma: float | None,
    d_o: float,
    d_i: float = 0.0,
    theta: float = 90.0,
) -> Holdup:
    """Gas fraction and regime from the drift-flux closure.

    v_sg, v_sl  superficial gas and liquid velocities, ft/s (>= 0)
    rho_g, rho_l  phase densities, lbm/ft3 (rho_l > rho_g > 0)
    mu_l  liquid viscosity, cp (> 0; enters only the dispersed-bubble line)
    sigma  gas-liquid surface tension, dyne/cm; None -> 30 with a warning
    d_o, d_i  outer and inner conduit diameters, in (d_i = 0 for a pipe; d_i < d_o)
    theta  inclination from horizontal, degrees, 0 <= theta <= 90
    """
    if v_sg < 0.0 or v_sl < 0.0:
        raise ValueError(f"superficial velocities must be >= 0, got v_sg {v_sg}, v_sl {v_sl}")
    if v_sg == 0.0 and v_sl == 0.0:
        raise ValueError("v_sg and v_sl cannot both be zero")
    if rho_g <= 0.0 or rho_l <= rho_g:
        raise ValueError(f"need rho_l > rho_g > 0, got rho_l {rho_l}, rho_g {rho_g}")
    if mu_l <= 0.0:
        raise ValueError(f"mu_l must be > 0, got {mu_l}")
    if d_o <= 0.0 or d_i < 0.0 or d_i >= d_o:
        raise ValueError(f"need 0 <= d_i < d_o, got d_o {d_o}, d_i {d_i}")
    if not 0.0 <= theta <= 90.0:
        raise ValueError(f"theta must be between 0 and 90 degrees from horizontal, got {theta}")

    warnings: list[str] = []
    if sigma is None:
        sigma = DEFAULT_SIGMA_DYNE_CM
        warnings.append(
            f"gas-liquid surface tension not supplied; defaulted to {DEFAULT_SIGMA_DYNE_CM:g} dyne/cm"
        )
    elif sigma <= 0.0:
        raise ValueError(f"sigma must be > 0, got {sigma}")

    v_m = v_sg + v_sl
    if v_sg == 0.0:
        return Holdup(0.0, "liquid", 1.0, 0.0, v_m, v_m, sigma, tuple(warnings))

    v_d_bubbly = harmathy_rise_velocity(rho_g, rho_l, sigma) * math.sin(math.radians(theta))
    alpha_bubbly, v_g_bubbly = _zuber_findlay(v_sg, v_m, C0_BUBBLY, v_d_bubbly)

    if v_sg > annular_transition_velocity(rho_g, rho_l, sigma):
        alpha, v_g = _zuber_findlay(v_sg, v_m, C0_ANNULAR, 0.0)
        return Holdup(alpha, "annular", C0_ANNULAR, 0.0, v_m, v_g, sigma, tuple(warnings))

    d_hyd = d_o - d_i
    if v_m > dispersed_bubble_velocity(rho_g, rho_l, mu_l, sigma, d_hyd) and alpha_bubbly < ALPHA_DISPERSED_MAX:
        return Holdup(alpha_bubbly, "dispersed_bubbly", C0_BUBBLY, v_d_bubbly, v_m, v_g_bubbly, sigma, tuple(warnings))

    if alpha_bubbly <= ALPHA_BUBBLY_TO_SLUG:
        return Holdup(alpha_bubbly, "bubbly", C0_BUBBLY, v_d_bubbly, v_m, v_g_bubbly, sigma, tuple(warnings))

    v_d_slug = taylor_bubble_velocity(rho_g, rho_l, d_o, d_i) * inclination_factor(theta)
    if v_sg > CHURN_VSG_OVER_VSL * v_sl:
        alpha, v_g = _zuber_findlay(v_sg, v_m, C0_CHURN, v_d_slug)
        return Holdup(alpha, "churn", C0_CHURN, v_d_slug, v_m, v_g, sigma, tuple(warnings))
    alpha, v_g = _zuber_findlay(v_sg, v_m, C0_SLUG, v_d_slug)
    return Holdup(alpha, "slug", C0_SLUG, v_d_slug, v_m, v_g, sigma, tuple(warnings))
