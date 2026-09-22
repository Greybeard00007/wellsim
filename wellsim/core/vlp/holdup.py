"""Drift-flux holdup closure (M3-1): gas fraction from a Zuber-Findlay slip model
with Hasan-Kabir regime coefficients, blended continuously across regime switches
(M3-1c).

Standalone module: nothing in the march calls it yet (M3-2 integrates it into the
multiphase gradient). Inputs and outputs are in the march's oilfield units (ft/s,
lbm/ft3, cp, in); the surface tension is in dyne/cm. The correlations themselves are
evaluated in SI inside this module because every published constant (1.53, 0.35,
3.1, 4.0, ...) is stated in SI.

Zuber-Findlay (1965):

    v_g = C0 v_m + v_d          v_m = v_sg + v_sl
    alpha_g = v_sg / v_g        H_l = 1 - alpha_g

Regime coefficients (Hasan and Kabir 1988, SPEPE May 1988 p. 263, and the 1992
annulus paper; every line MEMORY unless noted, see docs/PROVENANCE.md, M3-1):

    bubbly     C0 = 1.2   v_d = 1.53 [g sigma (rho_l - rho_g) / rho_l^2]^0.25 sin theta
                          (Harmathy 1960; the sin theta is the axial component of the
                          rise velocity, Hasan-Kabir deviated wells 1988, MEMORY, NEEDS
                          HAND CHECK; added in M3-1b so that horizontal flow has v_d = 0
                          in every regime)
    dispersed bubbly      bubbly coefficients
    slug       C0 = 1.2   v_d = v_TB sqrt(sin theta) (1 + cos theta)^1.2
                          pipe:    v_TB = 0.35 sqrt(g d_o (rho_l - rho_g) / rho_l)
                          annulus: v_TB = (0.30 + 0.22 d_i / d_o) sqrt(g d_o (rho_l - rho_g) / rho_l)
    churn      C0 = 1.15  v_d as slug
    annular    C0 = 1.0   v_d = 0

theta is the inclination from horizontal in degrees (90 = vertical), so sin theta is the
march's sin_theta. The bubbly and slug rise velocities, the 0.25 transition and the
annulus v_TB form are FETCHED from a secondary source (arXiv physics/0504083, which
restates Hasan-Kabir for pumping wells); the churn and annular criteria are MEMORY.

Regime rule at a given (v_sg, v_sl), in the order tested:

    0. v_sl = 0 -> "gas" (alpha_g = 1, C0 = 1, v_d = 0); v_sg = 0 -> "liquid" (alpha_g = 0)
    1. v_sg > 3.1 [g sigma (rho_l - rho_g) / rho_g^2]^0.25   -> annular
       (Taitel, Barnea and Dukler 1980, adopted by Hasan-Kabir; MEMORY)
    2. v_m > 4.0 d^0.429 (sigma/rho_l)^0.089 nu_l^-0.072 [g (rho_l - rho_g)/rho_l]^0.446
       and alpha_bubbly < 0.52                      -> dispersed_bubbly
       (Taitel et al. 1980 dispersed-bubble line; MEMORY; d is the hydraulic diameter)
    3. alpha_bubbly <= 0.25                          -> bubbly
       (owner-specified rule; at vertical it is Hasan-Kabir's v_sg = 0.429 v_sl + 0.357 v_d;
       inclined, the sin theta sits on v_d only, where Hasan-Kabir's deviated-well form
       multiplies the whole right-hand side)
    4. v_sg > CHURN_VSG_OVER_VSL * v_sl              -> churn, else slug
       (Hasan-Kabir 1988 as recalled from Brill and Mukherjee; MEMORY, NEEDS HAND CHECK;
       the constant is exposed so it can be corrected in one place)

Continuous transitions (M3-1c, COMPUTED, our choice). At fixed v_sl the rule above is
piecewise constant in v_sg with breakpoints v_tr,k (each solved from the same rule:
alpha_bubbly = 0.25 gives v_tr = (0.3 v_sl + 0.25 v_d,bubbly)/0.7, i.e. 0.429 v_sl +
0.357 v_d,bubbly; alpha_bubbly = 0.52 the dispersed cap; v_m = v_db the dispersed line;
v_sg = 1.08 v_sl the churn line; v_sg = v_annular). Every switch is blended with a
logistic in v_sg,

    w_k = 1 / (1 + exp(-(v_sg - v_tr,k) / (0.05 v_tr,k)))
    C0  = C0_0 + sum_k w_k (C0_k - C0_(k-1)),   v_d likewise,

so a single switch is C0 = (1 - w) C0_lower + w C0_upper. With the breakpoints sorted,
w_1 >= w_2 >= ... and the regime weights s_k = w_k - w_(k+1) (w_0 = 1, w_(K+1) = 0) are
non-negative and sum to 1; the reported regime is the one with the largest weight and
``regime_weight`` is that weight. Far from every switch the coefficients are the pure
regime values to better than 1e-6.

The result carries the regime, the blended C0 and v_d, and a warning when the surface
tension was defaulted. No input is clamped; out-of-range inputs raise ValueError.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

__all__ = ["Holdup", "holdup", "NAME", "DEFAULT_SIGMA_DYNE_CM", "CHURN_VSG_OVER_VSL", "REGIMES"]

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
BLEND_WIDTH = 0.05  # COMPUTED (owner's choice, M3-1c): logistic width as a fraction of v_tr

REGIMES = ("liquid", "gas", "bubbly", "dispersed_bubbly", "slug", "churn", "annular")


@dataclass(frozen=True)
class Holdup:
    alpha_g: float  # in-situ gas volume fraction
    regime: str  # one of REGIMES: the regime with the largest blend weight
    c0: float  # distribution parameter used (blended)
    v_d: float  # drift velocity used (blended), ft/s
    v_m: float  # mixture superficial velocity, ft/s
    v_g: float  # in-situ gas velocity C0 v_m + v_d, ft/s
    sigma: float  # surface tension used, dyne/cm
    regime_weight: float = 1.0  # blend weight of the reported regime (1 = pure)
    warnings: tuple[str, ...] = ()

    @property
    def h_l(self) -> float:
        return 1.0 - self.alpha_g


# --- pieces ------------------------------------------------------------------------

def harmathy_rise_velocity(rho_g: float, rho_l: float, sigma: float) -> float:
    """Small-bubble terminal rise velocity (vertical), ft/s:
    1.53 [g sigma (rho_l - rho_g)/rho_l^2]^0.25. rho in lbm/ft3, sigma in dyne/cm
    (MEMORY: Harmathy 1960)."""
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


def logistic(x: float) -> float:
    if x >= 0.0:
        return 1.0 / (1.0 + math.exp(-min(x, 700.0)))
    e = math.exp(max(x, -700.0))
    return e / (1.0 + e)


@dataclass(frozen=True)
class _Ctx:
    """Everything the rule needs that does not depend on v_sg."""
    v_sl: float
    v_d_bubbly: float  # Harmathy x sin theta
    v_d_slug: float  # Taylor bubble x inclination factor
    v_annular: float
    v_dispersed: float  # mixture velocity on the dispersed-bubble line

    def coefficients(self, regime: str) -> tuple[float, float]:
        if regime in ("bubbly", "dispersed_bubbly"):
            return C0_BUBBLY, self.v_d_bubbly
        if regime == "slug":
            return C0_SLUG, self.v_d_slug
        if regime == "churn":
            return C0_CHURN, self.v_d_slug
        if regime == "annular":
            return C0_ANNULAR, 0.0
        raise ValueError(regime)  # pragma: no cover

    def rule(self, v_sg: float) -> str:
        """The unblended regime at v_sg (v_sg > 0, v_sl > 0)."""
        if v_sg > self.v_annular:
            return "annular"
        v_m = v_sg + self.v_sl
        alpha_b = v_sg / (C0_BUBBLY * v_m + self.v_d_bubbly)
        if v_m > self.v_dispersed and alpha_b < ALPHA_DISPERSED_MAX:
            return "dispersed_bubbly"
        if alpha_b <= ALPHA_BUBBLY_TO_SLUG:
            return "bubbly"
        return "churn" if v_sg > CHURN_VSG_OVER_VSL * self.v_sl else "slug"

    def _v_sg_at_alpha_bubbly(self, alpha: float) -> float:
        # alpha = v_sg / (C0 (v_sg + v_sl) + v_d)  ->  v_sg = alpha (C0 v_sl + v_d) / (1 - alpha C0)
        return alpha * (C0_BUBBLY * self.v_sl + self.v_d_bubbly) / (1.0 - alpha * C0_BUBBLY)

    def breakpoints(self) -> tuple[str, list[tuple[float, str]]]:
        """(regime at v_sg -> 0, sorted [(v_tr, regime above v_tr), ...]) from the rule."""
        cands = [
            self._v_sg_at_alpha_bubbly(ALPHA_BUBBLY_TO_SLUG),
            self._v_sg_at_alpha_bubbly(ALPHA_DISPERSED_MAX),
            self.v_dispersed - self.v_sl,
            CHURN_VSG_OVER_VSL * self.v_sl,
            self.v_annular,
        ]
        cands = sorted({c for c in cands if c > 0.0})
        first = self.rule(0.5 * cands[0]) if cands else self.rule(1.0)
        out: list[tuple[float, str]] = []
        prev = first
        for i, b in enumerate(cands):
            probe = 0.5 * (b + cands[i + 1]) if i + 1 < len(cands) else 2.0 * b
            reg = self.rule(probe)
            if reg != prev:
                out.append((b, reg))
                prev = reg
        return first, out


# --- the closure ---------------------------------------------------------------------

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
    """Gas fraction and regime from the blended drift-flux closure.

    v_sg, v_sl  superficial gas and liquid velocities, ft/s (>= 0, not both 0)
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
        return Holdup(0.0, "liquid", 1.0, 0.0, v_m, v_m, sigma, 1.0, tuple(warnings))
    if v_sl == 0.0:
        # Single-phase gas guard (M3-1c): the march hands off to the gas solver here.
        return Holdup(1.0, "gas", 1.0, 0.0, v_m, v_m, sigma, 1.0, tuple(warnings))

    ctx = _Ctx(
        v_sl=v_sl,
        v_d_bubbly=harmathy_rise_velocity(rho_g, rho_l, sigma) * math.sin(math.radians(theta)),
        v_d_slug=taylor_bubble_velocity(rho_g, rho_l, d_o, d_i) * inclination_factor(theta),
        v_annular=annular_transition_velocity(rho_g, rho_l, sigma),
        v_dispersed=dispersed_bubble_velocity(rho_g, rho_l, mu_l, sigma, d_o - d_i),
    )
    first, switches = ctx.breakpoints()
    regimes = [first] + [r for _, r in switches]
    weights = [logistic((v_sg - v_tr) / (BLEND_WIDTH * v_tr)) for v_tr, _ in switches]

    c0, v_d = ctx.coefficients(first)
    prev_c0, prev_vd = c0, v_d
    for w, reg in zip(weights, regimes[1:]):
        nc0, nvd = ctx.coefficients(reg)
        c0 += w * (nc0 - prev_c0)
        v_d += w * (nvd - prev_vd)
        prev_c0, prev_vd = nc0, nvd

    bounds = [1.0] + weights + [0.0]
    seg_weights = [bounds[k] - bounds[k + 1] for k in range(len(regimes))]
    k_best = max(range(len(regimes)), key=lambda k: seg_weights[k])
    v_g = c0 * v_m + v_d
    return Holdup(v_sg / v_g, regimes[k_best], c0, v_d, v_m, v_g, sigma, seg_weights[k_best], tuple(warnings))
