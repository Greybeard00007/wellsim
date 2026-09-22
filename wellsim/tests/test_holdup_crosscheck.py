"""M3-1b: Beggs-Brill cross-check (tests only, never in the model path) and the limit,
continuity and hand-check tests for the drift-flux closure.

Beggs and Brill (1973) is coded here from MEMORY: regime map (L1..L4), the horizontal
holdup constants (a, b, c), the uphill inclination constants (d, e, f, g) and
psi = 1 + C [sin(1.8 theta) - sin^3(1.8 theta)/3]. It is a cross-check with a 20% band,
not a gate. Where the band is exceeded the deviation is pinned as an outlier (the D40
pattern in test_vlp_gas.py) and reported; the band is not loosened.

Measured 21 Sep 2026, air-water, 6 in, vertical (COMPUTED from the two forms):

    point    v_sg  v_sl  DF regime  alpha_DF  BB regime     alpha_BB  d_alpha  H_DF   H_BB   d_H
    bubbly   0.2   2.0   bubbly     0.0578    intermittent  0.0823    +42%     0.942  0.918  -3%
    slug     1.0   1.0   slug       0.2630    transition    0.3282    +25%     0.737  0.672  -9%
    annular  100   1.0   annular    0.9901    distributed   0.9511    -4%      0.010  0.049  +394%

On gas fraction the bubbly and slug points exceed 20%; on liquid holdup the annular
point exceeds it by far (Beggs-Brill carries no film model and its distributed-flow
holdup stays near 5% where the drift-flux annular closure gives 1%).
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from wellsim.core.vlp.holdup import (
    C0_ANNULAR,
    C0_BUBBLY,
    C0_CHURN,
    C0_SLUG,
    REGIMES,
    harmathy_rise_velocity,
    holdup,
    taylor_bubble_velocity,
)

G_FT = 32.174  # ft/s2
RHO_L = 998.0 / 16.018463  # lbm/ft3
RHO_G = 1.2 / 16.018463  # lbm/ft3
MU_L, SIGMA, D_O = 1.0, 72.0, 6.0
BAND = 0.20


def _df(v_sg, v_sl, **kw):
    return holdup(v_sg, v_sl, RHO_G, RHO_L, MU_L, SIGMA, D_O, **kw)


# --- Beggs-Brill 1973, MEMORY, cross-check only ------------------------------------------

_BB_HORIZONTAL = {  # a, b, c in H_L(0) = a lambda^b / N_FR^c            MEMORY
    "segregated": (0.98, 0.4846, 0.0868),
    "intermittent": (0.845, 0.5351, 0.0173),
    "distributed": (1.065, 0.5824, 0.0609),
}
_BB_UPHILL = {  # d, e, f, g in C = (1 - lambda) ln(d lambda^e N_LV^f N_FR^g)   MEMORY
    "segregated": (0.011, -3.768, 3.539, -1.614),
    "intermittent": (2.96, 0.305, -0.4473, 0.0978),
    "distributed": None,  # C = 0, no inclination correction uphill
}


def beggs_brill_holdup(v_sg, v_sl, rho_l, sigma, d_in, theta_deg=90.0):
    """Liquid holdup H_L and Beggs-Brill regime, uphill flow. Field units as holdup().
    MEMORY throughout (Beggs and Brill, JPT May 1973)."""
    v_m = v_sg + v_sl
    lam = v_sl / v_m
    nfr = v_m**2 / (G_FT * d_in / 12.0)
    nlv = 1.938 * v_sl * (rho_l / sigma) ** 0.25  # MEMORY: Duns-Ros liquid velocity number
    l1 = 316.0 * lam**0.302
    l2 = 0.0009252 * lam**-2.4684
    l3 = 0.10 * lam**-1.4516
    l4 = 0.5 * lam**-6.738
    if (lam < 0.01 and nfr < l1) or (lam >= 0.01 and nfr < l2):
        regime = "segregated"
    elif lam >= 0.01 and l2 <= nfr <= l3:
        regime = "transition"
    elif (0.01 <= lam < 0.4 and l3 < nfr <= l1) or (lam >= 0.4 and l3 < nfr <= l4):
        regime = "intermittent"
    elif (lam < 0.4 and nfr >= l1) or (lam >= 0.4 and nfr > l4):
        regime = "distributed"
    else:  # pragma: no cover - the map is a partition
        raise ValueError("Beggs-Brill regime map gap")
    s = math.sin(math.radians(1.8 * theta_deg))

    def h_l(reg):
        a, b, c = _BB_HORIZONTAL[reg]
        h0 = max(a * lam**b / nfr**c, lam)  # H_L(0) >= no-slip holdup
        if _BB_UPHILL[reg] is None:
            corr = 0.0
        else:
            dd, e, f, g = _BB_UPHILL[reg]
            corr = max(0.0, (1.0 - lam) * math.log(dd * lam**e * nlv**f * nfr**g))
        return min(1.0, h0 * (1.0 + corr * (s - s**3 / 3.0)))

    if regime == "transition":
        a_w = (l3 - nfr) / (l3 - l2)
        return a_w * h_l("segregated") + (1.0 - a_w) * h_l("intermittent"), regime
    return h_l(regime), regime


BB_POINTS = [
    # name, v_sg, v_sl, DF regime, BB regime, alpha inside band?, H_L inside band?
    ("bubbly", 0.2, 2.0, "bubbly", "intermittent", False, True),
    ("slug", 1.0, 1.0, "slug", "transition", False, True),
    ("annular", 100.0, 1.0, "annular", "distributed", True, False),
]


@pytest.mark.parametrize("pt", BB_POINTS, ids=[p[0] for p in BB_POINTS])
def test_beggs_brill_cross_check_band(pt):
    # The 20% band on the metric(s) that meet it; nothing is loosened.
    name, v_sg, v_sl, df_reg, bb_reg, alpha_ok, h_ok = pt
    r = _df(v_sg, v_sl)
    h_bb, reg = beggs_brill_holdup(v_sg, v_sl, RHO_L, SIGMA, D_O)
    assert r.regime == df_reg and reg == bb_reg
    d_alpha = abs((1.0 - h_bb) / r.alpha_g - 1.0)
    d_h = abs(h_bb / r.h_l - 1.0)
    if alpha_ok:
        assert d_alpha < BAND, f"{name}: alpha_g delta {d_alpha:.1%}"
    if h_ok:
        assert d_h < BAND, f"{name}: H_L delta {d_h:.1%}"


def test_beggs_brill_cross_check_outliers_are_pinned():
    # Reported to the owner 21 Sep 2026: two of three points exceed the 20% band on gas
    # fraction, the third on liquid holdup. Pinned so a silent change in either form shows.
    r_b = _df(0.2, 2.0)
    h_b, _ = beggs_brill_holdup(0.2, 2.0, RHO_L, SIGMA, D_O)
    d_b = (1.0 - h_b) / r_b.alpha_g - 1.0
    assert 0.35 < d_b < 0.50, d_b  # measured +42.3%
    r_s = _df(1.0, 1.0)
    h_s, _ = beggs_brill_holdup(1.0, 1.0, RHO_L, SIGMA, D_O)
    d_s = (1.0 - h_s) / r_s.alpha_g - 1.0
    assert 0.20 < d_s < 0.30, d_s  # measured +24.8%
    r_a = _df(100.0, 1.0)
    h_a, _ = beggs_brill_holdup(100.0, 1.0, RHO_L, SIGMA, D_O)
    assert 3.0 < h_a / r_a.h_l < 6.0, h_a / r_a.h_l  # measured x4.9 on H_L (+394%)


def test_beggs_brill_internal_consistency():
    # COMPUTED sanity on the MEMORY implementation: H_L >= no-slip, H_L <= 1, no
    # inclination correction at horizontal, distributed flow has psi = 1 uphill.
    for v_sg, v_sl in [(0.2, 2.0), (1.0, 1.0), (5.0, 1.0), (100.0, 1.0), (5.0, 30.0)]:
        lam = v_sl / (v_sg + v_sl)
        h, reg = beggs_brill_holdup(v_sg, v_sl, RHO_L, SIGMA, D_O)
        h0, _ = beggs_brill_holdup(v_sg, v_sl, RHO_L, SIGMA, D_O, theta_deg=0.0)
        assert lam - 1e-12 <= h0 <= h <= 1.0, (v_sg, v_sl, reg, h0, h)
        if reg == "distributed":
            assert h == pytest.approx(h0)


# --- step 5: limits ----------------------------------------------------------------------

def test_alpha_goes_to_zero_as_v_sg_goes_to_zero():
    # COMPUTED: in bubbly flow alpha_g / v_sg -> 1 / (C0 v_sl + v_d) as v_sg -> 0.
    v_sl = 2.0
    slope = 1.0 / (C0_BUBBLY * v_sl + harmathy_rise_velocity(RHO_G, RHO_L, SIGMA))
    prev = None
    for v_sg in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
        r = _df(v_sg, v_sl)
        assert r.regime == "bubbly"
        if prev is not None:
            assert r.alpha_g < prev
        prev = r.alpha_g
        assert r.alpha_g / v_sg == pytest.approx(slope, rel=0.1 * v_sg / 1e-1 + 1e-9)
    assert prev < 1e-6
    assert _df(0.0, v_sl).alpha_g == 0.0


def test_alpha_goes_to_one_as_v_sl_goes_to_zero_only_in_annular_flow():
    # Annular (C0 = 1, v_d = 0): alpha_g -> 1 exactly. Churn and slug (C0 > 1) saturate at
    # v_sg / (C0 v_sg + v_d) < 1/C0: a property of Zuber-Findlay with C0 > 1, reported to
    # the owner 21 Sep 2026 and pinned here as a documented limitation.
    v_sg = 100.0
    prev = None
    for v_sl in (1.0, 1e-1, 1e-2, 1e-3, 1e-4, 0.0):
        r = _df(v_sg, v_sl)
        assert r.regime == "annular" and r.c0 == C0_ANNULAR and r.v_d == 0.0
        assert r.alpha_g == pytest.approx(v_sg / (v_sg + v_sl))
        if prev is not None:
            assert r.alpha_g > prev
        prev = r.alpha_g
    assert prev == 1.0
    r = _df(2.0, 0.0)
    assert r.regime == "churn"
    assert r.alpha_g == pytest.approx(2.0 / (C0_CHURN * 2.0 + r.v_d)) and r.alpha_g < 1.0 / C0_CHURN


def test_horizontal_gives_zero_drift_in_every_regime():
    # theta = 0: sqrt(sin 0) = 0 on the slug/churn drift, sin 0 = 0 on the bubbly drift
    # (bubbly v_d carries sin theta, M3-1b), annular has none.
    seen = set()
    for v_sg, v_sl in [(0.2, 2.0), (1.0, 1.0), (5.0, 1.0), (100.0, 1.0), (5.0, 30.0), (0.0, 1.0)]:
        r = _df(v_sg, v_sl, theta=0.0)
        assert r.v_d == 0.0, (r.regime, r.v_d)
        seen.add(r.regime)
        if v_sg > 0:
            assert r.alpha_g == pytest.approx(v_sg / (r.c0 * r.v_m))
    assert seen == set(REGIMES)


def test_d_i_zero_reproduces_pipe_form_exactly():
    # Also covered in test_holdup.py; kept here as the step-5 checklist item.
    for d_o in (2.992, 6.0, 8.681, 12.0):
        pipe = taylor_bubble_velocity(RHO_G, RHO_L, d_o)
        assert taylor_bubble_velocity(RHO_G, RHO_L, d_o, d_i=0.0) == pipe
        assert _df(1.0, 1.0, d_i=0.0).v_d == _df(1.0, 1.0).v_d
        hand = 0.35 * math.sqrt(G_FT * d_o / 12.0 * (RHO_L - RHO_G) / RHO_L)
        assert pipe == pytest.approx(hand, rel=1e-6)  # g in ft/s2 to 1e-6 of 9.80665


# --- step 5: monotonicity and continuity --------------------------------------------------

def _scan(v_sl, n=4000):
    vs = np.geomspace(1e-3, 200.0, n)
    rs = [_df(float(v), v_sl) for v in vs]
    return vs, rs


@pytest.mark.parametrize("v_sl", [1.0, 30.0])
def test_alpha_monotone_and_derivative_bounded_within_each_regime(v_sl):
    # COMPUTED: alpha_g rises with v_sg inside every regime, and d alpha / d ln v_sg stays
    # below 1 (alpha (1 - C0 alpha v_m / v_g) < 1 analytically).
    vs, rs = _scan(v_sl)
    for (v0, r0), (v1, r1) in zip(zip(vs, rs), zip(vs[1:], rs[1:])):
        if r0.regime != r1.regime:
            continue
        assert r1.alpha_g > r0.alpha_g, (v0, r0.regime)
        d = (r1.alpha_g - r0.alpha_g) / math.log(v1 / v0)
        assert 0.0 < d < 1.0, (v0, r0.regime, d)


def test_alpha_jumps_at_regime_transitions_are_pinned():
    # The closure is discontinuous at every regime switch (piecewise-constant C0 and v_d):
    # the spec asks for no discontinuity. Reported to the owner 21 Sep 2026; the jumps are
    # pinned here (air-water, 6 in, vertical; COMPUTED) so a change in them is visible.
    # v_sl = 1: bubbly -> slug -16.7% (alpha falls: v_TB > v_Harmathy), slug -> churn +3.0%,
    # churn -> annular +17.9%. v_sl = 30: dispersed bubbly -> annular +21.2%.
    expected = {
        (1.0, "bubbly", "slug"): (-0.20, -0.13),
        (1.0, "slug", "churn"): (0.01, 0.05),
        (1.0, "churn", "annular"): (0.14, 0.22),
        (30.0, "dispersed_bubbly", "annular"): (0.17, 0.25),
    }
    found = {}
    for v_sl in (1.0, 30.0):
        vs, rs = _scan(v_sl)
        for r0, r1 in zip(rs, rs[1:]):
            if r0.regime != r1.regime:
                found[(v_sl, r0.regime, r1.regime)] = r1.alpha_g / r0.alpha_g - 1.0
    assert set(found) == set(expected), found
    for key, (lo, hi) in expected.items():
        assert lo < found[key] < hi, (key, found[key])


# --- step 5: hand-check points -------------------------------------------------------------

HAND_POINTS = [
    # name, v_sg, v_sl, regime, v_d ft/s, alpha_g   (COMPUTED by hand, 21 Sep 2026)
    # bubbly: v_d = 1.53 (9.80665 * 0.072 * 996.8 / 998^2)^0.25 = 0.24945 m/s = 0.81842 ft/s
    #         alpha = 0.2 / (1.2 * 2.2 + 0.81842) = 0.057830
    ("bubbly", 0.2, 2.0, "bubbly", 0.81842, 0.057830),
    # slug:   v_TB = 0.35 sqrt(9.80665 * 0.1524 * 996.8 / 998) = 0.42762 m/s = 1.40296 ft/s
    #         alpha = 1.0 / (1.2 * 2.0 + 1.40296) = 0.262953
    ("slug", 1.0, 1.0, "slug", 1.40296, 0.262953),
]


@pytest.mark.parametrize("pt", HAND_POINTS, ids=[p[0] for p in HAND_POINTS])
def test_hand_check_points(pt):
    name, v_sg, v_sl, regime, v_d, alpha = pt
    r = _df(v_sg, v_sl)
    print(
        f"\n{name}: v_sg {v_sg} ft/s, v_sl {v_sl} ft/s, rho_g {RHO_G:.5f} lbm/ft3, rho_l {RHO_L:.4f} lbm/ft3, "
        f"mu_l {MU_L} cp, sigma {SIGMA} dyne/cm, d_o {D_O} in, d_i 0, theta 90 -> "
        f"regime {r.regime}, C0 {r.c0}, v_d {r.v_d:.5f} ft/s, alpha_g {r.alpha_g:.6f} "
        f"(expected {alpha:.6f}, v_d {v_d:.5f})"
    )
    assert r.regime == regime
    assert r.c0 == {"bubbly": C0_BUBBLY, "slug": C0_SLUG}[regime]
    assert r.v_d == pytest.approx(v_d, abs=5e-6)
    assert r.alpha_g == pytest.approx(alpha, abs=5e-7)
