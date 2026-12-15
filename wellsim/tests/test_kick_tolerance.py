"""Q4 kick tolerance. Every expected value is COMPUTED: a closed form derived in the test (the
single-bubble algebra with the gas taken at its mid-height state), an identity, or a trend."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

from wellsim.cases.loader import load_case
from wellsim.cases.schema import Case
from wellsim.core import kick_tolerance as K
from wellsim.core.pvt.dry_gas import DryGasPVT

EX = Path(__file__).resolve().parents[1] / "cases" / "examples"
KPPG = 0.052  # psi/ft per ppg, core/units.py (audit S1)


@pytest.fixture(scope="module")
def trip():
    return load_case(EX / "drilling_trip.yaml")


def _slick(trip, **kick):
    """drilling_trip with one drillpipe size to the bit (uniform annulus) and a stated temperature."""
    d = trip.model_dump()
    d["drilling"]["string"] = [{"name": "DP", "od": 5.0, "id": 4.276}]
    d["drilling"]["temperature"] = {"surface": 70.0, "bottomhole": 250.0}
    d["drilling"]["kick"] = {"intensity": 0.5, "gas_sg": 0.65, "safety_margin": 0.0, **kick}
    return Case.model_validate(d)


def _closed_form(case):
    """Single bubble in a uniform vertical annulus, constant mud (COMPUTED derivation):
    shut in:     p_shoe = p_bh - g_g H - g_m (D - Ds - H) = p_frac  ->  H = (p_frac - p_bh + g_m (D - Ds)) / (g_m - g_g)
    circulating: the same H with the gas top AT the shoe; its mass m = A H rho_g(mid) is then put back
    at the bit (A H0 rho_g(mid0) = m, mid-height pressure p_bh - g_g H0 / 2) for the shut-in volume.
    The gas is taken at its mid-height pressure and temperature (fixed point), which differs from the
    integral only at second order."""
    dr = case.drilling
    gas = DryGasPVT(dr.kick.gas_sg)
    D, Ds = 12000.0, 9000.0
    T = lambda z: 70.0 + 180.0 * z / D  # noqa: E731
    g_m = dr.mud.density * KPPG
    p_bh = 14.696 + (dr.mud.density + dr.kick.intensity) * KPPG * D
    p_frac = 14.696 + (15.2 - dr.kick.safety_margin) * KPPG * Ds
    A = math.pi / 4.0 * ((8.5 / 12) ** 2 - (5.0 / 12) ** 2)
    # shut in
    H = 1000.0
    rho = 0.0  # not read on the first pass
    for _ in range(60):
        rho = gas.gas_density(p_bh - 0.5 * H * rho / 144.0 if _ else p_bh, T(D - H / 2))
        H = (p_frac - p_bh + g_m * (D - Ds)) / (g_m - rho / 144.0)
    v_si = A * H
    # circulating, gas top at the shoe
    Hs, rho = 1000.0, gas.gas_density(p_frac, T(Ds))
    for _ in range(60):
        rho = gas.gas_density(p_frac + 0.5 * Hs * rho / 144.0, T(Ds + Hs / 2))
        Hs = (p_frac - p_bh + g_m * (D - Ds)) / (g_m - rho / 144.0)
    m = A * Hs * rho
    H0, r0 = Hs, rho
    for _ in range(60):
        r0 = gas.gas_density(p_bh - 0.5 * H0 * r0 / 144.0, T(D - H0 / 2))
        H0 = m / (A * r0)
    v_circ = A * H0
    return v_si / K.FT3_PER_BBL, v_circ / K.FT3_PER_BBL


def test_uniform_annulus_matches_the_single_bubble_closed_form(trip):
    c = _slick(trip)
    v_si, v_circ = _closed_form(c)  # COMPUTED
    r = K.kick_tolerance(c.well, c.drilling)
    assert v_circ < v_si  # in a uniform annulus the expanding gas makes circulation govern
    assert r["circulation_governs"] and r["governing"].startswith("shoe")
    # the search returns the proven-safe end of a REL_TOL mass bracket: at or just below the answer
    for got, want in ((r["volume_bbl"], v_circ), (r["shut_in_volume_bbl"], v_si)):
        rel = (got - want) / want
        assert -(K.REL_TOL + 5e-4) <= rel <= 5e-4, (got, want)


def test_reported_kick_is_a_proven_bracket(trip):
    c = _slick(trip)
    km = K.KickModel(c.well, c.drilling)
    res = km.max_mass()
    assert km.check(res["mass"])["excess"] <= 0.0
    assert km.check(res["mass_fail"])["excess"] > 0.0
    assert res["mass_fail"] - res["mass"] <= K.REL_TOL * res["mass"]


def test_max_intensity_closed_form(trip):
    # a vanishing kick: the shoe sees p_bh less the mud, so KI_max = (LOT - MW) TVD_shoe / TVD_bit (COMPUTED)
    r = K.kick_tolerance(trip.well, trip.drilling)
    assert r["max_intensity_ppg"] == pytest.approx((15.2 - 12.5) * 9000.0 / 12000.0, abs=1e-4)
    big = K.kick_tolerance(trip.well, trip.drilling, intensity=r["max_intensity_ppg"] + 0.01)
    assert big["volume_bbl"] == 0.0 and big["zero_fails"]


def test_sidpp_and_maasp_identities(trip):
    r = K.kick_tolerance(trip.well, trip.drilling)
    assert r["sidpp_psi"] == pytest.approx(0.5 * KPPG * 12000.0, rel=1e-9)  # COMPUTED, constant mud
    assert r["maasp_psi"] == pytest.approx((15.2 - 12.5) * KPPG * 9000.0, rel=1e-9)  # COMPUTED
    # shut-in governs on this BHA (see below), so the casing pressure at the limit is the MAASP
    assert r["sicp_psi"] == pytest.approx(r["maasp_psi"], abs=2.0)


def test_bha_makes_shut_in_govern(trip):
    # the gas is long beside the collars and HWDP and shortens in the wider drillpipe annulus, so on
    # this string the shut-in state is the worst (COMPUTED trend; the slick string above is the opposite)
    r = K.kick_tolerance(trip.well, trip.drilling)
    assert not r["circulation_governs"] and r["phase"] == "shut in"


def test_tolerance_falls_with_intensity_and_margin(trip):
    c = _slick(trip)
    rows = K.tolerance_vs_intensity(c.well, c.drilling, [0.0, 0.5, 1.0, 1.5])
    vols = [r["volume_bbl"] for r in rows]
    assert all(a > b for a, b in zip(vols, vols[1:]))
    m = _slick(trip, safety_margin=0.3)
    assert K.kick_tolerance(m.well, m.drilling, shut_in=False)["volume_bbl"] < vols[1]


def test_bubble_mass_is_conserved(trip):
    c = _slick(trip)
    km = K.KickModel(c.well, c.drilling)
    m = 400.0
    for sb in (12000.0, 11000.0, 10200.0):
        b = km.bubble(sb, m)
        tot = 0.0
        for (s1, p1), (s2, p2) in zip(b.nodes, b.nodes[1:]):
            seg = km._seg_at(s2)
            r1, r2 = km.rho_g(p1, km.tvd(s1)), km.rho_g(p2, km.tvd(s2))
            tot += seg.area * 0.5 * (r1 + r2) * (s2 - s1)
        assert tot == pytest.approx(m, rel=1e-4)  # COMPUTED (trapezoid against the midpoint march)


def test_gas_in_a_horizontal_lateral_costs_no_hydrostatic(trip):
    d = trip.model_dump()
    d["well"]["survey"] = [{"md": 0, "tvd": 0}, {"md": 9000, "tvd": 9000}, {"md": 9600, "tvd": 9400},
                           {"md": 12000, "tvd": 9400}]
    d["reservoir"]["datum_tvd"] = None
    d["drilling"]["string"] = [{"name": "DP", "od": 5.0, "id": 4.276}]
    d["drilling"]["window"] = [{"tvd": 9000, "pore_emw": 11.2, "frac_emw": 15.2},
                               {"tvd": 9400, "pore_emw": 11.4, "frac_emw": 15.4}]
    c = Case.model_validate(d)
    km = K.KickModel(c.well, c.drilling)
    b = km.bubble(12000.0, 300.0)
    assert b.s_t > 9600.0  # the whole bubble is in the lateral
    shoe = [i for i, p in enumerate(km.points) if abs(p.md - 9000.0) < 1e-6][0]
    assert km.pressures(b)[shoe] == pytest.approx(km.pressures(None)[shoe], rel=1e-12)  # COMPUTED identity


def test_tolerance_through_the_section(trip):
    rows = K.tolerance_vs_depth(trip.well, trip.drilling, [10000.0, 11000.0, 12000.0])
    assert all(r["volume_bbl"] > 0 for r in rows)
    ki = [r["max_intensity_ppg"] for r in rows]
    assert all(a > b for a, b in zip(ki, ki[1:]))  # deeper bit, same LOT: less intensity tolerated (COMPUTED)


def test_unlimited_by_the_open_hole_then_surface_governs():
    # deviated example at 0.25 ppg: dense gas (about 0.12 psi/ft at 6,000 psia) over the 2,100 ft TVD from the
    # bit to the shoe keeps the shoe below its LOT even with the annulus full of gas, so the open hole sets no
    # limit (COMPUTED: p_bh - gas column < p_frac); a surface rating then governs, with the gas at surface
    dev = load_case(EX / "drilling_deviated.yaml")
    d = dev.model_dump()
    d["drilling"]["kick"] = {"intensity": 0.25, "gas_sg": 0.65, "safety_margin": 0.0, "surface_rating": None}
    r = K.kick_tolerance(**_wd(Case.model_validate(d)), shut_in=False)
    assert r["unlimited"] and r["governing"].startswith("none")
    d["drilling"]["kick"]["surface_rating"] = 3000.0
    r2 = K.kick_tolerance(**_wd(Case.model_validate(d)), shut_in=False)
    assert not r2["unlimited"] and r2["governing"].startswith("surface") and r2["phase"] == "gas at surface"
    assert r2["volume_bbl"] < r["volume_bbl"]
    d["drilling"]["kick"] = {"intensity": 0.5, "gas_sg": 0.65, "safety_margin": 0.0}
    r3 = K.kick_tolerance(**_wd(Case.model_validate(d)), shut_in=False)
    assert not r3["unlimited"] and r3["governing"].startswith("shoe")  # 0.5 ppg: p_bh - gas column > LOT


def _wd(c):
    return {"well": c.well, "drilling": c.drilling}
