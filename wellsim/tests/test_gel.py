"""Q5 gel breaking. Every expected value is COMPUTED: the force balance dp = tau L / (300 (D_h - D_p))
evaluated by hand in the test from the example's string and hole, an identity, or a trend."""

from __future__ import annotations

import math
from pathlib import Path

import pytest
from pydantic import ValidationError

from wellsim.cases.loader import load_case
from wellsim.cases.schema import Case
from wellsim.core.hydraulics import gel as G
from wellsim.core.hydraulics import surge

EX = Path(__file__).resolve().parents[1] / "cases" / "examples"


@pytest.fixture(scope="module")
def trip():
    return load_case(EX / "drilling_trip.yaml")


def _with(trip, **drilling):
    d = trip.model_dump()
    for k, v in drilling.items():
        if isinstance(v, dict) and isinstance(d["drilling"].get(k), dict):
            d["drilling"][k].update(v)
        else:
            d["drilling"][k] = v
    return Case.model_validate(d)


def test_gel_curve_is_log_linear_and_inverts(trip):
    c = G.gel_curve(trip.drilling.mud)  # 8 / 14 / 19 at 10 s, 10 min, 30 min
    assert c.at(G.T_10S) == 8.0 and c.at(10.0) == 14.0 and c.at(30.0) == 19.0
    assert c.at(1.0 / 60.0) == 8.0  # held below 10 s
    # linear in ln t: the geometric mean of two reading times gives the arithmetic mean (COMPUTED)
    assert c.at(math.sqrt(G.T_10S * 10.0)) == pytest.approx(11.0, rel=1e-12)
    # beyond 30 min the last log-slope continues: at 90 min, 19 + 5 ln 3 / ln 3 = 24 (COMPUTED)
    assert c.at(90.0) == pytest.approx(24.0, rel=1e-12) and c.extrapolated(90.0) and not c.extrapolated(30.0)
    for t in (0.5, 2.0, 10.0, 17.0, 45.0, 600.0):
        assert c.time_for(c.at(t)) == pytest.approx(t, rel=1e-9)  # COMPUTED round trip
    assert c.time_for(7.0) == 0.0
    flat = G.GelCurve((G.T_10S, 10.0), (8.0, 8.0))
    assert flat.time_for(9.0) == math.inf


def test_annulus_and_bore_coefficients_by_hand(trip):
    # bit on bottom at 12,000 ft: bit+motor 60 ft (6.75 in), DC 540 ft (6.5), HWDP 450 ft (5.0 body, 6.5 TJ over
    # 4 of 30 ft), DP to surface (5.0 body, 6.625 TJ over 1.5 of 31 ft); 8.5 in open hole below 9,000 ft, 8.681 in
    # casing above. dp per unit gel = L / (300 gap), tool joints in proportion (COMPUTED by hand here)
    dp_frac = 1.5 / 31.0
    ann = (60 / 1.75 + 540 / 2.0 + 450 * ((26 / 30) / 3.5 + (4 / 30) / 2.0)
           + 1950 * ((1 - dp_frac) / 3.5 + dp_frac / 1.875)
           + 9000 * ((1 - dp_frac) / 3.681 + dp_frac / (8.681 - 6.625))) / 300.0
    bore = (60 / 2.5 + 540 / 2.8125 + 450 / 3.0 + 10950 / 4.276) / 300.0
    co = G.coefficients(trip.well, trip.drilling, 12000.0)
    assert co.annulus == pytest.approx(ann, rel=1e-12)
    assert co.bore == pytest.approx(bore, rel=1e-12)
    assert co.annulus_above(9000.0) == pytest.approx(9000 * ((1 - dp_frac) / 3.681 + dp_frac / 2.056) / 300.0,
                                                     rel=1e-12)
    r = G.start_check(trip.well, trip.drilling, 12000.0, "pump", 30.0)
    assert r["spp_psi"] == pytest.approx(19.0 * (ann + bore), rel=1e-12)  # COMPUTED
    assert r["bit_gel_psi"] == pytest.approx(19.0 * ann, rel=1e-12)


def test_static_margins_match_the_trip_schedule(trip):
    # the gel check starts from the same static column and window as the steady schedule (COMPUTED identity)
    hb = surge.mud_model(trip.drilling.mud)
    geom = surge.build_geometry(trip.well, trip.drilling, 12000.0)
    prof = surge.profile(trip.well, trip.drilling, hb, geom, 0.0)
    for kind, key in (("pull", "swab_margin_psi"), ("run", "surge_margin_psi")):
        r = G.start_check(trip.well, trip.drilling, 12000.0, kind)
        for a, b in zip(r["points"], prof.points):
            assert a["md"] == b["md"]
            assert a["static_margin_psi"] == pytest.approx(b[key], rel=1e-9, abs=1e-9)


def test_longest_pause_puts_the_governing_point_on_its_limit(trip):
    for kind in ("pull", "run", "pump"):
        r = G.start_check(trip.well, trip.drilling, 12000.0, kind, 2.0)
        if math.isfinite(r["t_max_min"]) and r["t_max_min"] > 0.0:
            at = G.start_check(trip.well, trip.drilling, 12000.0, kind, r["t_max_min"])
            assert at["min_margin_psi"] == pytest.approx(0.0, abs=1e-6 * at["bit_gel_psi"])  # COMPUTED
    pull = G.start_check(trip.well, trip.drilling, 12000.0, "pull", 2.0)
    assert pull["ok"] and 10.0 < pull["t_max_min"] < 30.0  # drilling_trip: 14.7 min at TD (COMPUTED)
    # pull: every point loses tau * coef from its static margin, sign opposite to the pump start
    for p in pull["points"]:
        assert p["margin_psi"] == pytest.approx(p["static_margin_psi"] - pull["tau"] * p["coef"], rel=1e-12)
        assert p["p_psia"] == pytest.approx(p["p_static_psia"] - pull["tau"] * p["coef"], rel=1e-12)


def test_eccentricity_divides_by_one_plus_e(trip):
    # the widest strip of the D4b narrow-gap annulus has gap (1 + e) h, so it yields at 1/(1 + e) of the
    # concentric gradient (COMPUTED)
    ecc = _with(trip, eccentricity=0.5)
    a0 = G.coefficients(trip.well, trip.drilling, 12000.0).annulus
    a1 = G.coefficients(ecc.well, ecc.drilling, 12000.0).annulus
    assert a1 == pytest.approx(a0 / 1.5, rel=1e-12)


def test_open_end_is_bounded_by_the_bore(trip):
    oe = _with(trip, bit={"float_valve": False})
    co = G.coefficients(oe.well, oe.drilling, 12000.0)
    assert co.bore < co.annulus  # this string: the bore is the easier path
    r = G.start_check(oe.well, oe.drilling, 12000.0, "pull", 2.0)
    assert r["open_end"] and r["bit_gel_psi"] == pytest.approx(r["tau"] * co.bore, rel=1e-12)
    for p in r["points"]:
        assert p["coef"] == pytest.approx(min(co.annulus_above(min(p["md"], 12000.0)), co.bore), rel=1e-12)
    # the pump start always goes down the bore and up the annulus, float or not
    assert not G.start_check(oe.well, oe.drilling, 12000.0, "pump", 2.0)["open_end"]


def test_points_below_the_bit_feel_the_whole_annulus(trip):
    r = G.start_check(trip.well, trip.drilling, 10000.0, "pull", 2.0)
    for p in r["points"]:
        if p["md"] >= 10000.0:
            assert p["coef"] == pytest.approx(r["coef_annulus"], rel=1e-12)


def test_trip_analysis_trends(trip):
    a = G.analysis(trip.well, trip.drilling)
    rows = a["rows"]
    assert [r["bit_md"] for r in rows] == sorted((r["bit_md"] for r in rows), reverse=True)
    # shallower bit: less gelled annulus and a bigger static swab margin, so a longer safe pause (COMPUTED trend)
    pauses = [r["pull_t_max_min"] for r in rows]
    assert all(x <= y for x, y in zip(pauses, pauses[1:]))
    assert any("slips_time defaulted" in w for w in a["warnings"])
    assert any("static_time not given" in w for w in a["warnings"])
    assert a["static_time"] == 30.0


def test_compressible_mud_example_fails_the_first_pull_on_bottom():
    # drilling_hpht: 18,000 ft of OBM gel (11 / 18 / 24) against a thin static swab margin; the first pull after
    # 2 min in the slips swabs below pore + trip margin (COMPUTED finding, reported on the page and the sheet)
    c = load_case(EX / "drilling_hpht.yaml")
    r = G.start_check(c.well, c.drilling, 18000.0, "pull", 2.0)
    assert not r["ok"] and r["t_max_min"] < 2.0


def test_gel_schema_rules(trip):
    d = trip.model_dump()
    d["drilling"]["mud"].update({"gel_10s": 10.0, "gel_10min": 8.0, "gel_30min": None})
    with pytest.raises(ValidationError):
        Case.model_validate(d)
    d["drilling"]["mud"].update({"gel_10s": 10.0, "gel_10min": None})
    with pytest.raises(ValidationError):
        Case.model_validate(d)
    d["drilling"]["mud"].update({"gel_10s": None, "gel_10min": None, "gel_30min": None})
    c = Case.model_validate(d)
    with pytest.raises(ValueError):
        G.analysis(c.well, c.drilling)
