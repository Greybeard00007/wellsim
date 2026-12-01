"""Minimum-curvature surveys and caliper (washout) input.

Anchors (COMPUTED): a build-and-hold well has a closed-form TVD (circular arc of radius
R = dL / d(inc) in radians, then a straight hold); minimum curvature must reproduce it exactly
at the stations AND between them, because the interpolation follows the same arc. A survey of
MD/TVD pairs keeps the old linear interpolation bit for bit.
"""

from __future__ import annotations

import math

import pytest

from wellsim.cases.loader import load_case
from wellsim.cases.schema import Case, Well
from wellsim.core.hydraulics import surge

HOLE = [{"top_md": 0, "bottom_md": 10000, "id": 8.5}]
BUILD = [{"md": 0, "inc": 0, "azi": 0}, {"md": 2000, "inc": 0, "azi": 0},
         {"md": 3500, "inc": 45, "azi": 90}, {"md": 10000, "inc": 45, "azi": 90}]


def test_build_and_hold_is_exact():
    w = Well.model_validate({"total_depth_md": 10000, "survey": BUILD, "hole": HOLE})
    r = 1500 / math.radians(45)
    end_build = 2000 + r * math.sin(math.radians(45))
    assert w.survey[2].tvd == pytest.approx(end_build, rel=1e-12)
    assert w.md_to_tvd(10000) == pytest.approx(end_build + 6500 * math.cos(math.radians(45)), rel=1e-12)
    th = math.radians(45) * 750 / 1500
    assert w.md_to_tvd(2750) == pytest.approx(2000 + r * math.sin(th), rel=1e-12)  # between stations, on the arc
    assert w.inclination_at(2750) == pytest.approx(22.5, rel=1e-12)


def test_minimum_curvature_station_step_identity():
    # the arc displacement at s = L equals (L/2) RF (t1 + t2), RF = (2/beta) tan(beta/2): the textbook form
    from wellsim.cases.schema import _arc, _unit

    t1, t2 = _unit(10.0, 30.0), _unit(35.0, 75.0)
    beta = math.acos(float(t1 @ t2))
    rf = 2.0 / beta * math.tan(beta / 2.0)
    got = _arc(t1, t2, 300.0, 300.0)
    want = 150.0 * rf * (t1 + t2)
    assert max(abs(a - b) for a, b in zip(got, want)) < 1e-9


def test_inclination_and_tvd_must_agree():
    sv = [dict(p) for p in BUILD]
    sv[2]["tvd"] = 3000.0  # wrong by about 350 ft
    with pytest.raises(ValueError, match="disagrees"):
        Well.model_validate({"total_depth_md": 10000, "survey": sv, "hole": HOLE})


def test_md_tvd_survey_unchanged():
    w = Well.model_validate({"total_depth_md": 10000, "hole": HOLE,
                             "survey": [{"md": 0, "tvd": 0}, {"md": 5000, "tvd": 4800}, {"md": 10000, "tvd": 9100}]})
    assert w.md_to_tvd(7500) == 4800 + 0.5 * (9100 - 4800)  # linear, exactly as before


def test_round_trip_keeps_the_computed_tvd():
    w = Well.model_validate({"total_depth_md": 10000, "survey": BUILD, "hole": HOLE})
    w2 = Well.model_validate(w.model_dump(mode="json"))
    assert w2.md_to_tvd(6000) == w.md_to_tvd(6000)


def test_washout_lowers_swab(examples_dir):
    c = load_case(examples_dir / "drilling_trip.yaml")
    hb = surge.mud_model(c.drilling.mud)
    d = c.model_dump()
    d["well"]["hole"][1]["caliper"] = 10.0  # 8.5 in bit, washed out to 10 in
    cw = Case.model_validate(d)
    f0 = surge.profile(c.well, c.drilling, hb, surge.build_geometry(c.well, c.drilling, 12000.0), 1.0, 0.0,
                       [12000.0]).friction_psi
    f1 = surge.profile(cw.well, cw.drilling, hb, surge.build_geometry(cw.well, cw.drilling, 12000.0), 1.0, 0.0,
                       [12000.0]).friction_psi
    assert f0 < f1 < 0.0  # COMPUTED: a wider open-hole annulus swabs less


def test_figures_render(examples_dir):
    from wellsim.reports.figures import schematic_png, window_png

    c = load_case(examples_dir / "drilling_trip.yaml")
    assert schematic_png(c)[:8] == b"\x89PNG\r\n\x1a\n"
    assert window_png(c, 450, 45, 90)[:8] == b"\x89PNG\r\n\x1a\n"
