"""Q6 elastic drillstring. Every expected value is COMPUTED: the classical elastic-rod results
(impedance Z = m c, a velocity step doubling at a free end, a free end at rest for the second half
of each 4L/c cycle), mass conservation of the travel-time grid, the soft-string contact force on a
straight slant, and the coupled model's limits (rigid as E grows, steady state at a held speed)."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from wellsim.cases.loader import load_case
from wellsim.cases.schema import Case
from wellsim.core.hydraulics import string_dynamics as SD
from wellsim.core.hydraulics import surge
from wellsim.core.hydraulics import transient as T

EX = Path(__file__).resolve().parents[1] / "cases" / "examples"
DP = {"name": "DP", "od": 5.0, "id": 4.276}


@pytest.fixture(scope="module")
def trip():
    return load_case(EX / "drilling_trip.yaml")


def _slick(trip, **mod):
    d = trip.model_dump()
    d["drilling"]["string"] = [DP]
    for k, v in mod.items():
        d["drilling"][k] = v
    return Case.model_validate(d)


def _grid(case, bit=12000.0, dt=0.01):
    geom = surge.build_geometry(case.well, case.drilling, bit)
    return SD.build(case.well, case.drilling, geom, dt, case.drilling.mud.density * surge.LBM_FT3_PER_PPG)


def _props(case):
    rho_m = case.drilling.mud.density * surge.LBM_FT3_PER_PPG
    a_s = math.pi / 4 * (5.0 ** 2 - 4.276 ** 2) / 144.0
    a_i = math.pi / 4 * 4.276 ** 2 / 144.0
    m = (490.0 * a_s + rho_m * a_i) / 32.174
    c = math.sqrt(30.0e6 * 144.0 * a_s / m)
    return m, c, a_s


def test_grid_conserves_mass_and_travel_time(trip):
    c = _slick(trip)
    g = _grid(c)
    m, cw, _ = _props(c)
    assert float(np.sum(g.Z) * g.dt_s) == pytest.approx(m * 12000.0, rel=1e-12)  # COMPUTED: sum of cell masses
    assert g.travel_time == pytest.approx(12000.0 / cw / (1.0 + g.adjust), rel=1e-12)
    assert abs(g.adjust) <= 1.0 / (2 * SD.N_MIN_CELLS) + 1e-12
    assert g.friction_total == pytest.approx(0.0, abs=1e-6)  # vertical: no contact force


def test_velocity_step_doubles_at_the_free_end(trip):
    # block velocity V from t = 0, no loads: the top tension is Z V at once, the wave reaches the bit after
    # L/c, the free end moves at 2V for (L/c, 3L/c) and stands still for (3L/c, 5L/c) (COMPUTED, classical)
    c = _slick(trip)
    g = _grid(c)
    ps = SD.PipeState(g)
    V = 1.0
    Ttr = g.travel_time
    n = int(round(6.0 * Ttr / g.dt_s))
    hist = []
    for k in range(1, n + 1):
        ps.step(V, np.zeros(len(g.md)))
        hist.append((k * g.dt_s, ps.w[-1], ps.f_dn[0]))
    t, wb, ft = map(np.array, zip(*hist))
    assert ft[0] == pytest.approx(g.Z[0] * V, rel=1e-12)
    assert np.all(wb[t < 0.98 * Ttr] == 0.0)
    mid = (t > 1.05 * Ttr) & (t < 2.95 * Ttr)
    assert np.allclose(wb[mid], 2.0 * V, rtol=1e-9)
    rest = (t > 3.05 * Ttr) & (t < 4.95 * Ttr)
    assert np.allclose(wb[rest], 0.0, atol=1e-9)


def test_straight_slant_contact_force(trip):
    # a straight 30 degree slant from surface: no curvature, so N = w_b sin(30) per foot exactly and the
    # capacity is mu w_b sin(30) L, cased above the shoe and open below (COMPUTED)
    d = trip.model_dump()
    d["drilling"]["string"] = [DP]
    d["well"]["survey"] = [{"md": 0.0, "inc": 30.0, "azi": 0.0}, {"md": 12000.0, "inc": 30.0, "azi": 0.0}]
    d["drilling"]["window"] = [{"tvd": 7794.0, "pore_emw": 11.2, "frac_emw": 15.2}]
    d["reservoir"]["datum_tvd"] = None
    d["reservoir"]["depth_md"] = 11950
    c = Case.model_validate(d)
    g = _grid(c)
    _, _, a_s = _props(c)
    wb = (490.0 - c.drilling.mud.density * surge.LBM_FT3_PER_PPG) * a_s
    # the top half-cell belongs to the node the block drives, which carries no friction
    want = wb * 0.5 * (0.25 * (9000.0 - g.span_hi[0]) + 0.30 * 3000.0)
    assert g.friction_total == pytest.approx(want, rel=1e-4)  # the 10 ft grid straddles the shoe


def test_coulomb_friction_holds_the_bit(trip):
    # a 60 degree slant with mu = 1: the wall holds the string while the block stretches it; the bit only
    # starts once the hook load change has reached (close to) the whole friction capacity, the quasi-static
    # requirement (COMPUTED)
    d = trip.model_dump()
    d["drilling"]["string"] = [DP]
    d["well"]["survey"] = [{"md": 0.0, "inc": 60.0, "azi": 0.0}, {"md": 12000.0, "inc": 60.0, "azi": 0.0}]
    d["drilling"]["window"] = [{"tvd": 4500.0, "pore_emw": 11.2, "frac_emw": 15.2}]
    d["drilling"]["string_dynamics"] = {"friction_cased": 1.0, "friction_open": 1.0}
    d["reservoir"]["datum_tvd"] = None
    d["reservoir"]["depth_md"] = 11950
    c = Case.model_validate(d)
    g = _grid(c)
    ps = SD.PipeState(g)
    V = 0.2
    assert g.Z[0] * V < 0.1 * g.friction_total
    hook_max, moved_at = 0.0, None
    for k in range(int(round(60.0 / g.dt_s))):
        ps.step(V, np.zeros(len(g.md)))
        if ps.w[-1] != 0.0:
            moved_at = k
            break
        hook_max = max(hook_max, ps.f_dn[0])
    assert moved_at is not None and moved_at * g.dt_s > 2.0 * g.travel_time
    assert hook_max >= 0.9 * g.friction_total


def test_long_hold_reaches_the_steady_model(trip):
    # at a held pipe speed the elastic string moves as one and the bottomhole pressure is the steady model's
    # (COMPUTED: the scheme's steady state, as for the rigid string)
    mo = T.MotionProfile(np.array([0.0, 4.0, 150.0]), np.array([0.0, 1.0, 1.0]), np.zeros(3))
    r = T.simulate(trip.well, trip.drilling, 12000.0, mo, record_md=[12000.0], elastic=True)
    hb = surge.mud_model(trip.drilling.mud)
    geom = surge.build_geometry(trip.well, trip.drilling, 12000.0)
    steady = surge.profile(trip.well, trip.drilling, hb, geom, 1.0, points_md=[12000.0]).friction_psi
    t = r["t"]
    late = t > t[-1] - 8.0 * r["string_period_s"]  # whole periods of the residual ringing
    # the string rings for tens of seconds (drag damps it lightly): a late window of whole string periods
    assert r["bit_velocity"][late].mean() == pytest.approx(1.0, rel=2e-6)
    assert r["points"][0]["dp_psi"][late].mean() == pytest.approx(steady, rel=1e-6)


def test_stiff_string_tends_to_the_rigid_model(trip):
    mo = T.trip_stand_motion(1.0, 93.0, 3.0, 3.0, 3.0)
    rigid = T.simulate(trip.well, trip.drilling, 12000.0, mo, record_md=[12000.0], elastic=False)["points"][0]
    d = trip.model_dump()
    d["drilling"]["string_dynamics"] = {"youngs_modulus": 9.0e7}
    stiff = Case.model_validate(d)
    soft = T.simulate(trip.well, trip.drilling, 12000.0, mo, record_md=[12000.0], elastic=True)["points"][0]
    hard = T.simulate(stiff.well, stiff.drilling, 12000.0, mo, record_md=[12000.0], elastic=True)["points"][0]
    gap_soft = abs(soft["min_dp_psi"] - rigid["min_dp_psi"])
    gap_hard = abs(hard["min_dp_psi"] - rigid["min_dp_psi"])
    assert gap_hard < gap_soft  # COMPUTED trend: a stiffer string is closer to rigid


def test_pulling_and_running_mirror_each_other(trip):
    # vertical well (no wall friction): the coupled equations are odd in the motion, so running in is the exact
    # mirror of pulling (COMPUTED identity; it caught a missing interval width in the friction lookup)
    a = T.simulate(trip.well, trip.drilling, 12000.0, T.trip_stand_motion(1.0, 93.0, 3.0, 3.0, 4.0),
                   record_md=[12000.0], elastic=True)
    b = T.simulate(trip.well, trip.drilling, 12000.0, T.trip_stand_motion(-1.0, 93.0, 3.0, 3.0, 4.0),
                   record_md=[12000.0], elastic=True)
    da, db = a["points"][0]["dp_psi"], b["points"][0]["dp_psi"]
    assert np.max(np.abs(da + db)) <= 1e-9 * np.max(np.abs(da))
    assert np.max(np.abs(a["bit_velocity"] + b["bit_velocity"])) <= 1e-12
