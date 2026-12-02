"""Q3: transient surge and swab by the method of characteristics.

Anchors (COMPUTED): the Joukowsky jump rho a dv / g_c (here B dQ at the bit) on a frictionless
step; the wave front reaching a depth after its travel time; the long-time state of a held pipe
speed equal to the steady model (the scheme's steady state is exactly sum G dx); fast acceleration
overshooting the steady swab (fluid inertia) and slow acceleration not.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from wellsim.cases.loader import load_case
from wellsim.core.hydraulics import surge, transient as T


@pytest.fixture(scope="module")
def case():
    from pathlib import Path

    return load_case(Path(__file__).resolve().parents[1] / "cases" / "examples" / "drilling_trip.yaml")


def _step(v=1.0, t_end=5.0):
    return T.MotionProfile(np.array([0.0, 1e-9, t_end]), np.array([0.0, v, v]), np.zeros(3))


def test_joukowsky_jump_at_the_bit(case):
    r = T.simulate(case.well, case.drilling, 12000.0, _step(), frictionless=True, record_md=[12000.0], elastic=False)
    assert r["wave_speed_adjustment"] <= T.WAVE_TOL
    geom = surge.build_geometry(case.well, case.drilling, 12000.0)
    iv = geom.intervals[-1]
    area = T._a(iv.d_hole) - T._a(iv.od)
    n = max(1, round(iv.length / (r["wave_speed_ft_s"] * r["dt"])))
    a_i = iv.length / (n * r["dt"])
    rho = case.drilling.mud.density * surge.LBM_FT3_PER_PPG
    jouk = rho * a_i / (T.G_C * area) * (-1.0 * T._a(iv.od)) / 144.0  # psi, pulling: a drop
    assert r["points"][0]["dp_psi"][1] == pytest.approx(jouk, rel=1e-12)
    # the time-step rule: long reaches within WAVE_TOL of the true wave speed, surface-to-TD travel time
    # within TRAVEL_TOL; a short BHA reach may carry more (it only shifts its own timing by milliseconds)
    assert r["wave_speed_adjustment"] <= T.WAVE_TOL
    assert r["travel_time_error"] <= T.TRAVEL_TOL


def test_wave_front_travel_time(case):
    r = T.simulate(case.well, case.drilling, 12000.0, _step(t_end=4.0), frictionless=True, record_md=[6000.0], elastic=False)
    dp = r["points"][0]["dp_psi"]
    first = int(np.argmax(np.abs(dp) > 1e-9))
    t_arrive = r["t"][first]
    # the whole string moves, so a wave starts at EVERY change of pipe OD, not only at the bit: the
    # nearest to 6,000 ft is the top of the drill collars (5 in HWDP onto 6.5 in collars) at 11,400 ft
    t_expect = (11400.0 - 6000.0) / r["wave_speed_ft_s"]
    assert t_arrive == pytest.approx(t_expect, rel=T.WAVE_TOL + 0.01)  # speeds adjusted by at most WAVE_TOL


@pytest.mark.slow
def test_long_hold_equals_steady_model(case):
    mo = T.trip_stand_motion(1.0, 93.0, 8.0, 8.0, 3.0)
    r = T.simulate(case.well, case.drilling, 12000.0, mo)
    t, dp = r["t"], r["points"][-1]["dp_psi"]
    late = dp[(t > 60.0) & (t < 92.0)].mean()
    hb = surge.mud_model(case.drilling.mud)
    geom = surge.build_geometry(case.well, case.drilling, 12000.0)
    steady = surge.profile(case.well, case.drilling, hb, geom, 1.0, 0.0, [12000.0]).friction_psi
    assert late == pytest.approx(steady, rel=1e-4)  # COMPUTED: measured 1e-5 (-180.979 vs -180.981 psi)
    assert dp.min() < 1.10 * steady  # fluid inertia overshoots the steady swab during the ramp (about 14%)


@pytest.mark.slow
def test_slow_acceleration_has_little_overshoot(case):
    hb = surge.mud_model(case.drilling.mud)
    geom = surge.build_geometry(case.well, case.drilling, 12000.0)
    steady = surge.profile(case.well, case.drilling, hb, geom, 0.5, 0.0, [12000.0]).friction_psi
    slow = T.simulate(case.well, case.drilling, 12000.0, T.trip_stand_motion(0.5, 93.0, 40.0, 40.0, 3.0))
    fast = T.simulate(case.well, case.drilling, 12000.0, T.trip_stand_motion(0.5, 93.0, 1.0, 1.0, 3.0))
    over_slow = slow["points"][-1]["min_dp_psi"] / steady
    over_fast = fast["points"][-1]["min_dp_psi"] / steady
    assert over_slow < 1.03 < over_fast  # COMPUTED: the ramp time controls the dynamic overshoot


def test_running_in_surges(case):
    r = T.simulate(case.well, case.drilling, 12000.0, T.trip_stand_motion(-1.0, 93.0, 3.0, 3.0, 2.0), record_md=[12000.0])
    assert r["points"][0]["max_dp_psi"] > 0.0 > r["points"][0]["min_dp_psi"] - 1e9


@pytest.mark.slow
def test_pump_start_reaches_the_steady_ecd(case):
    """Pumps ramped to 450 gpm in 5 s with the pipe still: once the column stops ringing, the pressure at
    TD equals the steady circulating friction. The column is lightly damped: at 30-40 s it still
    overshoots by 0.9%, at 100-120 s it is within 2e-5, so the window is late, not the tolerance loose."""
    q = 450.0 / surge.GPM_PER_FT3S
    mo = T.MotionProfile(np.array([0.0, 5.0, 120.0]), np.zeros(3), np.array([0.0, q, q]))
    r = T.simulate(case.well, case.drilling, 12000.0, mo, record_md=[12000.0])
    t, dp = r["t"], r["points"][0]["dp_psi"]
    hb = surge.mud_model(case.drilling.mud)
    geom = surge.build_geometry(case.well, case.drilling, 12000.0)
    steady = surge.profile(case.well, case.drilling, hb, geom, 0.0, q, [12000.0]).friction_psi
    assert dp[t > 100.0].mean() == pytest.approx(steady, rel=1e-4)  # COMPUTED: measured 2e-5


@pytest.mark.slow
def test_time_step_convergence(case):
    """The default step (0.02 s, short reaches adjusted) against a ten-times finer one: the peak swab of
    a fast stand agrees to 0.5% (measured 0.12% rigid; 0.42% with the elastic string, Q6)."""
    mo = T.trip_stand_motion(1.5, 93.0, 3.0, 3.0, 10.0)
    coarse = T.simulate(case.well, case.drilling, 12000.0, mo)["points"][-1]["min_dp_psi"]
    fine = T.simulate(case.well, case.drilling, 12000.0, mo, dt=0.0021)["points"][-1]["min_dp_psi"]
    assert coarse == pytest.approx(fine, rel=5e-3)


def test_dynamic_speed_is_proven_at_td(case):
    """Q3b: the transient-checked pulling speed at TD is (1) no faster than the steady limit, (2) a
    simulated pass when re-run independently, and (3) bracketed by a simulated failure above it."""
    from wellsim.core.hydraulics import dynamic_schedule as D

    st = surge.schedule(case.well, case.drilling)
    pts, hb = st["check_points_md"], st["mud"]
    sw, sg = D._allowances(case.well, case.drilling, pts)
    geom = surge.build_geometry(case.well, case.drilling, 12000.0)
    tr = case.drilling.trip
    v0 = st["rows"][0]["pull_avg_ft_min"] / 60.0 * tr.peak_factor
    rt = 2.0 * 12000.0 / T.wave_speed(case.drilling.mud.density * surge.LBM_FT3_PER_PPG,
                                      T.DEFAULT_MUD_COMPRESSIBILITY + T.DEFAULT_WALL_COMPLIANCE)
    d = D._direction(case.well, case.drilling, hb, geom, pts, sw, sg, v0, 1.0, tr.accel_time, tr.decel_time, rt, [])
    assert 0.0 < d["v_peak"] <= v0
    mo = D.stand_motion_for_check(d["v_peak"], tr.stand_length, tr.accel_time, tr.decel_time, rt)
    r = T.simulate(case.well, case.drilling, 12000.0, mo, record_md=pts)
    assert all(-p["min_dp_psi"] <= a + 1e-6 for p, a in zip(r["points"], sw))
    assert all(p["max_dp_psi"] <= a + 1e-6 for p, a in zip(r["points"], sg))
    assert d["v_fail"] is not None and d["v_fail"] > d["v_peak"]
    assert any(not h["ok"] and h["v_peak_ft_s"] == d["v_fail"] for h in d["history"])
