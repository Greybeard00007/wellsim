"""The trip schedule checked against the transient model (Q3b).

The steady schedule (surge.schedule) gives the largest peak speed at which the STEADY swab or surge
keeps every open-hole point inside its limit. During a real stand the mud also has to be
accelerated and decelerated, and the pressure overshoots (Q3: about 20% for a 3 s ramp on the
example). Here each station's speed is reduced until the TRANSIENT peaks stay inside the limits.

Per station and direction:

1. simulate one stand at the current speed (accelerate over t_acc, hold for two wave round trips or
   the rest of the stand, decelerate over t_dec, settle for two round trips), recording every
   open-hole check point;
2. at each point form the dynamic factor f(z) = transient peak / steady value at that speed;
3. with f held, find the largest speed whose steady value times f stays inside every point's
   allowance (bisection on the cheap steady model);
4. repeat, keeping a bracket between a simulated pass and a simulated failure, until it is within 3%
   of the pass (at most MAX_RUNS runs; after a failure the next trial is never above the bracket midpoint).

Both sides are checked in both directions: pulling swabs during the acceleration and surges back on
the stop; running in does the reverse. A speed is accepted only when the simulated peaks at that very
speed are inside every limit (the proof is a simulation, not the extrapolation).
"""

from __future__ import annotations

import math
from typing import Any
from collections.abc import Callable

import numpy as np

from wellsim.core.hydraulics import surge, transient as T

__all__ = ["dynamic_schedule", "stand_motion_for_check", "MAX_RUNS"]

MAX_RUNS = 8
REL_TOL = 0.03  # the speed bracket, relative to the proven-safe speed


def stand_motion_for_check(v_peak: float, stand: float, t_acc: float, t_dec: float, round_trip: float) -> T.MotionProfile:
    """Accelerate, hold (two round trips or the rest of the stand, whichever is shorter), decelerate,
    settle two round trips. Shorter than a whole stand at low speed, and still contains both peaks."""
    v = abs(v_peak)
    sign = math.copysign(1.0, v_peak) if v_peak else 1.0
    d_ramps = 0.5 * v * (t_acc + t_dec)
    t_hold_stand = max((stand - d_ramps) / v, 0.0) if v > 0 else 0.0
    t_hold = min(t_hold_stand, 2.0 * round_trip)
    t1, t2, t3 = t_acc, t_acc + t_hold, t_acc + t_hold + t_dec
    t = np.array([0.0, t1, t2, t3, t3 + 2.0 * round_trip])
    return T.MotionProfile(t, sign * np.array([0.0, v, v, 0.0, 0.0]), np.zeros(5))


def _allowances(well, drilling, pts_md: list[float]) -> tuple[np.ndarray, np.ndarray]:
    """psi each point may fall (swab) and rise (surge) from the static column before crossing its limit."""
    swab, surge_ = [], []
    hb = surge.mud_model(drilling.mud)
    geom0 = surge.build_geometry(well, drilling, well.total_depth_md)
    static = surge.profile(well, drilling, hb, geom0, 0.0, 0.0, pts_md)
    for pt in static.points:
        swab.append(pt["swab_margin_psi"])
        surge_.append(pt["surge_margin_psi"])
    return np.array(swab), np.array(surge_)


def _steady_dp(well, drilling, hb, geom, v: float, pts_md: list[float]) -> np.ndarray:
    p = surge.profile(well, drilling, hb, geom, v, 0.0, pts_md)
    p0 = surge.profile(well, drilling, hb, geom, 0.0, 0.0, pts_md)
    return np.array([a["p_psia"] - b["p_psia"] for a, b in zip(p.points, p0.points)])


def _direction(well, drilling, hb, geom, pts_md, sw_allow, sg_allow, v0: float, sign: float, t_acc, t_dec,
               round_trip, warns) -> dict[str, Any]:
    """Largest peak speed whose SIMULATED stand keeps every open-hole point inside both limits.

    A bracket [lo, hi] is kept with lo proven safe by simulation (or 0, the static column) and hi
    proven unsafe. Each new trial is the extrapolation from the last run (the dynamic factors held,
    the cheap steady model scaled), clipped into the bracket, or the midpoint when the extrapolation
    would not shrink it by a quarter. Stops when the bracket is within REL_TOL of lo or after
    MAX_RUNS simulations; the answer is lo, always a simulated pass."""
    tr = drilling.trip
    history = []
    lo, lo_res = 0.0, None
    hi = None
    v = v0
    for _ in range(MAX_RUNS):
        mo = stand_motion_for_check(sign * v, tr.stand_length, t_acc, t_dec, round_trip)
        res = T.simulate(well, drilling, geom.bit_md, mo, record_md=pts_md)
        dmin = np.array([p["min_dp_psi"] for p in res["points"]])
        dmax = np.array([p["max_dp_psi"] for p in res["points"]])
        ok = bool(np.all(-dmin <= sw_allow + 1e-6) and np.all(dmax <= sg_allow + 1e-6))
        history.append({"v_peak_ft_s": v, "ok": ok, "min_dp": float(dmin.min()), "max_dp": float(dmax.max())})
        if ok:
            lo, lo_res = v, (dmin, dmax)
            if v >= v0 - 1e-12:
                break  # the steady limit itself passes dynamically
        else:
            hi = v
        if hi is not None and hi - lo <= REL_TOL * max(lo, 1e-3):
            break
        # extrapolate with this run's dynamic factors on both sides
        steady = np.abs(_steady_dp(well, drilling, hb, geom, sign * v, pts_md))
        drive = np.where(steady > 1e-9, steady, np.nan)
        f_sw = np.nan_to_num(-dmin / drive, nan=0.0)
        f_sg = np.nan_to_num(dmax / drive, nan=0.0)

        def fits(vv):
            st_ = np.abs(_steady_dp(well, drilling, hb, geom, sign * vv, pts_md))
            return bool(np.all(f_sw * st_ <= sw_allow) and np.all(f_sg * st_ <= sg_allow))

        top = hi if hi is not None else v0
        a_, b_ = lo, top
        if fits(b_):
            guess = b_
        else:
            for _ in range(40):
                mid = 0.5 * (a_ + b_)
                if fits(mid):
                    a_ = mid
                else:
                    b_ = mid
                if b_ - a_ < 0.002 * max(a_, 1e-3):
                    break
            guess = a_
        width = top - lo
        mid = 0.5 * (lo + top)
        if not ok:
            guess = min(guess, mid)  # after a failure never above the midpoint: at least bisection speed
        if not (lo + 0.1 * width <= guess <= top - 0.05 * width) or guess == v:
            guess = mid
        v = guess
    if lo_res is None:
        warns.append(f"bit at {geom.bit_md:,.0f} ft: no {'pulling' if sign > 0 else 'running'} speed above zero passed "
                     f"the transient check in {MAX_RUNS} simulations")
        return {"v_peak": 0.0, "runs": len(history), "history": history, "factor": math.nan}
    dmin, dmax = lo_res
    steady = np.abs(_steady_dp(well, drilling, hb, geom, sign * lo, pts_md))
    drive_side = -dmin if sign > 0 else dmax
    factor = float(np.nanmax(np.where(steady > 1e-9, drive_side / steady, np.nan)))
    side = "swab" if (np.max(-dmin / np.maximum(sw_allow, 1e-9)) >= np.max(dmax / np.maximum(sg_allow, 1e-9))) else "surge"
    if hi is not None and hi - lo > REL_TOL * lo:
        warns.append(f"bit at {geom.bit_md:,.0f} ft, {'pulling' if sign > 0 else 'running'}: the speed bracket is "
                     f"{lo * 60 / tr.peak_factor:.0f} to {hi * 60 / tr.peak_factor:.0f} ft/min after {MAX_RUNS} "
                     "simulations; the lower (proven) speed is reported")
    return {"v_peak": lo, "v_fail": hi, "runs": len(history), "history": history, "factor": factor, "governing": side,
            "min_dp_psi": float(dmin.min()), "max_dp_psi": float(dmax.max())}


def dynamic_schedule(well, drilling, steady: dict[str, Any] | None = None,
                     progress: Callable[[int, int], None] | None = None) -> dict[str, Any]:
    """The steady schedule with a transient-checked pulling and running speed at every station."""
    steady = steady if steady is not None else surge.schedule(well, drilling)
    tr = drilling.trip
    warns = list(steady["warnings"])
    for name in ("accel_time", "decel_time"):
        if name not in tr.model_fields_set:
            warns.append(f"trip.{name} defaulted to {getattr(tr, name):g} s")
    hb = steady["mud"]
    pts_md = steady["check_points_md"]
    sw_allow, sg_allow = _allowances(well, drilling, pts_md)
    rows = []
    n = len(steady["rows"])
    for i, row in enumerate(steady["rows"]):
        geom = surge.build_geometry(well, drilling, row["bit_md"])
        a = T.wave_speed(drilling.mud.density * surge.LBM_FT3_PER_PPG, T.DEFAULT_MUD_COMPRESSIBILITY + T.DEFAULT_WALL_COMPLIANCE)
        round_trip = 2.0 * well.total_depth_md / a
        out = dict(row)
        for key, sign in (("pull", 1.0), ("run", -1.0)):
            v_steady = row[f"{key}_avg_ft_min"] / 60.0 * tr.peak_factor
            if v_steady <= 0.0 or row.get(f"{key}_capped"):
                v_steady = min(v_steady if v_steady > 0 else surge.V_MAX, surge.V_MAX)
            if v_steady <= 0.0:
                out.update({f"{key}_dyn_avg_ft_min": 0.0, f"{key}_dyn_factor": math.nan, f"{key}_dyn_runs": 0})
                continue
            d = _direction(well, drilling, hb, geom, pts_md, sw_allow, sg_allow, v_steady, sign, tr.accel_time,
                           tr.decel_time, round_trip, warns)
            vavg = d["v_peak"] / tr.peak_factor * 60.0
            out.update({f"{key}_dyn_avg_ft_min": vavg, f"{key}_dyn_factor": d["factor"], f"{key}_dyn_runs": d["runs"],
                        f"{key}_dyn_governing": d.get("governing"),
                        f"{key}_dyn_s_per_stand": (tr.stand_length / (vavg / 60.0)) if vavg > 0 else math.inf})
        out["pump_out_dynamic"] = out["pull_dyn_avg_ft_min"] < tr.practical_pull_speed
        if out["pump_out_dynamic"] and out.get("q_min_gpm") is None and not out.get("static_underbalanced"):
            # newly needed by the dynamic check: the pump-rate window at the practical speed (steady model,
            # stated on the result)
            out.update(surge._pump_window(well, drilling, hb, geom, tr.practical_pull_speed / 60.0 * tr.peak_factor,
                                          pts_md, warns))
            out["pump_window_basis"] = "steady"
        rows.append(out)
        if progress:
            progress(i + 1, n)
    warns.append(f"dynamic check: one stand simulated per station and direction with {tr.accel_time:g} s acceleration "
                 f"and {tr.decel_time:g} s deceleration; the speed is the fastest whose simulated peaks stay inside every "
                 "open-hole limit (" + ("elastic" if drilling.string_dynamics.elastic else "RIGID") +
                 " string, closed end: see the transient warnings)")
    return {**steady, "rows": rows, "warnings": warns, "dynamic": True}
