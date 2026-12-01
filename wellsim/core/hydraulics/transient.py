"""Transient (dynamic) surge and swab (Q3): compressible mud, fluid inertia and pressure waves.

The annulus from surface to the bit, and the open hole from the bit to TD, are one line of reaches.
In each reach (constant hole and pipe geometry) the dynamic pressure p' (above the static column)
and the upward flow Q obey the water-hammer equations with x measured DOWN the well:

    (rho / g_c) du/dt = -dp'/dx + G(Q, V_p(t))          u = -Q / A, the downward velocity
    dp'/dt + (rho a^2 / g_c) du/dx = 0

G is the frictional gradient of the steady exact solution (D2 / D4b: Herschel-Bulkley, moving
pipe, eccentricity, turbulence, tool joints) at the instantaneous flow and pipe speed: quasi-steady
friction, tabulated per reach on a (Q, V_p) grid for speed. Along dx/dt = +a and -a with
B = rho a / (g_c A),

    C+:  p'_P = p'_A + B (Q_P - Q_A) + a G_A dt
    C-:  p'_P = p'_B - B (Q_P - Q_B) - a G_B dt

(method of characteristics, first-order friction). Boundaries: surface p' = 0 (open flowline);
TD closed (Q = 0); at every change of pipe OD the flow jumps by the displacement,
Q_above = Q_below - V_p (A_od,above - A_od,below); at the bit the closed-end displacement
-V_p A_od plus the pump rate enters. Each reach gets an integer number of steps with its wave speed
adjusted to dx / dt (a fraction of a percent).

Wave speed: a = sqrt(144 g_c / (rho c_eff)), c_eff = mud compressibility + wall compliance, both
inputs (warned when defaulted).

Checks (COMPUTED): a frictionless step in pipe speed gives the Joukowsky jump B dQ = rho a dv / g_c
at the bit; the front reaches surface after L / a; a slow, smooth motion settles to the steady
model at constant speed.

Not modelled (stated on the result): drillstring stretch (the bit is moved exactly as the block;
conservative, the real bit lags and peaks lower), the open-ended bore (the float is assumed: the
transient is closed-end), gel-breaking pressure beyond the yield stress, temperature changes.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from wellsim.core.hydraulics import surge
from wellsim.core.hydraulics.mud_pvt import mud_state

__all__ = ["MotionProfile", "trip_stand_motion", "simulate", "wave_speed", "G_C"]

G_C = 32.174
DEFAULT_MUD_COMPRESSIBILITY = 3.0e-6  # 1/psi, MEMORY: water-based mud is about 3e-6, oil-based 4e-6 to 6e-6
DEFAULT_WALL_COMPLIANCE = 1.0e-6  # 1/psi, MEMORY: casing and formation give, order of magnitude
WAVE_TOL = 0.03  # largest allowed wave-speed adjustment of any reach
DT_MIN = 2.0e-4  # s


@dataclass
class MotionProfile:
    """Pipe velocity (ft/s, + up) and pump rate (ft3/s) against time."""
    t: np.ndarray
    vp: np.ndarray
    q_pump: np.ndarray

    def at(self, t: float) -> tuple[float, float]:
        return float(np.interp(t, self.t, self.vp)), float(np.interp(t, self.t, self.q_pump))


def trip_stand_motion(v_peak_ft_s: float, stand_ft: float, t_accel: float, t_decel: float,
                      t_after: float = 3.0, q_pump: float = 0.0) -> MotionProfile:
    """One stand: ramp to ``v_peak`` over t_accel, hold, ramp down over t_decel, then stopped for
    t_after seconds. The hold length makes the distance moved equal the stand. Sign: + pulling."""
    v = abs(v_peak_ft_s)
    sign = 1.0 if v_peak_ft_s >= 0 else -1.0
    d_ramps = 0.5 * v * (t_accel + t_decel)
    t_hold = max((stand_ft - d_ramps) / v, 0.0) if v > 0 else 0.0
    t1, t2, t3 = t_accel, t_accel + t_hold, t_accel + t_hold + t_decel
    t = np.array([0.0, t1, t2, t3, t3 + t_after])
    vp = sign * np.array([0.0, v, v, 0.0, 0.0])
    return MotionProfile(t, vp, np.full_like(t, q_pump))


def wave_speed(rho_lbm_ft3: float, c_eff_per_psi: float) -> float:
    return math.sqrt(144.0 * G_C / (rho_lbm_ft3 * c_eff_per_psi))


@dataclass
class _Reach:
    top: float
    bottom: float
    area: float  # ft2, annulus flow area (hole minus pipe OD; full hole below the bit)
    a_od: float  # ft2, pipe outside area (0 below the bit)
    n: int
    a: float  # wave speed adjusted to dx/dt
    B: float
    iv: Any  # the surge.Interval (None below the bit)
    q_grid: np.ndarray = field(default=None)
    v_grid: np.ndarray = field(default=None)
    g_table: np.ndarray = field(default=None)  # [len(v_grid), len(q_grid)] lbf/ft3


def _a(d_in: float) -> float:
    return math.pi * (d_in / 12.0) ** 2 / 4.0


def _tabulate(r: _Reach, hb, rho, v_lo: float, v_hi: float, q_max: float, nq: int = 241) -> None:
    if r.iv is None:  # open hole below the bit, no pipe: Newtonian-free estimate from a pipe of the hole size
        from wellsim.core.hydraulics import flow

        r.q_grid = np.linspace(-q_max, q_max, nq)
        r.v_grid = np.array([0.0])
        d_hole = math.sqrt(4.0 * r.area / math.pi) * 12.0
        r.g_table = np.array([[flow.pipe(hb, rho, q, d_hole).g if q != 0.0 else 0.0 for q in r.q_grid]])
        return
    iv = r.iv
    vs = sorted({v_lo, v_hi, 0.0, 0.5 * (v_lo + v_hi), 0.25 * v_lo, 0.25 * v_hi, 0.75 * v_lo, 0.75 * v_hi})
    r.v_grid = np.array(vs)
    r.q_grid = np.linspace(-q_max, q_max, nq)
    tab = np.empty((len(vs), nq))
    stats: dict = {}
    for i, v in enumerate(vs):
        for j, q in enumerate(r.q_grid):
            # q is the annulus flow beside the pipe BODY; the tool joint carries q - v (A_tj - A_body)
            g_body = surge._ann_g(hb, rho, q, v, iv.d_hole, iv.od, 0.0, stats, iv.ecc)
            if iv.tj_frac > 0.0:
                q_tj = q - v * (_a(iv.tj_od) - _a(iv.od))
                g_tj = surge._ann_g(hb, rho, q_tj, v, iv.d_hole, iv.tj_od, 0.0, stats, iv.ecc)
                tab[i, j] = (1.0 - iv.tj_frac) * g_body + iv.tj_frac * g_tj
            else:
                tab[i, j] = g_body
    r.g_table = tab


def _g_now(r: _Reach, vp: float, q: np.ndarray) -> np.ndarray:
    if len(r.v_grid) == 1:
        row = r.g_table[0]
    else:
        k = int(np.clip(np.searchsorted(r.v_grid, vp) - 1, 0, len(r.v_grid) - 2))
        w = (vp - r.v_grid[k]) / (r.v_grid[k + 1] - r.v_grid[k])
        w = min(max(w, 0.0), 1.0)
        row = (1.0 - w) * r.g_table[k] + w * r.g_table[k + 1]
    return np.interp(q, r.q_grid, row)


def simulate(well, drilling, bit_md: float, motion: MotionProfile, *, dt: float = 0.01,
             mud_compressibility: float | None = None, wall_compliance: float | None = None,
             frictionless: bool = False, record_md: list[float] | None = None) -> dict[str, Any]:
    """Simulate the motion with the bit at ``bit_md``. Returns time histories of the dynamic pressure
    and the EMW at the recorded depths (default: the shoe, the bit and TD), the peaks, the wave speed
    and the warnings."""
    warns: list[str] = []
    ms = mud_state(drilling, well)
    hb = surge.mud_model(drilling.mud)
    rho = drilling.mud.density * surge.LBM_FT3_PER_PPG
    c_mud = mud_compressibility
    if c_mud is None:
        if ms.mode == "table" and ms.table_fit:
            c_mud = ms.table_fit["c"]
        else:
            c_mud = DEFAULT_MUD_COMPRESSIBILITY
            warns.append(f"mud compressibility defaulted to {c_mud:g} 1/psi (give it, or a lab density table)")
    c_wall = DEFAULT_WALL_COMPLIANCE if wall_compliance is None else wall_compliance
    if wall_compliance is None:
        warns.append(f"wall compliance (casing and formation give) defaulted to {c_wall:g} 1/psi")
    a0 = wave_speed(rho, c_mud + c_wall)
    geom = surge.build_geometry(well, drilling, bit_md)
    # every reach must hold a whole number of steps; pick dt so no reach's wave speed moves more than
    # WAVE_TOL from a0 (a short BHA reach would otherwise be adjusted by 15% or more)
    lengths = [iv.length for iv in geom.intervals] + ([well.total_depth_md - bit_md]
                                                       if well.total_depth_md - bit_md > 1.0 else [])

    def worst(dt_):
        return max(abs(L_ / (max(1, round(L_ / (a0 * dt_))) * dt_) / a0 - 1.0) for L_ in lengths)

    while worst(dt) > WAVE_TOL and dt > DT_MIN:
        dt *= 0.8
    adj = worst(dt)
    if adj > WAVE_TOL:
        warns.append(f"a reach is too short for the time step: its wave speed is adjusted by {adj:.1%}")
    dx = a0 * dt
    reaches: list[_Reach] = []
    for iv in geom.intervals:
        n = max(1, int(round(iv.length / dx)))
        area = _a(iv.d_hole) - _a(iv.od)
        a_i = iv.length / (n * dt)
        reaches.append(_Reach(iv.top, iv.bottom, area, _a(iv.od), n, a_i, rho * a_i / (G_C * area), iv))
    td = well.total_depth_md
    if td - bit_md > 1.0:
        hole = next(h for h in well.hole if h.top_md - 1e-9 <= 0.5 * (bit_md + td) <= h.bottom_md + 1e-9)
        n = max(1, int(round((td - bit_md) / dx)))
        area = _a(hole.flow_id)
        a_i = (td - bit_md) / (n * dt)
        reaches.append(_Reach(bit_md, td, area, 0.0, n, a_i, rho * a_i / (G_C * area), None))
    v_lo, v_hi = float(min(motion.vp.min(), 0.0)), float(max(motion.vp.max(), 0.0))
    q_max = 2.0 * (max(abs(v_lo), abs(v_hi)) * max(r.a_od for r in reaches) + float(np.abs(motion.q_pump).max())) + 1e-3
    if not frictionless:
        for r in reaches:
            _tabulate(r, hb, rho, v_lo, v_hi, q_max)
    p = [np.zeros(r.n + 1) for r in reaches]
    q = [np.zeros(r.n + 1) for r in reaches]
    # start from the steady state at the initial motion (normally rest)
    vp0, qp0 = motion.at(0.0)
    for k, r in enumerate(reaches):
        q[k][:] = qp0 - vp0 * r.a_od if r.iv is not None else 0.0
    rec_md = record_md if record_md is not None else sorted({well.shoe_md or 0.0, bit_md, td})
    loc = []
    for md in rec_md:
        for k, r in enumerate(reaches):
            if r.top - 1e-9 <= md <= r.bottom + 1e-9:
                j = int(round((md - r.top) / (r.bottom - r.top) * r.n))
                loc.append((k, j))
                break
        else:
            loc.append((len(reaches) - 1, reaches[-1].n))
    t_end = float(motion.t[-1])
    nsteps = int(math.ceil(t_end / dt))
    times = np.empty(nsteps + 1)
    hist = np.empty((nsteps + 1, len(rec_md)))
    times[0] = 0.0
    hist[0] = [p[k][j] for k, j in loc]
    for s in range(1, nsteps + 1):
        t = s * dt
        vp, qp = motion.at(t)
        vp_old, _ = motion.at(t - dt)
        newp = [np.empty_like(x) for x in p]
        newq = [np.empty_like(x) for x in q]
        cps, cms = [], []
        for k, r in enumerate(reaches):
            g = np.zeros(r.n + 1) if frictionless else _g_now(r, vp_old, q[k])
            agdt = r.a * g * dt
            cp = p[k][:-1] - r.B * q[k][:-1] + agdt[:-1]  # C+ arriving at nodes 1..n
            cm = p[k][1:] + r.B * q[k][1:] - agdt[1:]  # C- arriving at nodes 0..n-1
            if r.n > 1:
                newq[k][1:-1] = (cm[1:] - cp[:-1]) / (2.0 * r.B)
                newp[k][1:-1] = 0.5 * (cp[:-1] + cm[1:])
            cps.append(cp[-1])  # at node n (bottom of the reach)
            cms.append(cm[0])  # at node 0 (top of the reach)
        # surface: p' = 0
        newp[0][0] = 0.0
        newq[0][0] = cms[0] / reaches[0].B
        # junctions between reach k (above) and k+1 (below)
        for k in range(len(reaches) - 1):
            ra, rb = reaches[k], reaches[k + 1]
            s_flow = -vp * (ra.a_od - rb.a_od)
            if ra.iv is not None and rb.iv is None:
                s_flow += qp  # the bit: closed-end displacement (a_od of the open hole is 0) plus the pump
            q_b = (cms[k + 1] - cps[k] - ra.B * s_flow) / (ra.B + rb.B)
            newq[k + 1][0] = q_b
            newq[k][-1] = q_b + s_flow
            newp[k][-1] = newp[k + 1][0] = cms[k + 1] - rb.B * q_b
        last = reaches[-1]
        if last.iv is None:
            newq[-1][-1] = 0.0  # TD is closed
            newp[-1][-1] = cps[-1]
        else:
            # bit on bottom: the closed-end displacement and the pump enter at the last node
            q_bit = qp - vp * last.a_od
            newq[-1][-1] = q_bit
            newp[-1][-1] = cps[-1] + last.B * q_bit
        p, q = newp, newq
        times[s] = t
        hist[s] = [p[k][j] for k, j in loc]
    out_pts = []
    tr = drilling.trip
    for idx, md in enumerate(rec_md):
        tvd = well.md_to_tvd(md)
        p_static = ms.static_pressure(tvd, tr.surface_pressure)
        dyn = hist[:, idx] / 144.0  # psi
        emw = (p_static + dyn - surge.P_ATM) / (surge.PSI_PER_PPG_FT * tvd) if tvd > 0 else dyn * math.nan
        pore, frac = surge._window(drilling, tvd, warns)
        out_pts.append({"md": md, "tvd": tvd, "dp_psi": dyn, "emw": emw, "max_dp_psi": float(dyn.max()),
                        "min_dp_psi": float(dyn.min()), "max_emw": float(np.nanmax(emw)), "min_emw": float(np.nanmin(emw)),
                        "pore_emw": pore, "frac_emw": frac})
    warns.append("transient surge: rigid drillstring (the bit moves with the block; the real bit lags, so peaks are "
                 "overstated), closed-end displacement (float assumed), quasi-steady friction, no gel-breaking pressure "
                 "beyond the yield stress")
    if not drilling.bit.float_valve:
        warns.append("the case has no float: the transient treats the pipe as closed-ended, which overstates surge "
                     "and swab against an open-ended string")
    return {"t": times, "points": out_pts, "wave_speed_ft_s": a0, "dt": dt, "reaches": len(reaches),
            "wave_speed_adjustment": adj,
            "nodes": sum(r.n + 1 for r in reaches), "c_eff_per_psi": c_mud + c_wall, "warnings": warns,
            "motion": motion}
