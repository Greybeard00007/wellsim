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

Q6: with ``drilling.string_dynamics.elastic`` (the default) the string is an elastic rod
(string_dynamics.py): the block drives the top, the bit follows through axial stress waves, and each
fluid node sees its own local pipe speed in friction and displacement. ``elastic=False`` is the Q3
rigid string, the bit moving exactly with the block.

Not modelled (stated on the result): the open-ended bore (the float is assumed: the transient is
closed-end), gel-breaking pressure beyond the yield stress (gel.py checks it separately), temperature
changes.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from wellsim.core.hydraulics import surge
from wellsim.core.hydraulics.mud_pvt import mud_state
from wellsim.core.constants import G_C

__all__ = ["MotionProfile", "trip_stand_motion", "simulate", "wave_speed", "G_C"]

DEFAULT_MUD_COMPRESSIBILITY = 3.0e-6  # 1/psi, MEMORY: water-based mud is about 3e-6, oil-based 4e-6 to 6e-6
DEFAULT_WALL_COMPLIANCE = 1.0e-6  # 1/psi, MEMORY: casing and formation give, order of magnitude
WAVE_TOL = 0.03  # largest wave-speed adjustment of a LONG reach
LONG_REACH_FRACTION = 0.05  # a reach at least this fraction of the well counts as long
TRAVEL_TOL = 0.005  # surface-to-TD wave travel time, relative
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
    slopes: np.ndarray = field(default=None)  # PCHIP slopes of each row in q
    dx: np.ndarray = field(default=None)
    last: tuple = field(default=(None, None, None))


def _a(d_in: float) -> float:
    return math.pi * (d_in / 12.0) ** 2 / 4.0


_ROW_CACHE: dict = {}  # (reach geometry and fluid, q_max) -> {v: row}; reused across stations and runs
N_Q = 161
_BASE_V = sorted({0.0} | {x * sgn for x in np.geomspace(0.02, surge.V_MAX, 16) for sgn in (-1.0, 1.0)})


def _q_grid(q_max: float) -> np.ndarray:
    """Symmetric, dense near zero (sinh spacing): small trips and large ones both resolved."""
    x = np.linspace(-1.0, 1.0, N_Q)
    return q_max * np.sinh(4.0 * x) / np.sinh(4.0)


def _point(r: _Reach, hb, rho, v: float, q: float, stats: dict) -> float:
    iv = r.iv
    # q is the annulus flow beside the pipe BODY; the tool joint carries q - v (A_tj - A_body)
    g_body = surge._ann_g(hb, rho, q, v, iv.d_hole, iv.od, 0.0, stats, iv.ecc)
    if iv.tj_frac > 0.0:
        q_tj = q - v * (_a(iv.tj_od) - _a(iv.od))
        g_tj = surge._ann_g(hb, rho, q_tj, v, iv.d_hole, iv.tj_od, 0.0, stats, iv.ecc)
        return (1.0 - iv.tj_frac) * g_body + iv.tj_frac * g_tj
    return g_body


_DRAG_CACHE: dict = {}


def _drag_point(r: _Reach, hb, rho, v: float, q: float, stats: dict) -> float:
    """Q6: mud drag on the pipe, lbf per ft, + up: the exact laminar wall stress on the pipe (concentric
    slot) times the slot width, scaled by the turbulent G over the laminar one. Concentric even when the
    friction is eccentric (the drag only loads and damps the string; stated)."""
    from wellsim.core.hydraulics import flow
    from wellsim.core.hydraulics.laminar import slot_wall_stress

    iv = r.iv

    def one(qq, od):
        fs = flow.annulus(hb, rho, qq, v, iv.d_hole, od)
        h = (iv.d_hole - od) / 24.0
        wdt = 0.5 * math.pi * (iv.d_hole + od) / 12.0
        tau = slot_wall_stress(hb, fs.g_laminar, v, h)
        ratio = fs.g / fs.g_laminar if abs(fs.g_laminar) > 1e-9 else 1.0  # turbulence; drag kept concentric
        return tau * wdt * ratio

    d = one(q, iv.od)
    if iv.tj_frac > 0.0:
        q_tj = q - v * (_a(iv.tj_od) - _a(iv.od))
        return (1.0 - iv.tj_frac) * d + iv.tj_frac * one(q_tj, iv.tj_od)
    return d


def _drag_table(r: _Reach, hb, rho) -> np.ndarray:
    iv = r.iv
    key = (round(iv.d_hole, 9), iv.od, iv.tj_od, round(iv.tj_frac, 12), iv.ecc, hb.tau_y, hb.k, hb.n, round(rho, 9))
    pts = _DRAG_CACHE.setdefault(key, {})
    if len(_DRAG_CACHE) > 256:
        _DRAG_CACHE.clear()
        pts = _DRAG_CACHE.setdefault(key, {})
    stats: dict = {}
    tab = np.empty((len(r.v_grid), len(r.q_grid)))
    for i, v in enumerate(r.v_grid):
        for j, q in enumerate(r.q_grid):
            k = (float(v), float(q))
            dv = pts.get(k)
            if dv is None:
                dv = pts[k] = _drag_point(r, hb, rho, float(v), float(q), stats)
            tab[i, j] = dv
    return tab


def _tabulate(r: _Reach, hb, rho, speeds: list[float], qg: np.ndarray) -> None:
    """Friction table of a reach: speed rows on a fixed grid plus the motion's own speeds (a held speed
    is an exact row), against the flow grid ``qg`` (a sinh-spaced base plus the exact flows of every
    held state, so a hold is an exact point, not an interpolation across the laminar-turbulent
    corners). Every (speed, flow) point is cached by reach geometry and fluid, so the stations of a
    schedule and the runs of a speed search share them."""
    if r.iv is None:  # open hole below the bit, no pipe
        from wellsim.core.hydraulics import flow

        r.q_grid, r.v_grid = qg, np.array([0.0])
        d_hole = math.sqrt(4.0 * r.area / math.pi) * 12.0
        r.g_table = np.array([[flow.pipe(hb, rho, q, d_hole).g if q != 0.0 else 0.0 for q in qg]])
        return
    iv = r.iv
    key = (round(iv.d_hole, 9), iv.od, iv.tj_od, round(iv.tj_frac, 12), iv.ecc, hb.tau_y, hb.k, hb.n, round(rho, 9))
    pts = _ROW_CACHE.setdefault(key, {})
    if len(_ROW_CACHE) > 256:
        _ROW_CACHE.clear()
        pts = _ROW_CACHE.setdefault(key, {})
    lo, hi = min(min(speeds), 0.0), max(max(speeds), 0.0)
    vs = sorted({v for v in _BASE_V if lo - 1e-12 <= v <= hi + 1e-12} | {round(v, 12) for v in speeds} | {0.0})
    tab = np.empty((len(vs), len(qg)))
    stats: dict = {}
    for i, v in enumerate(vs):
        for j, q in enumerate(qg):
            k = (v, float(q))
            g = pts.get(k)
            if g is None:
                g = pts[k] = _point(r, hb, rho, v, float(q), stats)
            tab[i, j] = g
    r.v_grid, r.q_grid, r.g_table = np.array(vs), qg, tab


def _pchip_slopes(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Fritsch-Carlson monotone cubic slopes (PCHIP): shape-preserving, so a monotone friction curve
    is never interpolated into a non-monotone one."""
    h = np.diff(x)
    dlt = np.diff(y) / h
    d = np.zeros_like(y)
    w1, w2 = 2 * h[1:] + h[:-1], h[1:] + 2 * h[:-1]
    same = (dlt[:-1] * dlt[1:]) > 0
    with np.errstate(divide="ignore", invalid="ignore"):
        hm = (w1 + w2) / (w1 / dlt[:-1] + w2 / dlt[1:])
    d[1:-1] = np.where(same, hm, 0.0)
    d[0], d[-1] = dlt[0], dlt[-1]
    return d


def _g_now(r: _Reach, vp: float, q: np.ndarray) -> np.ndarray:
    """Linear in pipe speed between table rows (held speeds are exact rows), monotone cubic in flow.
    The blended row is cached while the pipe speed does not change (the hold is most of a stand)."""
    if r.slopes is None:
        r.slopes = np.array([_pchip_slopes(r.q_grid, row) for row in r.g_table])
        r.dx = np.diff(r.q_grid)
        r.last = (None, None, None)
    if r.last[0] != vp:
        if len(r.v_grid) == 1:
            row, sl = r.g_table[0], r.slopes[0]
        else:
            k = int(np.searchsorted(r.v_grid, vp)) - 1
            k = 0 if k < 0 else (len(r.v_grid) - 2 if k > len(r.v_grid) - 2 else k)
            w = (vp - r.v_grid[k]) / (r.v_grid[k + 1] - r.v_grid[k])
            w = 0.0 if w < 0.0 else (1.0 if w > 1.0 else w)
            row = r.g_table[k] + w * (r.g_table[k + 1] - r.g_table[k])
            sl = r.slopes[k] + w * (r.slopes[k + 1] - r.slopes[k])
        r.last = (vp, row, sl)
    _, row, sl = r.last
    x = r.q_grid
    i = np.searchsorted(x, q) - 1
    np.clip(i, 0, len(x) - 2, out=i)
    h = r.dx[i]
    t = (q - x[i]) / h
    t2 = t * t
    t3 = t2 * t
    return ((2 * t3 - 3 * t2 + 1) * row[i] + (t3 - 2 * t2 + t) * h * sl[i] + (3 * t2 - 2 * t3) * row[i + 1]
            + (t3 - t2) * h * sl[i + 1])


def simulate(well, drilling, bit_md: float, motion: MotionProfile, *, dt: float = 0.02,
             mud_compressibility: float | None = None, wall_compliance: float | None = None,
             frictionless: bool = False, record_md: list[float] | None = None,
             elastic: bool | None = None) -> dict[str, Any]:
    """Simulate the motion with the bit at ``bit_md``. Returns time histories of the dynamic pressure
    and the EMW at the recorded depths (default: the shoe, the bit and TD), the peaks, the wave speed
    and the warnings. ``elastic`` None takes drilling.string_dynamics.elastic (Q6)."""
    warns: list[str] = []
    elastic = drilling.string_dynamics.elastic if elastic is None else elastic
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

    total = sum(lengths)
    long_ones = [L_ for L_ in lengths if L_ >= LONG_REACH_FRACTION * total]

    def adjust(L_, dt_):
        return L_ / (max(1, round(L_ / (a0 * dt_))) * dt_) / a0 - 1.0

    def travel_err(dt_):
        t_true = total / a0
        t_grid = sum(L_ / (a0 * (1.0 + adjust(L_, dt_))) for L_ in lengths)
        return abs(t_grid / t_true - 1.0)

    def ok(dt_):
        return max(abs(adjust(L_, dt_)) for L_ in long_ones) <= WAVE_TOL and travel_err(dt_) <= TRAVEL_TOL

    while not ok(dt) and dt > DT_MIN:
        dt *= 0.8
    adj = max(abs(adjust(L_, dt)) for L_ in long_ones)
    adj_short = max(abs(adjust(L_, dt)) for L_ in lengths)
    t_err = travel_err(dt)
    if not ok(dt):
        warns.append(f"time step at its floor: long-reach wave speed adjusted {adj:.1%}, travel time {t_err:.2%}")
    if adj_short > WAVE_TOL:
        warns.append(f"short reaches (under {LONG_REACH_FRACTION:.0%} of the well) carry wave-speed adjustments up to "
                     f"{adj_short:.0%}; it shifts their local timing by milliseconds, the surface-to-TD travel time is "
                     f"within {t_err:.2%}")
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
    # one flow range for every run on this well (the cache key), covering the fastest trip and the pumps
    a_max = max(max(r.a_od for r in reaches), max(_a(rr.iv.tj_od) for rr in reaches if rr.iv is not None))
    q_max = 1.5 * (surge.V_MAX * a_max + drilling.trip.max_pump_rate / surge.GPM_PER_FT3S)
    speeds = sorted({float(v) for v in motion.vp})
    if elastic:
        # the bit can overshoot the block (a free end doubles a velocity step) and rebound: table rows to twice the
        # speed in the direction of motion and half of it plus 0.3 ft/s back (snapped up to base-grid speeds so
        # every run on this well shares the rows); a node outside is clamped and warned
        v_m = max(abs(v_lo), abs(v_hi))
        fwd = next((v for v in _BASE_V if v >= 2.0 * v_m + 0.3), surge.V_MAX)
        back = next((v for v in _BASE_V if v >= 0.5 * v_m + 0.3), surge.V_MAX)
        speeds = sorted(set(speeds) | ({-back, fwd} if v_hi >= -v_lo else {-fwd, back}))
    # the exact flows of every held state (each distinct pipe speed and pump rate of the motion) in every
    # reach join the base grid, so a hold reads an exact table point
    held = {(float(v), float(qp)) for v, qp in zip(motion.vp, motion.q_pump)}
    extra = {round(qp - v * r.a_od, 12) for v, qp in held for r in reaches if r.iv is not None}
    qg = np.array(sorted(set(_q_grid(q_max).round(12)) | {e for e in extra if abs(e) < q_max}))
    if not frictionless:
        props = surge.interval_props(well, drilling, geom)
        for k, r in enumerate(reaches):
            hb_r, rho_r = (hb, rho) if (props is None or r.iv is None) else props[k]
            _tabulate(r, hb_r, rho_r, speeds, qg)
    # every node of every reach in ONE set of arrays: a step is a few array operations whatever the
    # number of reaches; reach ends (junctions, surface, TD / bit) are fixed by index afterwards
    sizes = [r.n + 1 for r in reaches]
    starts = np.cumsum([0] + sizes[:-1])
    ends = starts + np.array(sizes) - 1
    N = int(sum(sizes))
    Bn = np.concatenate([np.full(sz, r.B) for r, sz in zip(reaches, sizes)])
    An = np.concatenate([np.full(sz, r.a) for r, sz in zip(reaches, sizes)])
    reach_of = np.concatenate([np.full(sz, k) for k, sz in enumerate(sizes)])
    interior = np.ones(N, dtype=bool)
    interior[starts] = False
    interior[ends] = False
    ii = np.nonzero(interior)[0]
    p = np.zeros(N)
    vp0, qp0 = motion.at(0.0)
    q = np.concatenate([np.full(sz, (qp0 - vp0 * r.a_od) if r.iv is not None else 0.0) for r, sz in zip(reaches, sizes)])
    rec_md = record_md if record_md is not None else sorted({well.shoe_md or 0.0, bit_md, td})
    loc = []
    for md in rec_md:
        for k, r in enumerate(reaches):
            if r.top - 1e-9 <= md <= r.bottom + 1e-9:
                loc.append(int(starts[k] + round((md - r.top) / (r.bottom - r.top) * r.n)))
                break
        else:
            loc.append(N - 1)
    loc = np.array(loc)
    t_end = float(motion.t[-1])
    nsteps = int(math.ceil(t_end / dt))
    times = np.arange(nsteps + 1) * dt
    hist = np.empty((nsteps + 1, len(rec_md)))
    hist[0] = p[loc]
    vps = np.interp(times, motion.t, motion.vp)
    qps = np.interp(times, motion.t, motion.q_pump)
    qg = reaches[0].q_grid if not frictionless else None
    if not frictionless:
        assert all(np.array_equal(r.q_grid, qg) for r in reaches), "reaches must share one flow grid"
        dxg = np.diff(qg)
        R = np.empty((len(reaches), len(qg)))
        S = np.empty((len(reaches), len(qg)))
        last_vp = None
    g = np.zeros(N)
    cp = np.zeros(N)
    cm = np.zeros(N)
    jmd = np.array([reaches[k].bottom for k in range(len(reaches) - 1)])
    if elastic:
        from wellsim.core.hydraulics import string_dynamics as SD

        pg = SD.build(well, drilling, geom, dt, rho)
        ps = SD.PipeState(pg)
        piped = np.concatenate([np.full(sz, r.iv is not None) for r, sz in zip(reaches, sizes)])
        md_node = np.concatenate([r.top + np.arange(sz) * (r.bottom - r.top) / r.n for r, sz in zip(reaches, sizes)])
        pidx = np.nonzero(piped)[0]
        md_p = md_node[pidx]
        seg_len = np.diff(md_p)
        # junctions whose pipe-OD change couples the annulus pressure to the pipe: (junction, pipe node, dA)
        coupled = []
        for k in range(len(reaches) - 1):
            ra, rb = reaches[k], reaches[k + 1]
            d_a = ra.a_od - rb.a_od
            if ra.iv is None or abs(d_a) < 1e-12:
                continue
            ni = len(pg.md) - 1 if rb.iv is None else int(np.argmin(np.abs(pg.md - ra.bottom)))
            coupled.append((k, ni, d_a))
        if reaches[-1].iv is not None:
            coupled.append((None, len(pg.md) - 1, reaches[-1].a_od))
        if not frictionless:
            vs = next(r.v_grid for r in reaches if r.iv is not None)
            V = len(vs)
            T3 = np.stack([r.g_table if len(r.v_grid) == V else np.repeat(r.g_table[:1], V, 0) for r in reaches])
            S3 = np.stack([np.array([_pchip_slopes(r.q_grid, row) for row in t]) for r, t in zip(reaches, T3)])
            D3 = np.stack([_drag_table(r, hb_r_, rho_r_) if r.iv is not None else np.zeros((V, len(qg)))
                           for r, (hb_r_, rho_r_) in zip(reaches, [((hb, rho) if (props is None or r.iv is None)
                                                                    else props[k]) for k, r in enumerate(reaches)])])
            dxg = np.diff(qg)
        w_bit_hist = np.empty(nsteps + 1)
        hook_hist = np.empty(nsteps + 1)
        stuck_hist = np.empty(nsteps + 1)
        w_bit_hist[0] = hook_hist[0] = stuck_hist[0] = 0.0
        clipped = 0
    for st in range(1, nsteps + 1):
        vp, qp, vp_old = vps[st], qps[st], vps[st - 1]
        if elastic:
            vnode = np.zeros(N)
            vnode[pidx] = np.interp(md_p, pg.md, ps.w)
            load = np.zeros(len(pg.md))
            if not frictionless:
                if vnode.min() < vs[0] or vnode.max() > vs[-1]:
                    clipped += 1
                kv = np.searchsorted(vs, vnode) - 1
                np.clip(kv, 0, V - 2, out=kv)
                wv = np.clip((vnode - vs[kv]) / (vs[kv + 1] - vs[kv]), 0.0, 1.0)
                i = np.searchsorted(qg, q) - 1
                np.clip(i, 0, len(qg) - 2, out=i)
                h = dxg[i]
                tt = (q - qg[i]) / h
                t2 = tt * tt
                t3 = t2 * tt
                h00, h10, h01, h11 = 2 * t3 - 3 * t2 + 1, (t3 - 2 * t2 + tt) * h, 3 * t2 - 2 * t3, (t3 - t2) * h

                def _herm(kk):
                    # noqa reason: ruff loses reach_of because of the `del` at the end of the function
                    return (h00 * T3[reach_of, kk, i] + h10 * S3[reach_of, kk, i] + h01 * T3[reach_of, kk, i + 1]  # noqa: F821
                            + h11 * S3[reach_of, kk, i + 1])  # noqa: F821

                g = (1.0 - wv) * _herm(kv) + wv * _herm(kv + 1)
                d_lo = D3[reach_of, kv, i] + tt * (D3[reach_of, kv, i + 1] - D3[reach_of, kv, i])
                d_hi = D3[reach_of, kv + 1, i] + tt * (D3[reach_of, kv + 1, i + 1] - D3[reach_of, kv + 1, i])
                dper = ((1.0 - wv) * d_lo + wv * d_hi)[pidx]
                cum = np.concatenate([[0.0], np.cumsum(0.5 * (dper[1:] + dper[:-1]) * seg_len)])
                load += np.interp(pg.span_hi, md_p, cum) - np.interp(pg.span_lo, md_p, cum)
        elif not frictionless:
            if vp_old != last_vp:  # restack the blended rows only when the pipe speed changes
                for k, r in enumerate(reaches):
                    _g_now(r, vp_old, q[starts[k]:starts[k] + 1])  # refreshes r.last for this speed
                    R[k], S[k] = r.last[1], r.last[2]
                last_vp = vp_old
            i = np.searchsorted(qg, q) - 1
            np.clip(i, 0, len(qg) - 2, out=i)
            h = dxg[i]
            tt = (q - qg[i]) / h
            t2 = tt * tt
            t3 = t2 * tt
            g = ((2 * t3 - 3 * t2 + 1) * R[reach_of, i] + (t3 - 2 * t2 + tt) * h * S[reach_of, i]
                 + (3 * t2 - 2 * t3) * R[reach_of, i + 1] + (t3 - t2) * h * S[reach_of, i + 1])
        agdt = An * g * dt
        cp[1:] = p[:-1] - Bn[1:] * q[:-1] + agdt[:-1]  # C+ arriving at node i from i-1 (valid unless i starts a reach)
        cm[:-1] = p[1:] + Bn[:-1] * q[1:] - agdt[1:]  # C- arriving at node i from i+1 (valid unless i ends a reach)
        newq = np.empty(N)
        newp = np.empty(N)
        newq[ii] = (cm[ii] - cp[ii]) / (2.0 * Bn[ii])
        newp[ii] = 0.5 * (cp[ii] + cm[ii])
        newp[0] = 0.0
        newq[0] = cm[0] / Bn[0]
        if elastic:
            # the pressure on every shoulder and on the closed bit is solved WITH the pipe (implicit): at each
            # coupled junction p' = alpha + beta w from the fluid characteristics, so the pipe node sees the
            # force dA (alpha + beta w) -- a dashpot -- and the fluid sees the same w (an explicit lag here
            # pumps energy into the string's ringing)
            a_add = np.zeros(len(pg.md))
            b_add = np.zeros(len(pg.md))
            for k, ni, d_a in coupled:
                if k is None:  # bit on bottom
                    lb = reaches[-1].B
                    al, be = cp[-1] + lb * qp, -lb * d_a
                else:
                    ra, rb = reaches[k], reaches[k + 1]
                    e, s0 = ends[k], starts[k + 1]
                    s_c = qp if (ra.iv is not None and rb.iv is None) else 0.0
                    bs = ra.B + rb.B
                    al = (ra.B * cm[s0] + rb.B * cp[e] + ra.B * rb.B * s_c) / bs
                    be = -ra.B * rb.B * d_a / bs
                a_add[ni] += d_a * al
                b_add[ni] += d_a * be
            t0 = times[st - 1]
            for k_ in range(1, pg.substeps + 1):
                ps.step(float(np.interp(t0 + k_ * pg.dt_s, motion.t, motion.vp)), load, a_add, b_add)
            v_j = np.interp(jmd, pg.md, ps.w) if len(jmd) else jmd
            for k, ni, _ in coupled:
                if k is not None:
                    v_j[k] = ps.w[ni]
            v_bit = float(ps.w[-1])
            w_bit_hist[st], hook_hist[st] = v_bit, ps.f_dn[0]
            stuck_hist[st] = float(ps.stuck[1:].mean())
        for k in range(len(reaches) - 1):
            ra, rb = reaches[k], reaches[k + 1]
            e, s0 = ends[k], starts[k + 1]
            s_flow = -(v_j[k] if elastic else vp) * (ra.a_od - rb.a_od)
            if ra.iv is not None and rb.iv is None:
                s_flow += qp  # the bit: closed-end displacement plus the pump
            q_b = (cm[s0] - cp[e] - ra.B * s_flow) / (ra.B + rb.B)
            newq[s0] = q_b
            newq[e] = q_b + s_flow
            newp[e] = newp[s0] = cm[s0] - rb.B * q_b
        last = reaches[-1]
        if last.iv is None:
            newq[-1] = 0.0  # TD is closed
            newp[-1] = cp[-1]
        else:
            q_bit = qp - (v_bit if elastic else vp) * last.a_od  # bit on bottom: displacement and pump at the last node
            newq[-1] = q_bit
            newp[-1] = cp[-1] + last.B * q_bit
        p, q = newp, newq
        hist[st] = p[loc]
    del reach_of, qg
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
    extra: dict[str, Any] = {"elastic": elastic}
    if elastic:
        sd = drilling.string_dynamics
        inclined = pg.friction_total > 1.0
        for name in ("friction_cased", "friction_open"):
            if inclined and name not in sd.model_fields_set:
                warns.append(f"string_dynamics.{name} defaulted to {getattr(sd, name):g} (wall friction in the inclined "
                             "or curved hole)")
        if abs(pg.adjust) > 0.025:
            warns.append(f"drillstring wave speed scaled by {pg.adjust:+.1%} to fit the time grid")
        if clipped:
            warns.append(f"local pipe speed left the friction table on {clipped} steps (clamped to its edge)")
        warns.append("elastic drillstring: axial waves in the steel with the bore mud carried along (float), mud drag, "
                     "shoulder and bit pressure loads and soft-string Coulomb wall friction; torsion, lateral vibration "
                     "and derrick / drill-line stretch not modelled; the static state carries no mobilised friction")
        extra.update({"bit_velocity": w_bit_hist, "hook_load_change_lbf": hook_hist, "stuck_fraction": stuck_hist,
                      "string_wave_speed_ft_s": pg.c_nominal, "string_travel_time_s": pg.travel_time,
                      "string_period_s": 4.0 * pg.travel_time, "wall_friction_capacity_lbf": pg.friction_total,
                      "string_substeps": pg.substeps, "string_wave_adjust": pg.adjust,
                      "max_bit_lag_ft_s": float(np.max(np.abs(w_bit_hist - vps)))})
        warns.append("transient surge: closed-end displacement (float assumed), quasi-steady friction, no gel-breaking "
                     "pressure beyond the yield stress (see the gel-breaking check)")
    else:
        warns.append("transient surge: RIGID drillstring (the bit moves exactly with the block), closed-end "
                     "displacement (float assumed), quasi-steady friction, no gel-breaking pressure beyond the yield "
                     "stress")
    if not drilling.bit.float_valve:
        warns.append("the case has no float: the transient treats the pipe as closed-ended, which overstates surge "
                     "and swab against an open-ended string")
    return {"t": times, "points": out_pts, "wave_speed_ft_s": a0, "dt": dt, "reaches": len(reaches),
            "wave_speed_adjustment": adj, "wave_speed_adjustment_short": adj_short, "travel_time_error": t_err,
            "nodes": sum(r.n + 1 for r in reaches), "c_eff_per_psi": c_mud + c_wall, "warnings": warns,
            "motion": motion, **extra}
