"""Q7: managed pressure drilling (MPD) with surface back pressure (SBP): how much SBP to hold,
what limits it, and stripping out of hole.

Model (COMPUTED from the D3 steady profile; nothing here is fitted):

- The annulus is closed at surface by a rotating control device (RCD) and the returns go through
  a choke that holds SBP (psi gauge). The pressure at any open-hole point is the steady profile
  of the trip model with the flowline at p_atm + SBP: p(z) = SBP + static column + annulus
  friction above z (pumps on: the circulating friction; pipe moving: swab or surge). With a
  constant mud this is exactly additive in SBP; with the Q2 downhole density the column is
  integrated again from the new surface pressure, so the SBP also compresses the mud.
- Constant bottomhole pressure (CBHP): the pressure at the CONTROL POINT (default TD) is held at
  a target (default the pore pressure there plus the trip swab margin). Pumps on the SBP is the
  target less column and friction; pumps off (a connection) the friction is gone and the SBP
  rises by the annulus friction above the control point. Each ramp step gets its own SBP.
- The SBP window: every open-hole check point must stay at or above pore + swab margin and at or
  below fracture - surge margin (the trip limits). Each limit gives a bound on SBP; the bounds are
  found by a root search on the SBP (exact in one step for a constant mud) and returned on the
  safe side of the 0.001 psi tolerance.
- Limits on the SBP itself: the choke's lowest controllable SBP (pumps on), the RCD static rating
  (connections) and the RCD dynamic rating (rotating, stripping).
- A float (non-return valve) is REQUIRED: with SBP on the annulus and the string open at surface,
  an open string would U-tube the annulus up the bore.
- Stripping out of hole (pumps off, closed end, pulling): the swab lowers the open hole. Two
  speeds are given at each bit depth:
  * CBHP compensated: the choke raises SBP while the pipe moves so the control point stays on
    target, SBP = SBP_static + swab at the control point. Shallower points see less swab and so
    get MORE pressure than they had at rest, which the fracture limit (often at the shoe) caps,
    with the RCD dynamic rating.
  * Choke fixed at the static SBP: the swab is taken by the trip margin alone, as a conventional
    trip.
  Each is the largest peak speed that passes, bisected to 0.5% as the trip schedule.
- Heavy cap: before the RCD element comes off, a heavier mud spotted from surface replaces the
  static SBP. The cap is spotted balanced in the annulus and the bore with the bit at the spot
  depth; the pipe then comes out wet through the float. Base mud below the cap is conserved, so
  the cap bottom moves down as the steel leaves. Two fills are worked: the hole topped up with cap
  mud (the cap grows, its pressure rises from the spot to pipe out) and with base mud (the slug
  spreads into the larger bore, its pressure falls). The cap height is chosen so the lowest
  pressure over the pull still covers the static SBP, then the highest is checked against the
  fracture limit. The cap adds k (rho_cap - rho_mud) dTVD at surface densities.
- Not modelled: rotation (its effect on ECD; the D4 concentric model would lower it), cuttings
  load, circulating temperature, choke response time, the trip into the hole (stripping in),
  friction in the line from the RCD to the choke, and intermediate pipe positions of the cap
  pull (only the two ends are checked).
"""

from __future__ import annotations

import math
from typing import Any
from collections.abc import Callable

from wellsim.core.hydraulics import surge
from wellsim.core.numerics import brent
from wellsim.core.constants import FT3_PER_BBL as BBL_FT3

__all__ = ["analysis", "Context", "passes", "cap_design", "BBL_FT3", "SBP_TOL", "MARGIN_TOL"]

K = surge.PSI_PER_PPG_FT  # EMW conversions (0.052)
P_ATM = surge.P_ATM
SBP_TOL = 1e-3  # psi
V_REL_TOL = 0.005
MARGIN_TOL = 1e-6  # psi


class Context:
    """One well and drilling block, profiles evaluated at any SBP, pipe speed and pump rate."""

    def __init__(self, well, drilling, warns: list[str] | None = None, control_md: float | None = None):
        self.well, self.dr = well, drilling
        self.warns = warns if warns is not None else []
        self.hb = surge.mud_model(drilling.mud)
        self.pts = surge.check_points(well, drilling)
        self.control_md = control_md if control_md is not None else well.total_depth_md
        self.control_tvd = well.md_to_tvd(self.control_md)
        self._dr: dict[float, Any] = {}
        self._geom: dict[float, surge.Geometry] = {}
        self._ev: dict[tuple, dict] = {}

    def at(self, sbp: float):
        key = round(sbp, 9)
        d = self._dr.get(key)
        if d is None:
            if len(self._dr) > 128:
                self._dr.clear()
            d = self.dr.model_copy(update={"trip": self.dr.trip.model_copy(update={"surface_pressure": P_ATM + sbp})})
            self._dr[key] = d
        return d

    def geom(self, bit: float) -> surge.Geometry:
        g = self._geom.get(bit)
        if g is None:
            g = surge.build_geometry(self.well, self.dr, bit)
            for w in g.warnings:
                if w not in self.warns:
                    self.warns.append(w)
            self._geom[bit] = g
        return g

    def ev(self, bit: float, sbp: float, vp: float = 0.0, q: float = 0.0) -> dict[str, Any]:
        """Profile at SBP (psi gauge), pipe speed vp (ft/s, + up) and pump rate q (ft3/s)."""
        key = (bit, round(sbp, 9), vp, q)
        e = self._ev.get(key)
        if e is not None:
            return e
        if len(self._ev) > 4096:
            self._ev.clear()
        pr = surge.profile(self.well, self.at(sbp), self.hb, self.geom(bit), vp, q, self.pts + [self.control_md],
                           self.warns)
        pts, ctrl = pr.points[:-1], pr.points[-1]
        gs = min(pts, key=lambda p: p["swab_margin_psi"])
        gu = min(pts, key=lambda p: p["surge_margin_psi"])
        e = {"p_ctrl": ctrl["p_psia"], "swab": gs["swab_margin_psi"], "surge": gu["surge_margin_psi"],
             "swab_md": gs["md"], "surge_md": gu["md"], "points": pts, "friction": pr.friction_psi}
        self._ev[key] = e
        return e


def _root(fn: Callable[[float], float]) -> tuple[float, bool]:
    """Root of fn(s), increasing in s with slope near 1 (pressure against SBP), searched on s >= 0.
    When fn(0) >= 0 the root is below zero SBP: -fn(0) is returned as an ESTIMATE (exact for a constant
    mud) with reachable False."""
    f0 = fn(0.0)
    if f0 >= 0.0:
        return -f0, False
    s1 = -f0
    f1 = fn(s1)
    if abs(f1) <= 1e-9 * max(1.0, s1):
        return s1, True
    if f1 > 0.0:
        lo, flo, hi, fhi = 0.0, f0, s1, f1
    else:
        lo, flo = s1, f1
        step = max(-2.0 * f1, 1.0)
        hi = s1 + step
        fhi = fn(hi)
        while fhi < 0.0:
            lo, flo = hi, fhi
            step *= 2.0
            hi += step
            fhi = fn(hi)
    return brent(fn, lo, hi, fa=flo, fb=fhi, xtol=SBP_TOL, rtol=1e-12), True


def _lower(fn) -> tuple[float, bool]:
    """Smallest SBP with fn(s) >= 0 (fn increasing, slope near 1), stepped onto the safe side by the
    shortfall itself, so the answer moves only by what it lacked."""
    s, ok = _root(fn)
    if ok:
        f = fn(s)
        while f < 0.0:
            s += -f + 1e-9 * max(1.0, s)
            f = fn(s)
    return s, ok


def _upper(fn) -> tuple[float, bool]:
    """Largest SBP with fn(s) >= 0 for fn DECREASING in s (slope near -1), on the safe side. Below zero:
    an estimate (fn(0) < 0 means even no SBP keeps the limit)."""
    s, ok = _root(lambda x: -fn(x))
    if ok:
        f = fn(s)
        while f < 0.0:
            s -= -f + 1e-9 * max(1.0, s)
            f = fn(s)
    return s, ok


def _max_speed(ok_fn: Callable[[float], bool]) -> tuple[float, str | None]:
    """Largest peak speed (ft/s) with ok_fn true, bisected to 0.5% (ok_fn monotone)."""
    if not ok_fn(0.0):
        return 0.0, "rest"
    if ok_fn(surge.V_MAX):
        return surge.V_MAX, "capped"
    lo, hi = 0.0, surge.V_MAX
    while hi - lo > V_REL_TOL * max(lo, 1e-3):
        mid = 0.5 * (lo + hi)
        if ok_fn(mid):
            lo = mid
        else:
            hi = mid
    return lo, None


def _bounds(ctx: Context, bit: float, vp: float = 0.0, q: float = 0.0) -> dict[str, Any]:
    lo, lo_ok = _lower(lambda s: ctx.ev(bit, s, vp, q)["swab"])
    hi, hi_ok = _upper(lambda s: ctx.ev(bit, s, vp, q)["surge"])
    return {"lo": lo, "hi": hi, "lo_needed": lo_ok, "hi_reachable": hi_ok, "feasible": hi >= max(lo, 0.0)}


def _hold(ctx: Context, bit: float, p_t: float, vp: float = 0.0, q: float = 0.0) -> tuple[float, bool]:
    """SBP that puts the control point on the target, never below it."""
    return _lower(lambda s: ctx.ev(bit, s, vp, q)["p_ctrl"] - p_t)


def passes(e: dict, sbp: float, rating: float | None) -> bool:
    """Every open-hole point inside its limit (to MARGIN_TOL: a target set exactly on pore + margin holds
    that point at zero margin) and the SBP inside the rating."""
    return e["swab"] >= -MARGIN_TOL and e["surge"] >= -MARGIN_TOL and (rating is None or sbp <= rating)


def _stations(well, drilling, top: float) -> list[float]:
    tr = drilling.trip
    td = well.total_depth_md
    ds = {td, top} | {td - i * tr.station_interval for i in range(int(td // tr.station_interval) + 1)}
    return sorted((d for d in ds if d >= top - 1e-9 and d > 0.0), reverse=True)


# --- the heavy cap ---------------------------------------------------------------------------------

def _segments_annulus(well, geom: surge.Geometry) -> list[tuple[float, float, float]]:
    out = []
    for iv in geom.intervals:
        steel = (1.0 - iv.tj_frac) * iv.od ** 2 + iv.tj_frac * iv.tj_od ** 2
        out.append((iv.top, iv.bottom, math.pi * (iv.d_hole ** 2 - steel) / 4.0 / 144.0))
    for top, bot, a in _segments_hole(well):
        lo = max(top, geom.bit_md)
        if bot > lo:
            out.append((lo, bot, a))
    return out


def _segments_hole(well) -> list[tuple[float, float, float]]:
    return [(h.top_md, h.bottom_md, math.pi * h.flow_id ** 2 / 4.0 / 144.0) for h in well.hole]


def _vol(segs, a: float, b: float) -> float:
    return sum(ar * max(0.0, min(b, bot) - max(a, top)) for top, bot, ar in segs)


def _md_from_top(segs, v: float) -> float:
    acc = 0.0
    for top, bot, ar in segs:
        dv = ar * (bot - top)
        if acc + dv >= v:
            return top + (v - acc) / ar
        acc += dv
    return segs[-1][1]


def _md_from_bottom(segs, v: float) -> float:
    acc = 0.0
    for top, bot, ar in reversed(segs):
        dv = ar * (bot - top)
        if acc + dv >= v:
            return bot - (v - acc) / ar
        acc += dv
    return segs[0][0]


def cap_design(ctx: Context, spot_md: float, dp_req: float, dp_max: float, cap_density: float) -> dict[str, Any]:
    """Heavy cap spotted with the bit at ``spot_md`` that keeps at least ``dp_req`` psi over the static
    column on the open hole through the pull, for both fills; ``dp_max`` is the fracture side."""
    well, dr = ctx.well, ctx.dr
    d_rho = cap_density - dr.mud.density
    td = well.total_depth_md
    shoe = well.shoe_md or 0.0
    if d_rho <= 0.0:
        return {"ok": False, "reason": f"the cap ({cap_density:g} ppg) is not heavier than the mud "
                f"({dr.mud.density:g} ppg)", "fills": {}}
    geom = ctx.geom(spot_md)
    ann = _segments_annulus(well, geom)
    bore = [(iv.top, iv.bottom, math.pi * iv.id ** 2 / 4.0 / 144.0) for iv in geom.intervals]
    hole = _segments_hole(well)
    kd = K * d_rho  # cap minus mud, ppg, on the 0.052 basis
    tvd = well.md_to_tvd

    def state(h_in: float, fill: str) -> dict[str, Any]:
        v_cap = _vol(ann, 0.0, h_in)
        v_below = _vol(ann, h_in, td)
        b = _md_from_bottom(hole, v_below)
        dp_in = kd * tvd(h_in)
        if fill == "cap":
            t = 0.0
            dp_out = kd * tvd(b)
        else:
            t = _md_from_bottom(hole, v_below + v_cap)
            dp_out = kd * (tvd(b) - tvd(t))
        return {"h_in_md": h_in, "h_in_tvd": tvd(h_in), "annulus_bbl": v_cap / BBL_FT3,
                "volume_bbl": (v_cap + _vol(bore, 0.0, h_in)) / BBL_FT3, "dp_in": dp_in,
                "dp_out": dp_out, "top_out_md": t, "bottom_out_md": b, "dp_min": min(dp_in, dp_out),
                "dp_max": max(dp_in, dp_out)}

    h_top = min(spot_md, shoe) if shoe > 0 else spot_md
    fills = {}
    for fill in ("cap", "base"):
        if dp_req <= 0.0:
            fills[fill] = {"ok": True, "needed": False, "h_in_md": 0.0, "volume_bbl": 0.0, "dp_in": 0.0, "dp_out": 0.0,
                           "dp_min": 0.0, "dp_max": 0.0, "reason": "the mud alone holds the open hole at rest"}
            continue
        full = state(h_top, fill)
        if full["dp_min"] < dp_req:
            fills[fill] = {**full, "ok": False, "needed": True,
                           "reason": f"even a cap to {h_top:,.0f} ft MD gives only {full['dp_min']:,.0f} psi of the "
                           f"{dp_req:,.0f} psi needed: use a heavier cap"}
            continue
        h = brent(lambda x: state(x, fill)["dp_min"] - dp_req, 0.0, h_top, xtol=0.01, rtol=1e-12)
        while state(h, fill)["dp_min"] < dp_req:
            h += 0.01
        s = state(h, fill)
        reasons = []
        if s["bottom_out_md"] > shoe + 1e-6:
            reasons.append(f"with the pipe out the cap reaches {s['bottom_out_md']:,.0f} ft MD, below the shoe")
        if s["dp_max"] > dp_max:
            reasons.append(f"its highest pressure over the pull ({s['dp_max']:,.0f} psi over the column) exceeds the "
                           f"{dp_max:,.0f} psi the fracture limit allows")
        fills[fill] = {**s, "ok": not reasons, "needed": True, "reason": "; ".join(reasons)}
    good = [f for f in ("cap", "base") if fills[f].get("ok")]
    rec = min(good, key=lambda f: (fills[f]["dp_max"], fills[f]["volume_bbl"])) if good else None
    return {"ok": rec is not None, "recommended": rec, "fills": fills, "cap_density": cap_density, "spot_md": spot_md,
            "dp_req": dp_req, "dp_max": dp_max,
            "reason": "" if rec else "no cap of this weight works with either fill"}


# --- the analysis ----------------------------------------------------------------------------------

def _mud_range(well, dr, p_t: float, q: float, mpd, control_md: float, warns: list[str]) -> dict[str, Any]:
    """Mud weights between which MPD holds the target at TD: heaviest where the pumps-on SBP falls to the
    choke minimum, lightest where the connection SBP reaches the RCD static rating."""
    td = well.total_depth_md

    def ctx_for(rho):
        return Context(well, dr.model_copy(update={"mud": dr.mud.model_copy(update={"density": rho})}), [], control_md)

    def s_on(rho):
        return _hold(ctx_for(rho), td, p_t, 0.0, q)[0]

    def s_off(rho):
        return _hold(ctx_for(rho), td, p_t)[0]

    rho0 = dr.mud.density
    out: dict[str, Any] = {"heaviest": None, "lightest": None}

    def solve(fn, lo, hi):
        try:
            flo, fhi = fn(lo), fn(hi)
        except Exception:  # noqa: BLE001  (e.g. a retort that no longer balances)
            return None
        if flo * fhi > 0.0:
            return None
        return brent(fn, lo, hi, fa=flo, fb=fhi, xtol=1e-4, rtol=1e-10)

    lo_r, hi_r = max(rho0 - 6.0, 6.0), rho0 + 6.0
    out["heaviest"] = solve(lambda r: s_on(r) - mpd.min_sbp, lo_r, hi_r)
    cands = []
    if mpd.rcd_static_rating is not None:
        cands.append(solve(lambda r: s_off(r) - mpd.rcd_static_rating, lo_r, hi_r))
    if mpd.rcd_dynamic_rating is not None:
        cands.append(solve(lambda r: s_on(r) - mpd.rcd_dynamic_rating, lo_r, hi_r))
    cands = [c for c in cands if c is not None]
    out["lightest"] = max(cands) if cands else None
    return out


def analysis(well, drilling, progress: Callable[[int, int], None] | None = None) -> dict[str, Any]:
    """SBP to hold at every station from TD to the cap depth: at rest, circulating and stripping out, the
    connection ramp and gel start with the bit on bottom, the heavy cap and the MPD mud-weight range."""
    mpd = drilling.mpd
    if mpd is None:
        raise ValueError("the drilling block has no mpd settings (drilling.mpd)")
    if not drilling.bit.float_valve:
        raise ValueError("MPD needs a float (non-return valve) in the string: with SBP on the annulus an open string "
                         "U-tubes the annulus mud up the bore")
    tr = drilling.trip
    td = well.total_depth_md
    shoe = well.shoe_md or 0.0
    warns: list[str] = []
    flags: list[dict[str, str]] = []
    ctrl_md = mpd.control_md if mpd.control_md is not None else td
    if ctrl_md > td:
        raise ValueError(f"the control point ({ctrl_md:,.0f} ft MD) is below TD ({td:,.0f} ft MD)")
    ctx = Context(well, drilling, warns, ctrl_md)
    ctvd = ctx.control_tvd
    pore_c, frac_c = surge._window(drilling, ctvd, warns)
    if mpd.target_emw is None:
        target = pore_c + tr.swab_margin
        warns.append(f"mpd.target_emw not given: holding {target:.2f} ppg (pore {pore_c:.2f} + trip margin "
                     f"{tr.swab_margin:g}) at the control point")
    else:
        target = mpd.target_emw
    p_t = P_ATM + K * target * ctvd
    if mpd.control_md is None:
        warns.append(f"control point at TD ({td:,.0f} ft MD): the bottomhole pressure is held constant")
    if "min_sbp" not in mpd.model_fields_set:
        warns.append(f"mpd.min_sbp defaulted to {mpd.min_sbp:g} psi (the lowest SBP the choke controls well)")
    if mpd.rcd_static_rating is None:
        warns.append("mpd.rcd_static_rating not given: the connection SBP is NOT checked against the RCD")
    if mpd.rcd_dynamic_rating is None:
        warns.append("mpd.rcd_dynamic_rating not given: drilling and stripping SBP are NOT checked against the RCD")
    v_avg = mpd.strip_speed if mpd.strip_speed is not None else tr.practical_pull_speed
    if mpd.strip_speed is None:
        warns.append(f"mpd.strip_speed not given: stripping checked at the practical pull speed, {v_avg:g} ft/min")
    v_plan = v_avg / 60.0 * tr.peak_factor
    q = mpd.pump_rate / surge.GPM_PER_FT3S
    warns.append("SBP is gauge at the annulus below the RCD; profile = SBP + mud column + annulus friction (steady, "
                 "rigid pipe); rotation and cuttings load are not in the ECD")
    warns.extend(surge.eccentricity_notes(drilling))
    spot = mpd.cap_spot_md if mpd.cap_spot_md is not None else shoe
    if spot <= 0.0:
        spot = td
    if spot > td:
        raise ValueError(f"mpd.cap_spot_md ({spot:,.0f} ft) is below TD")
    rcd_s, rcd_d = mpd.rcd_static_rating, mpd.rcd_dynamic_rating

    depths = _stations(well, drilling, spot)
    rows = []
    for i, d in enumerate(depths):
        st_b = _bounds(ctx, d)
        on_b = _bounds(ctx, d, 0.0, q)
        s_off, off_ok = _hold(ctx, d, p_t)
        s_on, on_ok = _hold(ctx, d, p_t, 0.0, q)
        s_hold = max(s_off, 0.0)

        def strip_state(v, d=d):
            s, _ = _hold(ctx, d, p_t, v)
            s = max(s, 0.0)
            e = ctx.ev(d, s, v)
            return s, e, passes(e, s, rcd_d)

        v_cb, why_cb = _max_speed(lambda v: strip_state(v)[2])

        def fixed_ok(v, d=d):
            return passes(ctx.ev(d, s_hold, v), s_hold, rcd_d)

        v_fx, why_fx = _max_speed(fixed_ok)
        s_pl, e_pl, ok_pl = strip_state(v_plan)
        row = {
            "bit_md": d, "bit_tvd": well.md_to_tvd(d),
            "sbp_static": s_off, "static_reachable": off_ok, "static_lo": st_b["lo"], "static_hi": st_b["hi"],
            "static_ok": st_b["lo"] - SBP_TOL <= s_hold <= st_b["hi"] + SBP_TOL,
            "sbp_circ": s_on, "circ_reachable": on_ok, "circ_lo": on_b["lo"], "circ_hi": on_b["hi"],
            "circ_ok": on_b["lo"] - SBP_TOL <= max(s_on, 0.0) <= on_b["hi"] + SBP_TOL,
            "afp_ctrl_psi": s_off - s_on,
            "sbp_strip": s_pl, "strip_ok": ok_pl, "strip_governing_md": e_pl["surge_md"] if e_pl["surge"] < e_pl["swab"]
            else e_pl["swab_md"],
            "v_cbhp_ft_min": v_cb / tr.peak_factor * 60.0, "v_cbhp_limit": why_cb,
            "v_fixed_ft_min": v_fx / tr.peak_factor * 60.0, "v_fixed_limit": why_fx,
        }
        rows.append(row)
        if progress:
            progress(i + 1, len(depths) + 2)

    # connection with the bit on bottom
    bot = rows[0]
    steps = []
    n = mpd.ramp_steps
    for k in range(n, -1, -1):
        qk = q * k / n
        s, ok = _hold(ctx, td, p_t, 0.0, qk)
        su = max(s, 0.0)
        e = ctx.ev(td, su, 0.0, qk)
        lim = rcd_s if k == 0 else rcd_d
        steps.append({"rate_gpm": mpd.pump_rate * k / n, "sbp": s, "sbp_set": su, "reachable": ok,
                      "bhp_emw": (e["p_ctrl"] - P_ATM) / (K * ctvd), "pore_margin_psi": e["swab"],
                      "frac_margin_psi": e["surge"], "rcd_rating": lim,
                      "ok": passes(e, su, lim) and (k == 0 or su >= mpd.min_sbp)})
    gel_start = None
    from wellsim.core.hydraulics import gel as G

    curve = G.gel_curve(drilling.mud)
    if curve is not None:
        t_c = drilling.gel.slips_time
        tau = curve.at(t_c)
        co = G.coefficients(well, drilling, td)
        g_ctrl = tau * co.annulus_above(min(ctrl_md, td))
        s_start = max(bot["sbp_static"] - g_ctrl, 0.0)
        e = ctx.ev(td, s_start)
        worst = min((p["surge_margin_psi"] - tau * co.annulus_above(min(p["md"], td)), p["md"]) for p in e["points"])
        gel_start = {"t_min": t_c, "tau": tau, "extrapolated": curve.extrapolated(t_c), "gel_ctrl_psi": g_ctrl,
                     "sbp_start": s_start, "compensated": bot["sbp_static"] - g_ctrl >= 0.0,
                     "frac_margin_psi": worst[0], "worst_md": worst[1], "ok": worst[0] >= -MARGIN_TOL,
                     "frac_margin_uncompensated_psi": min(p["surge_margin_psi"] - tau * co.annulus_above(min(p["md"], td))
                                                          for p in ctx.ev(td, max(bot["sbp_static"], 0.0))["points"])}
        if "slips_time" not in drilling.gel.model_fields_set:
            warns.append(f"connection time for the gel taken as gel.slips_time, {t_c:g} min (defaulted)")
    if progress:
        progress(len(depths) + 1, len(depths) + 2)

    cap = None
    if mpd.cap_density is not None:
        srow = next(r for r in rows if abs(r["bit_md"] - spot) < 1e-6)
        cap = cap_design(ctx, spot, srow["static_lo"], srow["static_hi"], mpd.cap_density)
        if not ctx_constant(drilling, well):
            warns.append("the cap's extra pressure uses surface densities; with the downhole density model the real "
                         "difference differs slightly")
    mud_rng = _mud_range(well, drilling, p_t, q, mpd, ctrl_md, warns)
    if mud_rng["heaviest"] is None:
        warns.append("MPD mud-weight range: no mud within 6 ppg of this one brings the drilling SBP to the choke "
                     "minimum (or the mud model refused the change)")
    if progress:
        progress(len(depths) + 2, len(depths) + 2)

    # complications: one line per kind, over the bit depths where it occurs (deepest row gives the numbers)
    def flag(level, text):
        if not any(f["text"] == text for f in flags):
            flags.append({"level": level, "text": text})

    def over(cond):
        hit = [r for r in rows if cond(r)]
        if not hit:
            return None, ""
        a_, b_ = hit[0]["bit_md"], hit[-1]["bit_md"]
        return hit[0], (f"bit at {a_:,.0f} ft" if len(hit) == 1 else f"bit from {a_:,.0f} up to {b_:,.0f} ft")

    r, at = over(lambda r: r["static_lo"] > r["static_hi"])
    if r:
        flag("error", f"{at}: no SBP holds the open hole at rest (needs at least {r['static_lo']:,.0f} psi for the "
             f"pore limit, fracture allows at most {r['static_hi']:,.0f}): the window is too narrow for this mud's "
             "gradient")
    r, at = over(lambda r: r["static_lo"] <= r["static_hi"] and not r["static_ok"])
    if r:
        flag("error", f"{at}: holding the target needs {r['sbp_static']:,.0f} psi at rest, outside the open-hole SBP "
             f"window {max(r['static_lo'], 0):,.0f} to {r['static_hi']:,.0f} psi: move the target or the control point")
    r, at = over(lambda r: not r["static_reachable"])
    if r:
        flag("warning", f"{at}: the mud alone is above the target at rest ({-r['sbp_static']:,.0f} psi over): this "
             "is conventional overbalance; lighten the mud to use MPD")
    r, at = over(lambda r: r["circ_lo"] > r["circ_hi"])
    if r:
        flag("error", f"{at}: circulating at {mpd.pump_rate:g} gpm no SBP fits the window ({r['circ_lo']:,.0f} psi "
             f"needed, {r['circ_hi']:,.0f} allowed): the friction profile is too steep for the window")
    r, at = over(lambda r: r["sbp_circ"] < mpd.min_sbp)
    if r:
        flag("warning", f"{at}: circulating SBP {r['sbp_circ']:,.0f} psi is below the choke minimum {mpd.min_sbp:g} "
             "psi: mud too heavy (or rate too high) to hold the target; at the choke minimum the bottomhole pressure "
             "runs above it")
    if rcd_d is not None:
        r, at = over(lambda r: r["sbp_circ"] > rcd_d)
        if r:
            flag("error", f"{at}: circulating SBP {r['sbp_circ']:,.0f} psi exceeds the RCD dynamic rating {rcd_d:g} psi")
    if rcd_s is not None:
        r, at = over(lambda r: r["sbp_static"] > rcd_s)
        if r:
            flag("error", f"{at}: connection SBP {r['sbp_static']:,.0f} psi exceeds the RCD static rating {rcd_s:g} "
                 "psi: weight up the mud")
    r, at = over(lambda r: r["v_fixed_ft_min"] < 1.0 and r["v_cbhp_ft_min"] > r["v_fixed_ft_min"])
    if r:
        flag("warning", f"{at}: with the choke held at the static SBP, even the slowest pull swabs the open hole below "
             "pore + margin (the mud's yield stress gives a swab at any speed): the choke MUST compensate while the "
             "pipe moves, or the SBP at rest must be raised")
    r, at = over(lambda r: not r["strip_ok"])
    if r:
        slow = min((x for x in rows if not x["strip_ok"]), key=lambda x: x["v_cbhp_ft_min"])
        flag("error", f"{at}: stripping at {v_avg:g} ft/min fails (deepest: SBP {r['sbp_strip']:,.0f} psi, limit at "
             f"{r['strip_governing_md']:,.0f} ft): strip at or below {slow['v_cbhp_ft_min']:.1f} ft/min there")
    if bot["sbp_static"] - bot["sbp_circ"] > 0 and rcd_s is not None and bot["sbp_static"] > 0.8 * rcd_s:
        flag("warning", f"connection SBP on bottom {bot['sbp_static']:,.0f} psi is within 20% of the RCD static rating")
    if gel_start is not None and not gel_start["ok"]:
        flag("error", f"breaking circulation after a {gel_start['t_min']:g}-min connection: the gel "
             f"({gel_start['gel_ctrl_psi']:,.0f} psi at the control point) takes {gel_start['worst_md']:,.0f} ft past "
             "the fracture limit even with the SBP backed off")
    elif gel_start is not None and gel_start["frac_margin_uncompensated_psi"] < 0.0:
        flag("warning", f"breaking circulation after a connection with the SBP still at its static value crosses the "
             f"fracture limit: back the SBP off to {gel_start['sbp_start']:,.0f} psi before the pumps start")
    if cap is not None and not cap["ok"]:
        flag("error", f"heavy cap: {cap['reason']}; " + "; ".join(f"{k} fill: {v['reason']}" for k, v in
                                                                 cap["fills"].items() if v.get("reason")))
    return {"target_emw": target, "p_target_psia": p_t, "control_md": ctrl_md, "control_tvd": ctvd,
            "control_pore_emw": pore_c, "control_frac_emw": frac_c, "rows": rows, "connection": steps,
            "gel_start": gel_start, "cap": cap, "mud_range": mud_rng, "strip_speed_ft_min": v_avg,
            "pump_rate_gpm": mpd.pump_rate, "min_sbp": mpd.min_sbp, "rcd_static": rcd_s, "rcd_dynamic": rcd_d,
            "flags": flags, "warnings": warns, "mud": ctx.hb, "spot_md": spot, "peak_factor": tr.peak_factor}


def ctx_constant(drilling, well) -> bool:
    from wellsim.core.hydraulics.mud_pvt import mud_state

    return mud_state(drilling, well).mode == "constant"
