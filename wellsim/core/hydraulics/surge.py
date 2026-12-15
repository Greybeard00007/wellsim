"""Steady-state swab / surge, the trip schedule and the pump-out decision (D3).

Model (COMPUTED from continuity, plus the D2 gradients):

- The mud is incompressible, the pipe rigid, the flow steady at the instantaneous pipe speed.
  Pipe velocity V_p is + UP (pulling, swab) and - down (running in, surge). Pump rate Q_p goes
  down the bore.
- Closed end (float in the string, or the pumps on): across any level z the annulus carries
  Q_ann(z) = Q_p - V_p A_od(z), A_od the local outside area (body or tool joint).
- Open end, pumps off: the bore carries Q_rel (relative to the pipe) and the annulus
  Q_ann(z) = -V_p A_od(z) - Q_rel. Q_rel is fixed by equal pressure at the bit through both
  paths (both open to atmosphere at surface): sum of annulus friction = sum of bore friction
  plus the bit-nozzle loss rho q^2 / (12031 TFA^2) (gpm, ppg; MEMORY, the form rw-1 uses).
- Pressure at depth z in the annulus: p(z) = p_surface + rho TVD(z) x 0.052/7.4805 (0.052 basis) + sum of G L / 144
  over the annulus above z. Below the bit there is no string and no flow: hydrostatic from the
  bit. Each string component's body and tool-joint lengths are taken in proportion (tool-joint
  length / joint length) over every interval, which is the same pressure drop as alternating
  segments.
- Limits: over the WHOLE open hole (shoe to TD), p(z) >= p_pore(z) + swab margin (pulling) and
  p(z) <= p_frac(z) - surge margin (running or pumping). EMW is gauge: p = p_atm + 0.052 EMW
  TVD (the rig-standard constant EMWs are defined with; core/units.py). The window is linear in TVD between stations; outside the
  stations it is held at the end value and warned.
- The trip schedule finds, at each bit depth, the largest PEAK pipe speed that keeps every
  open-hole point inside its limit (the margin is monotone in speed; bisection to 0.5%), and
  divides by the peak factor for the average speed. If the average pulling speed falls below
  the practical speed the schedule says PUMP OUT, and gives the pump-rate window at the
  practical speed: the lowest rate that holds the swab margin while pulling, and the highest
  that keeps the ECD below fracture with the pipe stopped (the worst case for ECD).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

from wellsim.core.hydraulics import flow
from wellsim.core.hydraulics.rheology import HerschelBulkley, fit_api, fit_least_squares
from wellsim.core.numerics import brent
from wellsim.core.constants import MUD_PSI_FT_PER_LBM_FT3, PSI_PER_PPG_FT
from wellsim.core.constants import GPM_PER_FT3S, LBM_PER_FT3_PER_PPG as LBM_FT3_PER_PPG, P_ATM

__all__ = ["Interval", "Geometry", "build_geometry", "mud_model", "profile", "max_speed", "schedule",
           "PSI_PER_PPG_FT", "GPM_PER_FT3S"]

V_MAX = 20.0  # ft/s peak pipe speed searched (1,200 ft/min)


def mud_model(mud) -> HerschelBulkley:
    if mud.fann is not None:
        readings = {int(k): float(v) for k, v in mud.fann.items()}
        return fit_api(readings) if mud.fit == "api" else fit_least_squares(readings)
    return HerschelBulkley.bingham(mud.pv, mud.yp)


@dataclass(frozen=True)
class Interval:
    top: float  # ft MD
    bottom: float
    d_hole: float  # in
    od: float  # body od, in
    id: float  # bore, in
    tj_od: float  # in (= od when no tool joint)
    tj_frac: float  # tool-joint fraction of the length
    ecc: float = 0.0  # D4b eccentricity of the pipe in this interval

    @property
    def length(self) -> float:
        return self.bottom - self.top


@dataclass
class Geometry:
    bit_md: float
    intervals: list[Interval]  # annulus intervals from surface to the bit
    open_hole_top: float  # ft MD, the shoe
    td: float
    warnings: list[str] = field(default_factory=list)


def build_geometry(well, drilling, bit_md: float) -> Geometry:
    """The string hung from surface with the bit at ``bit_md``, cut against the hole sections."""
    comps = []
    z = bit_md
    for c in drilling.string:
        length = c.length if c.length is not None else z
        top = max(z - length, 0.0)
        frac = (c.tool_joint_length / c.joint_length) if c.tool_joint_od else 0.0
        ecc = c.eccentricity if c.eccentricity is not None else getattr(drilling, "eccentricity", 0.0)
        comps.append((top, z, c.od, c.id, c.tool_joint_od or c.od, frac, ecc))
        z = top
        if z <= 0.0:
            break
    warnings = []
    if z > 1e-6:
        warnings.append(f"the drillstring is {bit_md - z:,.0f} ft long but the bit is at {bit_md:,.0f} ft: the top "
                        f"{z:,.0f} ft is treated as having no pipe; give the top component no length to fill to surface")
    cuts = sorted({0.0, bit_md} | {h.top_md for h in well.hole} | {h.bottom_md for h in well.hole}
                  | {c[0] for c in comps} | {c[1] for c in comps})
    cuts = [x for x in cuts if 0.0 <= x <= bit_md]
    out = []
    for a, b in zip(cuts, cuts[1:]):
        if b - a < 1e-6:
            continue
        mid = 0.5 * (a + b)
        hole = next(h for h in well.hole if h.top_md - 1e-9 <= mid <= h.bottom_md + 1e-9)
        comp = next((c for c in comps if c[0] - 1e-9 <= mid <= c[1] + 1e-9), None)
        if comp is None:
            continue
        if comp[4] >= hole.flow_id:
            raise ValueError(f"tool joint / pipe OD {comp[4]} in does not fit hole ID {hole.id} in at {mid:,.0f} ft")
        out.append(Interval(a, b, hole.flow_id, comp[2], comp[3], comp[4], comp[5], comp[6]))
    shoe = well.shoe_md or 0.0
    return Geometry(bit_md, out, shoe, well.total_depth_md, warnings)


def _a_od(d_in: float) -> float:
    return math.pi * (d_in / 12.0) ** 2 / 4.0


def _ann_g(hb, rho, q, vp, d_hole, od, rpm, stats, ecc=0.0):
    """Annulus gradient. Laminar flow gets the eccentric strip solution (D4b) and, with the pipe
    turning, the concentric helical ratio G_rot / G_still on top (multiplicative, stated: the
    coupled eccentric-rotating problem is not solved). Turbulent and transitional flow keep the
    concentric non-rotating value, counted in ``stats``."""
    fs = flow.annulus(hb, rho, q, vp, d_hole, od)
    if rpm <= 0.0 and ecc <= 0.0:
        return fs.g
    if fs.regime != "laminar":
        if rpm > 0.0:
            stats["turbulent_no_rotation"] = stats.get("turbulent_no_rotation", 0) + 1
        if ecc > 0.0:
            stats["turbulent_concentric"] = stats.get("turbulent_concentric", 0) + 1
        return fs.g
    g = fs.g
    if ecc > 0.0:
        from wellsim.core.hydraulics.eccentric import eccentric_gradient

        g = eccentric_gradient(hb, q, vp, d_hole, od, ecc)
        stats["eccentric"] = stats.get("eccentric", 0) + 1
    if rpm > 0.0:
        from wellsim.core.hydraulics.helical import slot_gradient_helical

        do, di = d_hole / 12.0, od / 12.0
        h = 0.5 * (do - di)
        w = 0.5 * math.pi * (do + di)
        r = slot_gradient_helical(hb, q / w, vp, rpm * 2.0 * math.pi / 60.0 * di / 2.0, h)
        if r["g_no_rotation"] != 0.0:
            g *= r["g"] / r["g_no_rotation"]
        stats["plug_broken"] = stats.get("plug_broken", 0) + int(r["plug_broken"])
        stats["n"] = stats.get("n", 0) + 1
    return g


def _ann_friction_psi(hb, rho, geom: Geometry, vp: float, q_of_area, rpm: float = 0.0,
                      stats: dict | None = None, props: list | None = None) -> list[float]:
    """Frictional psi of each interval, q_of_area(A_od) -> annulus ft3/s. ``props`` (Q2) gives each
    interval its own (rheology, density) at its downhole state; None uses ``hb``, ``rho`` throughout."""
    stats = stats if stats is not None else {}
    out = []
    for i, iv in enumerate(geom.intervals):
        if props is not None:
            hb, rho = props[i]
        g_body = _ann_g(hb, rho, q_of_area(_a_od(iv.od)), vp, iv.d_hole, iv.od, rpm, stats, iv.ecc)
        if iv.tj_frac > 0.0:
            g_tj = _ann_g(hb, rho, q_of_area(_a_od(iv.tj_od)), vp, iv.d_hole, iv.tj_od, rpm, stats, iv.ecc)
            g = (1.0 - iv.tj_frac) * g_body + iv.tj_frac * g_tj
        else:
            g = g_body
        out.append(g * iv.length / 144.0)
    return out


def _bore_friction_psi(hb, rho, geom: Geometry, q_rel: float, props: list | None = None) -> float:
    if props is None:
        return sum(flow.pipe(hb, rho, q_rel, iv.id).g * iv.length / 144.0 for iv in geom.intervals)
    return sum(flow.pipe(pr[0], pr[1], q_rel, iv.id).g * iv.length / 144.0 for iv, pr in zip(geom.intervals, props))


def _nozzle_psi(rho_ppg: float, q_ft3s: float, tfa: float | None) -> float:
    if not tfa:
        return 0.0
    q_gpm = q_ft3s * GPM_PER_FT3S
    return math.copysign(rho_ppg * q_gpm * q_gpm / (12031.0 * tfa * tfa), q_ft3s)


@dataclass
class Profile:
    bit_md: float
    vp: float  # ft/s
    q_pump: float  # ft3/s
    open_end: bool
    q_rel: float | None
    points: list[dict[str, Any]]  # md, tvd, p_psia, emw, pore_emw, frac_emw, swab_margin_psi, surge_margin_psi
    friction_psi: float  # total annulus friction above the bit (+ raises bottomhole pressure)

    @property
    def min_swab_margin(self) -> float:
        return min(p["swab_margin_psi"] for p in self.points)

    @property
    def min_surge_margin(self) -> float:
        return min(p["surge_margin_psi"] for p in self.points)

    def governing(self, kind: str) -> dict[str, Any]:
        key = "swab_margin_psi" if kind == "swab" else "surge_margin_psi"
        return min(self.points, key=lambda p: p[key])


def _window(drilling, tvd: float, warns: list[str]) -> tuple[float, float]:
    w = drilling.window
    if tvd <= w[0].tvd:
        if tvd < w[0].tvd - 1.0 and len(w) > 1:
            msg = f"the pressure window starts at {w[0].tvd:,.0f} ft TVD; shallower points use its first value"
            if msg not in warns:
                warns.append(msg)
        return w[0].pore_emw, w[0].frac_emw
    if tvd >= w[-1].tvd:
        if tvd > w[-1].tvd + 1.0:
            msg = f"the pressure window ends at {w[-1].tvd:,.0f} ft TVD; deeper points use its last value"
            if msg not in warns:
                warns.append(msg)
        return w[-1].pore_emw, w[-1].frac_emw
    for a, b in zip(w, w[1:]):
        if a.tvd <= tvd <= b.tvd:
            t = (tvd - a.tvd) / (b.tvd - a.tvd)
            return a.pore_emw + t * (b.pore_emw - a.pore_emw), a.frac_emw + t * (b.frac_emw - a.frac_emw)
    return w[-1].pore_emw, w[-1].frac_emw


def check_points(well, drilling) -> list[float]:
    """MD of every open-hole point checked: the shoe, the window stations in the open hole, TD."""
    shoe = well.shoe_md or 0.0
    td = well.total_depth_md
    pts = {shoe, td}
    # window stations converted to MD by bisection on the survey
    for wp in drilling.window:
        lo, hi = 0.0, td
        if well.md_to_tvd(td) < wp.tvd:
            continue
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if well.md_to_tvd(mid) < wp.tvd:
                lo = mid
            else:
                hi = mid
        md = 0.5 * (lo + hi)
        if shoe <= md <= td:
            pts.add(md)
    return sorted(pts)


def interval_props(well, drilling, geom: Geometry) -> list | None:
    """Q2: each annulus interval's (rheology, density) at its own static downhole state; None when the
    mud is constant (the caller then uses the surface values). Friction feeds back on density by well
    under 0.1% and is not iterated."""
    from wellsim.core.hydraulics.mud_pvt import mud_state

    ms = mud_state(drilling, well)
    if ms.constant:
        return None
    out = []
    for iv in geom.intervals:
        tvd_mid = well.md_to_tvd(0.5 * (iv.top + iv.bottom))
        t_mid = ms.temperature(tvd_mid)
        out.append((ms.rheology(t_mid), ms.density(ms.static_pressure(tvd_mid, drilling.trip.surface_pressure), t_mid)))
    return out


def profile(well, drilling, hb: HerschelBulkley, geom: Geometry, vp: float, q_pump: float = 0.0,
            points_md: list[float] | None = None, warns: list[str] | None = None, *, rpm: float = 0.0,
            cuttings: tuple[float, float] | None = None, ecd_add_ppg: float = 0.0,
            stats: dict | None = None) -> Profile:
    """Annulus pressures at the open-hole check points for pipe speed ``vp`` (ft/s, + up), pump
    rate ``q_pump`` (ft3/s), rotation ``rpm`` (D4), a cuttings load ``cuttings`` = (rho_c - rho_m in
    lbm/ft3, volume fraction) over the annulus above the bit, and ``ecd_add_ppg`` (a measured rotation
    ECD increase, applied as EMW over TVD)."""
    warns = warns if warns is not None else []
    stats = stats if stats is not None else {}
    rho_ppg = drilling.mud.density
    rho = rho_ppg * LBM_FT3_PER_PPG
    tr = drilling.trip
    open_end = (not drilling.bit.float_valve) and q_pump == 0.0
    q_rel = None
    from wellsim.core.hydraulics.mud_pvt import mud_state

    ms = mud_state(drilling, well)
    props = interval_props(well, drilling, geom)
    if props is not None:
        for w_ in ms.warnings:
            if w_ not in warns:
                warns.append(w_)
    if not geom.intervals:
        fr = []
    elif open_end and vp != 0.0:
        def resid(qr):
            ann = sum(_ann_friction_psi(hb, rho, geom, vp, lambda a: -vp * a - qr, props=props))
            return ann - _bore_friction_psi(hb, rho, geom, qr, props) - _nozzle_psi(rho_ppg, qr, drilling.bit.tfa)

        scale = abs(vp) * _a_od(max(iv.tj_od for iv in geom.intervals)) + 1e-6
        lo, hi = -4.0 * scale, 4.0 * scale
        flo, fhi = resid(lo), resid(hi)
        k = 0
        while flo * fhi > 0.0 and k < 30:
            lo, hi = 2.0 * lo, 2.0 * hi
            flo, fhi = resid(lo), resid(hi)
            k += 1
        q_rel = brent(resid, lo, hi, fa=flo, fb=fhi, xtol=1e-9 * scale, rtol=1e-8)
        fr = _ann_friction_psi(hb, rho, geom, vp, lambda a: -vp * a - q_rel, rpm, stats, props)
    else:
        fr = _ann_friction_psi(hb, rho, geom, vp, lambda a: q_pump - vp * a, rpm, stats, props)
    # cumulative friction at each interval bottom
    cum, acc = [], 0.0
    for iv, f in zip(geom.intervals, fr):
        acc += f
        cum.append((iv.bottom, acc))
    total = acc

    def friction_above(md):
        if md >= geom.bit_md:
            return total
        out = 0.0
        for iv, f in zip(geom.intervals, fr):
            if iv.bottom <= md:
                out += f
            elif iv.top < md:
                out += f * (md - iv.top) / iv.length
        return out

    pts = []
    for md in (points_md if points_md is not None else check_points(well, drilling)):
        tvd = well.md_to_tvd(md)
        if props is None:
            p = tr.surface_pressure + rho * tvd * MUD_PSI_FT_PER_LBM_FT3 + friction_above(min(md, geom.bit_md))
        else:
            p = ms.static_pressure(tvd, tr.surface_pressure) + friction_above(min(md, geom.bit_md))
        if cuttings is not None and cuttings[1] > 0.0:
            p += cuttings[0] * cuttings[1] * min(tvd, well.md_to_tvd(geom.bit_md)) * MUD_PSI_FT_PER_LBM_FT3
        if ecd_add_ppg:
            p += PSI_PER_PPG_FT * ecd_add_ppg * tvd
        pore, frac = _window(drilling, tvd, warns)
        p_pore = P_ATM + PSI_PER_PPG_FT * pore * tvd
        p_frac = P_ATM + PSI_PER_PPG_FT * frac * tvd
        emw = (p - P_ATM) / (PSI_PER_PPG_FT * tvd) if tvd > 0 else math.nan
        pts.append({"md": md, "tvd": tvd, "p_psia": p, "emw": emw, "pore_emw": pore, "frac_emw": frac,
                    "swab_margin_psi": p - p_pore - PSI_PER_PPG_FT * tr.swab_margin * tvd,
                    "surge_margin_psi": p_frac - PSI_PER_PPG_FT * tr.surge_margin * tvd - p})
    return Profile(geom.bit_md, vp, q_pump, open_end, q_rel, pts, total)


def max_speed(well, drilling, hb, geom, direction: str, q_pump: float = 0.0, pts=None, warns=None,
              rel_tol: float = 0.005) -> dict[str, Any]:
    """Largest PEAK speed (ft/s) pulling ('pull', swab limit) or running ('run', surge limit)."""
    sign = 1.0 if direction == "pull" else -1.0
    key = "min_swab_margin" if direction == "pull" else "min_surge_margin"

    def margin(v):
        return getattr(profile(well, drilling, hb, geom, sign * v, q_pump, pts, warns), key)

    m0 = margin(0.0)
    if m0 < 0.0:
        return {"v_peak": 0.0, "limited_at_rest": True, "margin_at_rest_psi": m0}
    if margin(V_MAX) >= 0.0:
        return {"v_peak": V_MAX, "limited_at_rest": False, "capped": True}
    lo, hi = 0.0, V_MAX
    while hi - lo > rel_tol * max(lo, 1e-3):
        mid = 0.5 * (lo + hi)
        if margin(mid) >= 0.0:
            lo = mid
        else:
            hi = mid
    return {"v_peak": lo, "limited_at_rest": False, "capped": False}


def _pump_window(well, drilling, hb, geom, v_pull_peak: float, pts, warns) -> dict[str, Any]:
    """Lowest pump rate that holds the swab margin while pulling at v_pull_peak; highest that keeps
    the ECD inside the surge margin with the pipe stopped."""
    q_max_avail = drilling.trip.max_pump_rate / GPM_PER_FT3S

    def swab(q):
        return profile(well, drilling, hb, geom, v_pull_peak, q, pts, warns).min_swab_margin

    def ecd(q):
        return profile(well, drilling, hb, geom, 0.0, q, pts, warns).min_surge_margin

    q_min = None
    if swab(0.0) >= 0.0:
        q_min = 0.0
    elif swab(q_max_avail) >= 0.0:
        q_min = brent(swab, 0.0, q_max_avail, xtol=1e-4, rtol=1e-4)
    q_hi = None
    if ecd(0.0) >= 0.0:
        q_hi = q_max_avail if ecd(q_max_avail) >= 0.0 else brent(ecd, 0.0, q_max_avail, xtol=1e-4, rtol=1e-4)
    return {"q_min_gpm": None if q_min is None else q_min * GPM_PER_FT3S,
            "q_max_gpm": None if q_hi is None else q_hi * GPM_PER_FT3S,
            "feasible": q_min is not None and q_hi is not None and q_min <= q_hi}


def eccentricity_notes(drilling) -> list[str]:
    e = getattr(drilling, "eccentricity", 0.0)
    out = []
    if "eccentricity" not in drilling.model_fields_set:
        out.append("drilling.eccentricity not given: the annulus is CONCENTRIC, the highest-friction case (an off-centre "
                   "string swabs, surges and adds ECD less); a deviated well's pipe lies on the low side")
    else:
        out.append(f"eccentricity {e:g} applied to every component without its own value, laminar flow only "
                   "(narrow-gap strip solution); turbulent intervals keep the concentric value")
    return out


def schedule(well, drilling) -> dict[str, Any]:
    """The trip schedule from TD to the shoe (and above, to surface) at the station interval."""
    hb = mud_model(drilling.mud)
    tr = drilling.trip
    warns: list[str] = []
    if "peak_factor" not in tr.model_fields_set:
        warns.append(f"peak-to-average pipe speed factor defaulted to {tr.peak_factor:g}")
    for name in ("swab_margin", "surge_margin", "practical_pull_speed"):
        if name not in tr.model_fields_set:
            warns.append(f"trip.{name} defaulted to {getattr(tr, name):g}")
    warns.append("steady-state swab/surge: incompressible mud, rigid pipe, no inertia or gel-breaking pressure")
    warns.extend(eccentricity_notes(drilling))
    pts_md = check_points(well, drilling)
    td = well.total_depth_md
    shoe = well.shoe_md or 0.0
    depths = sorted({td, shoe} | {td - i * tr.station_interval for i in range(int(td // tr.station_interval) + 1)})
    depths = [d for d in depths if d > 0.0][::-1]
    rows = []
    for d in depths:
        geom = build_geometry(well, drilling, d)
        for w in geom.warnings:
            if w not in warns:
                warns.append(w)
        pull = max_speed(well, drilling, hb, geom, "pull", 0.0, pts_md, warns)
        run = max_speed(well, drilling, hb, geom, "run", 0.0, pts_md, warns)
        vpa = pull["v_peak"] / tr.peak_factor * 60.0
        vra = run["v_peak"] / tr.peak_factor * 60.0
        row = {
            "bit_md": d, "bit_tvd": well.md_to_tvd(d),
            "pull_avg_ft_min": vpa, "run_avg_ft_min": vra,
            "pull_s_per_stand": (tr.stand_length / (vpa / 60.0)) if vpa > 0 else math.inf,
            "run_s_per_stand": (tr.stand_length / (vra / 60.0)) if vra > 0 else math.inf,
            "static_underbalanced": pull.get("limited_at_rest", False),
            "static_over_frac": run.get("limited_at_rest", False),
            "pull_capped": pull.get("capped", False), "run_capped": run.get("capped", False),
        }
        static = profile(well, drilling, hb, geom, 0.0, 0.0, pts_md, warns)
        row["static_bhp_emw"] = static.points[-1]["emw"]
        pump_out = vpa < tr.practical_pull_speed and not row["static_underbalanced"]
        row["pump_out"] = pump_out or row["static_underbalanced"]
        if row["pump_out"]:
            win = _pump_window(well, drilling, hb, geom, tr.practical_pull_speed / 60.0 * tr.peak_factor, pts_md, warns)
            row.update(win)
        else:
            row.update({"q_min_gpm": None, "q_max_gpm": None, "feasible": None})
        gov = profile(well, drilling, hb, geom, pull["v_peak"], 0.0, pts_md, warns).governing("swab")
        row["swab_governing_md"] = gov["md"]
        rows.append(row)
    return {"rows": rows, "mud": hb, "warnings": warns, "check_points_md": pts_md,
            "peak_factor": tr.peak_factor, "stand_length": tr.stand_length}
