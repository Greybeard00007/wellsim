"""Q5: gel breaking. The pressure peak when gelled mud is first moved: a pump start (breaking
circulation) or the first movement of the pipe after it has stood in the slips.

Model (COMPUTED from a force balance; the gel growth law is an interpolation, stated):

- Gel strength tau_g(t) from the API readings (10 s, 10 min and optionally 30 min), LINEAR IN
  ln(t) between readings. Before 10 s the 10-s value is held (an upper bound there). Beyond the last
  reading the last pair's log-slope is continued and the result says it was extrapolated (gels keep
  building; holding the last value would understate them). Readings are surface readings:
  temperature and pressure effects on the gels are not modelled, and say so.
- To start gelled mud moving through a length L of annulus the pressure difference must carry the
  gel stress on both walls: dp A = tau_g (pi D_h + pi D_p) L, so dp = 4 tau_g L / (D_h - D_p). In
  oilfield units (tau lbf/100 ft2, L ft, D in) dp = tau_g L / (300 (D_h - D_p)) psi; the pipe bore is
  the same with D_h - D_p -> D. Tool joints are taken in proportion over each interval, as in the
  steady model. In an eccentric annulus (the D4b narrow-gap strips) the widest strip, gap
  (1 + e)(D_h - D_p)/2, yields first, so the breaking gradient is the concentric one / (1 + e).
- Pressure at an open-hole point z: the static column (Q2 density) plus the gel loss of the annulus
  ABOVE z (shallower than the bit; below the bit there is no string and the whole annulus counts).
  * Pump start: + the annulus above z. The standpipe pressure to break circulation is the bore plus
    the whole annulus (gauge, the two columns balance).
  * Pipe start, closed end (float, pumps off): running in + the annulus above z (surge), pulling
    - the annulus above z (swab).
  * Pipe start, open end: the mud can also move through the bore, so the bit sees at most the
    smaller of the two paths; at z the excess is bounded by min(annulus above z, bore) (the gelled
    annulus can hold any pressure difference up to its strength, so the bound is what is checked).
- Limits as the trip schedule: fracture less the surge margin, pore plus the swab margin, at every
  open-hole check point. Every excess is tau_g times a geometric coefficient, so the largest gel the
  hole can take is min over the points of (static margin / coefficient), and the longest static time
  is the gel law inverted at it: exact, no search.
- Rigid column: with a compressible mud the gel breaks progressively behind a pressure wave that
  runs to surface in a few seconds (about 4,500 ft/s); the full value above is reached once the wave
  gets there, so it is the peak of a sustained start, and only a movement stopped sooner sees less.
  The water-hammer and acceleration terms of the start are the transient model's (Q3), not added.
- Not modelled: gel growth downhole at temperature and pressure, thixotropic breakdown time, and the
  float opening pressure.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any
from collections.abc import Callable

from wellsim.core.hydraulics import surge
from wellsim.core.hydraulics.mud_pvt import mud_state

__all__ = ["GelCurve", "gel_curve", "Coefficients", "coefficients", "start_check", "analysis", "T_10S", "T_CAP"]

T_10S = 10.0 / 60.0  # minutes
T_CAP = 7.0 * 24 * 60.0  # minutes: longest static time reported as a number (one week)


@dataclass(frozen=True)
class GelCurve:
    """tau_g(t), lbf/100 ft2 against minutes, linear in ln t between readings."""
    times: tuple[float, ...]
    gels: tuple[float, ...]

    def at(self, t_min: float) -> float:
        t, g = self.times, self.gels
        if t_min <= t[0]:
            return g[0]
        for i in range(len(t) - 1):
            if t_min <= t[i + 1]:
                return g[i] + (g[i + 1] - g[i]) * math.log(t_min / t[i]) / math.log(t[i + 1] / t[i])
        return g[-2] + (g[-1] - g[-2]) * math.log(t_min / t[-2]) / math.log(t[-1] / t[-2])

    def extrapolated(self, t_min: float) -> bool:
        return t_min > self.times[-1] * (1 + 1e-12)

    def time_for(self, tau: float) -> float:
        """Longest static time (minutes) before the gel reaches ``tau``: 0 if even the 10-s gel is at or
        over it, inf if the gel never reaches it (flat beyond the last reading)."""
        t, g = self.times, self.gels
        if tau <= g[0]:
            return 0.0
        for i in range(len(t) - 1):
            if tau <= g[i + 1]:
                if g[i + 1] == g[i]:
                    return t[i + 1]
                return t[i] * math.exp((tau - g[i]) / (g[i + 1] - g[i]) * math.log(t[i + 1] / t[i]))
        if g[-1] == g[-2]:
            return math.inf
        return t[-2] * math.exp((tau - g[-2]) / (g[-1] - g[-2]) * math.log(t[-1] / t[-2]))

    def describe(self) -> str:
        labels = {T_10S: "10 s", 10.0: "10 min", 30.0: "30 min"}
        return ", ".join(f"{labels.get(t, f'{t:g} min')} {g:g}" for t, g in zip(self.times, self.gels)) + \
            " lbf/100 ft2"


def gel_curve(mud) -> GelCurve | None:
    if mud.gel_10s is None:
        return None
    times, gels = [T_10S, 10.0], [mud.gel_10s, mud.gel_10min]
    if mud.gel_30min is not None:
        times.append(30.0)
        gels.append(mud.gel_30min)
    return GelCurve(tuple(times), tuple(gels))


def _ann_coef(iv: surge.Interval, length: float) -> float:
    """psi per (lbf/100 ft2) to break the gel over ``length`` of this annulus interval."""
    body = (1.0 - iv.tj_frac) / (iv.d_hole - iv.od)
    tj = iv.tj_frac / (iv.d_hole - iv.tj_od) if iv.tj_frac > 0.0 else 0.0
    return length * (body + tj) / 300.0 / (1.0 + iv.ecc)


@dataclass
class Coefficients:
    """Geometric gel-breaking coefficients (psi per lbf/100 ft2) for one bit depth."""
    geom: surge.Geometry
    bore: float  # the whole string bore
    annulus: float  # the whole annulus, surface to the bit

    def annulus_above(self, md: float) -> float:
        out = 0.0
        for iv in self.geom.intervals:
            if iv.bottom <= md:
                out += _ann_coef(iv, iv.length)
            elif iv.top < md:
                out += _ann_coef(iv, md - iv.top)
        return out


def coefficients(well, drilling, bit_md: float) -> Coefficients:
    geom = surge.build_geometry(well, drilling, bit_md)
    bore = sum(iv.length / (300.0 * iv.id) for iv in geom.intervals)
    ann = sum(_ann_coef(iv, iv.length) for iv in geom.intervals)
    return Coefficients(geom, bore, ann)


def start_check(well, drilling, bit_md: float, kind: str, t_min: float | None = None,
                curve: GelCurve | None = None, warns: list[str] | None = None,
                points_md: list[float] | None = None, ms=None) -> dict[str, Any]:
    """The gel-breaking peak at bit depth ``bit_md`` for ``kind`` 'pump' (breaking circulation), 'run'
    (first movement down) or 'pull' (first movement up), after the mud has stood ``t_min`` minutes.
    Returns the point table, the governing point, the largest gel and the longest static time the
    open hole takes (``t_max_min``; 0 when even the 10-s gel is too much or the static column already
    fails), and for 'pump' the standpipe pressure to break circulation."""
    if kind not in ("pump", "run", "pull"):
        raise ValueError(f"kind must be 'pump', 'run' or 'pull', not {kind!r}")
    warns = warns if warns is not None else []
    curve = curve or gel_curve(drilling.mud)
    if curve is None:
        raise ValueError("the mud has no gel strengths (mud.gel_10s and mud.gel_10min)")
    co = coefficients(well, drilling, bit_md)
    for w in co.geom.warnings:
        if w not in warns:
            warns.append(w)
    ms = ms if ms is not None else mud_state(drilling, well)
    tr = drilling.trip
    open_end = kind != "pump" and not drilling.bit.float_valve
    sign = -1.0 if kind == "pull" else 1.0
    tau = curve.at(t_min) if t_min is not None else None
    pts = []
    tau_allow = math.inf
    for md in (points_md if points_md is not None else surge.check_points(well, drilling)):
        tvd = well.md_to_tvd(md)
        c = co.annulus_above(min(md, bit_md))
        if open_end:
            c = min(c, co.bore)
        p0 = ms.static_pressure(tvd, tr.surface_pressure)
        pore, frac = surge._window(drilling, tvd, warns)
        if kind == "pull":
            m0 = p0 - (surge.P_ATM + surge.PSI_PER_PPG_FT * (pore + tr.swab_margin) * tvd)
        else:
            m0 = surge.P_ATM + surge.PSI_PER_PPG_FT * (frac - tr.surge_margin) * tvd - p0
        allow = (m0 / c if c > 0.0 else math.inf) if m0 >= 0.0 else -math.inf
        tau_allow = min(tau_allow, allow)
        row = {"md": md, "tvd": tvd, "coef": c, "p_static_psia": p0, "pore_emw": pore, "frac_emw": frac,
               "static_margin_psi": m0, "tau_allow": allow}
        if tau is not None:
            p = p0 + sign * tau * c
            row.update({"p_psia": p, "emw": (p - surge.P_ATM) / (surge.PSI_PER_PPG_FT * tvd) if tvd > 0 else math.nan,
                        "gel_psi": tau * c, "margin_psi": m0 - tau * c})
        pts.append(row)
    static_fails = tau_allow == -math.inf
    t_max = 0.0 if static_fails else curve.time_for(tau_allow)
    if t_max > T_CAP:
        t_max = math.inf  # beyond a week: reported as unlimited, never as an extrapolated number
    gov = min(pts, key=lambda r: r["tau_allow"])
    out = {"bit_md": bit_md, "kind": kind, "open_end": open_end, "t_min": t_min, "tau": tau,
           "extrapolated": tau is not None and curve.extrapolated(t_min), "points": pts,
           "tau_allow": max(tau_allow, 0.0), "t_max_min": t_max, "static_fails": static_fails,
           "governing_md": gov["md"], "coef_annulus": co.annulus, "coef_bore": co.bore}
    if tau is not None:
        worst = min(pts, key=lambda r: r["margin_psi"])
        out.update({"ok": worst["margin_psi"] >= 0.0, "min_margin_psi": worst["margin_psi"],
                    "worst_md": worst["md"], "bit_gel_psi": tau * (min(co.annulus, co.bore) if open_end else co.annulus)})
        if kind == "pump":
            out["spp_psi"] = tau * (co.bore + co.annulus)
    return out


def _stations(well, drilling) -> list[float]:
    tr = drilling.trip
    td, shoe = well.total_depth_md, well.shoe_md or 0.0
    ds = sorted({td, shoe} | {td - i * tr.station_interval for i in range(int(td // tr.station_interval) + 1)})
    return [d for d in ds if d > 0.0][::-1]


def analysis(well, drilling, progress: Callable[[int, int], None] | None = None) -> dict[str, Any]:
    """Gel-breaking checks at every trip-schedule station: the first pull and the first run after the
    slips time, and breaking circulation after the static time, with the longest safe pause for each.
    The 'bottom' entry is the pump start with the bit on bottom, with its full point table."""
    curve = gel_curve(drilling.mud)
    if curve is None:
        raise ValueError("the mud has no gel strengths (mud.gel_10s and mud.gel_10min)")
    g = drilling.gel
    warns: list[str] = []
    if "slips_time" not in g.model_fields_set:
        warns.append(f"gel.slips_time defaulted to {g.slips_time:g} min (pipe in the slips between stands)")
    t_static = g.static_time
    if t_static is None:
        t_static = curve.times[-1]
        warns.append(f"gel.static_time not given: breaking circulation is checked after {t_static:g} min, the "
                     "longest gel reading; give the real static time (trip, logging, repair)")
    hb = surge.mud_model(drilling.mud)
    if curve.gels[0] < hb.tau_y:
        warns.append(f"the 10-s gel ({curve.gels[0]:g}) is below the fitted yield stress ({hb.tau_y:.1f} lbf/100 ft2): "
                     "check the readings; the gel law is used as given")
    for t in (g.slips_time, t_static):
        if curve.extrapolated(t):
            warns.append(f"the gel at {t:g} min is EXTRAPOLATED beyond the {curve.times[-1]:g}-min reading (log-time "
                         f"slope of the last two readings: {curve.at(t):.1f} lbf/100 ft2); measure a longer gel")
    warns.append("gel strengths are surface readings: their growth at downhole temperature and pressure is not "
                 "modelled")
    warns.append("rigid mud column: the gel breaks behind a pressure wave that reaches surface in a few seconds, so "
                 "the full value is the peak of a sustained start; the start's water hammer and acceleration (transient "
                 "model) are not added, nor the float's opening pressure")
    if not drilling.bit.float_valve:
        warns.append("no float: a pipe start can move mud through the bore, so the open-hole excess is bounded by the "
                     "smaller of the annulus and bore gel paths")
    warns.extend(surge.eccentricity_notes(drilling))
    pts_md = surge.check_points(well, drilling)
    ms = mud_state(drilling, well)
    for w in ms.warnings:
        if w not in warns:
            warns.append(w)
    depths = _stations(well, drilling)
    rows = []
    for i, d in enumerate(depths):
        pull = start_check(well, drilling, d, "pull", g.slips_time, curve, warns, pts_md, ms)
        run = start_check(well, drilling, d, "run", g.slips_time, curve, warns, pts_md, ms)
        pump = start_check(well, drilling, d, "pump", t_static, curve, warns, pts_md, ms)
        rows.append({
            "bit_md": d, "bit_tvd": well.md_to_tvd(d),
            "pull_gel_psi": pull["bit_gel_psi"], "pull_margin_psi": pull["min_margin_psi"], "pull_ok": pull["ok"],
            "pull_t_max_min": pull["t_max_min"], "pull_static_fails": pull["static_fails"],
            "run_gel_psi": run["bit_gel_psi"], "run_margin_psi": run["min_margin_psi"], "run_ok": run["ok"],
            "run_t_max_min": run["t_max_min"], "run_static_fails": run["static_fails"],
            "pump_gel_psi": pump["bit_gel_psi"], "pump_margin_psi": pump["min_margin_psi"], "pump_ok": pump["ok"],
            "pump_t_max_min": pump["t_max_min"], "pump_static_fails": pump["static_fails"],
            "spp_psi": pump["spp_psi"], "pump_worst_md": pump["worst_md"],
        })
        if progress:
            progress(i + 1, len(depths))
    bottom = start_check(well, drilling, well.total_depth_md, "pump", t_static, curve, warns, pts_md, ms)
    return {"curve": curve, "slips_time": g.slips_time, "static_time": t_static, "rows": rows, "bottom": bottom,
            "warnings": warns, "mud": hb}
