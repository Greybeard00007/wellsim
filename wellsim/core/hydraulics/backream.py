"""Backreaming: what pumping, rotating and pulling at once does downhole (D4).

At each bit depth of the trip stations, four states of the same well:

    static          pumps off, pipe still                        (the mud column)
    pump out        pumps at the backream rate, pulling, no rotation
    backream        pumps, pulling and rotating, cuttings load C in the annulus
    backream, held  pumps and rotation with the pipe STOPPED (the ECD peak between stands)

each with the lowest margin to pore pressure plus the swab margin and the lowest margin to
fracture less the surge margin over the whole open hole, and the EMW at the shoe and at TD.
Plus the cuttings check: annular velocity, slip velocity and transport ratio in every interval
above the bit, and the ECD at 1, 3 and 5% cuttings so the effect of the one input nothing here
predicts is visible.

Limits of the model, all on the result: concentric rotation physics (lowers friction; the
field ECD usually rises, so a measured increase can be added); no cuttings-bed model (invalid
above about 30 degrees inclination); steady state; spheres for cuttings.
"""

from __future__ import annotations

import math
from typing import Any

from wellsim.core.hydraulics import cuttings as C
from wellsim.core.hydraulics import flow, surge

__all__ = ["analyse", "TRANSPORT_RATIO_FLAG"]

TRANSPORT_RATIO_FLAG = 0.5  # MEMORY: a common minimum for adequate near-vertical hole cleaning
LBM_FT3_PER_PPG = surge.LBM_FT3_PER_PPG
RHO_WATER = 62.37


def _max_inclination_deg(well, top_md: float, bottom_md: float) -> float:
    if well.survey is None:
        return 0.0
    worst = 0.0
    for a, b in zip(well.survey, well.survey[1:]):
        if b.md <= top_md or a.md >= bottom_md:
            continue
        dmd, dtvd = b.md - a.md, b.tvd - a.tvd
        worst = max(worst, math.degrees(math.acos(max(-1.0, min(1.0, dtvd / dmd)))))
    return worst


def _summ(p: surge.Profile, well) -> dict[str, Any]:
    shoe_md = well.shoe_md
    pts = p.points
    shoe = min(pts, key=lambda q: abs(q["md"] - shoe_md)) if shoe_md else pts[0]
    deepest = max(pts, key=lambda q: q["md"])
    return {"swab_margin_psi": p.min_swab_margin, "frac_margin_psi": p.min_surge_margin,
            "emw_shoe": shoe["emw"], "emw_td": deepest["emw"], "friction_psi": p.friction_psi}


def _transport(hb, rho_m, geom, q_pump, vp, slip) -> dict[str, Any]:
    worst = None
    rows = []
    for iv in geom.intervals:
        for od, frac in ((iv.od, 1.0 - iv.tj_frac), (iv.tj_od, iv.tj_frac)):
            if frac <= 0.0:
                continue
            a_ann = math.pi * ((iv.d_hole / 12.0) ** 2 - (od / 12.0) ** 2) / 4.0
            q_ann = q_pump - vp * math.pi * (od / 12.0) ** 2 / 4.0
            va = q_ann / a_ann
            rt = 1.0 - slip / va if va > 0.0 else -math.inf
            r = {"top_md": iv.top, "bottom_md": iv.bottom, "d_hole": iv.d_hole, "od": od, "va_ft_min": va * 60.0,
                 "slip_ft_min": slip * 60.0, "transport_ratio": rt}
            rows.append(r)
            if worst is None or rt < worst["transport_ratio"]:
                worst = r
    return {"worst": worst, "intervals": rows}


def analyse(well, drilling) -> dict[str, Any]:
    bk = drilling.backream
    if bk is None:
        raise ValueError("the drilling block has no backream settings")
    hb = surge.mud_model(drilling.mud)
    tr = drilling.trip
    warns: list[str] = []
    for name in ("cuttings_diameter", "cuttings_sg"):
        if name not in bk.model_fields_set:
            warns.append(f"backream.{name} defaulted to {getattr(bk, name):g}")
    if "cuttings_concentration" not in bk.model_fields_set:
        warns.append("backream.cuttings_concentration not given: the headline ECD carries NO cuttings load; see the "
                     "1, 3 and 5% rows")
    if bk.rotation_ecd_increase is None:
        warns.append("rotation is modelled in a CONCENTRIC annulus, where it lowers friction for this mud; field ECD "
                     "usually rises with rotation (eccentricity, whirl, cuttings). Enter a measured "
                     "backream.rotation_ecd_increase to carry it")
    else:
        warns.append(f"a measured rotation ECD increase of {bk.rotation_ecd_increase:g} ppg is added to the "
                     "backreaming states")
    warns.extend(surge.eccentricity_notes(drilling))
    incl = _max_inclination_deg(well, well.shoe_md or 0.0, well.total_depth_md)
    if incl > 30.0:
        warns.append(f"open hole reaches {incl:.0f} degrees inclination: cuttings beds form above about 30 degrees and "
                     "the slip / transport-ratio check here does not apply")
    rho_m = drilling.mud.density * LBM_FT3_PER_PPG
    rho_c = bk.cuttings_sg * RHO_WATER
    slip = C.slip_velocity(hb, rho_m, rho_c, bk.cuttings_diameter)
    y_susp = C.suspension_number(hb, rho_m, rho_c, bk.cuttings_diameter)
    q = bk.pump_rate / surge.GPM_PER_FT3S
    v_peak = bk.pull_speed / 60.0 * tr.peak_factor
    drho = rho_c - rho_m
    pts_md = surge.check_points(well, drilling)
    td = well.total_depth_md
    shoe = well.shoe_md or 0.0
    depths = sorted({td, shoe} | {td - i * tr.station_interval for i in range(int(td // tr.station_interval) + 1)})
    depths = [d for d in depths if d >= shoe and d > 0.0][::-1]
    rows = []
    stats: dict[str, int] = {}
    for d in depths:
        geom = surge.build_geometry(well, drilling, d)
        st = _summ(surge.profile(well, drilling, hb, geom, 0.0, 0.0, pts_md, warns), well)
        po = _summ(surge.profile(well, drilling, hb, geom, v_peak, q, pts_md, warns), well)
        add = bk.rotation_ecd_increase or 0.0
        bkr = _summ(surge.profile(well, drilling, hb, geom, v_peak, q, pts_md, warns, rpm=bk.rpm,
                                  cuttings=(drho, bk.cuttings_concentration), ecd_add_ppg=add, stats=stats), well)
        held = _summ(surge.profile(well, drilling, hb, geom, 0.0, q, pts_md, warns, rpm=bk.rpm,
                                   cuttings=(drho, bk.cuttings_concentration), ecd_add_ppg=add, stats=stats), well)
        sens = {}
        for c in (0.01, 0.03, 0.05):
            sens[c] = _summ(surge.profile(well, drilling, hb, geom, 0.0, q, pts_md, warns, rpm=bk.rpm,
                                          cuttings=(drho, c), ecd_add_ppg=add, stats=stats), well)
        tp = _transport(hb, rho_m, geom, q, v_peak, slip.v_slip)
        rows.append({
            "bit_md": d, "static": st, "pump_out": po, "backream": bkr, "backream_held": held,
            "cuttings_sensitivity": sens, "transport": tp,
            "rotation_effect_psi": bkr["friction_psi"] - po["friction_psi"],
            "ok_swab": bkr["swab_margin_psi"] >= 0.0,
            "ok_frac": held["frac_margin_psi"] >= 0.0 and bkr["frac_margin_psi"] >= 0.0,
            "poor_cleaning": tp["worst"] is not None and tp["worst"]["transport_ratio"] < TRANSPORT_RATIO_FLAG,
        })
    if stats.get("eccentric") and stats.get("n"):
        warns.append("with the pipe both eccentric and rotating, the eccentric gradient is scaled by the concentric "
                     "rotation ratio: the coupled eccentric-rotating flow is not solved")
    if stats.get("turbulent_no_rotation"):
        warns.append(f"{stats['turbulent_no_rotation']} annulus evaluations were not laminar: rotation was not "
                     "applied there (the concentric helical solution is laminar only)")
    warns.append("cuttings are spheres in the slip calculation (conservative: chips settle slower); the yield stress "
                 "is not credited with suspending them while the mud flows")
    return {"rows": rows, "mud": hb, "slip": slip, "suspension_y": y_susp, "suspension_threshold": C.BERIS_Y,
            "settings": bk, "warnings": warns, "max_inclination_deg": incl, "v_peak_ft_s": v_peak}
