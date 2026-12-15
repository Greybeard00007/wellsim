"""Procedures built from computed results (D5). Every number in a procedure comes from a result
object; the operational steps are a TEMPLATE written around those numbers and say so, because
the operator's own standards govern the wording of a rig procedure."""

from __future__ import annotations

import datetime as _dt
import io
import math

from wellsim.reports.document import (Bullets, Callout, Document, Image, ImageRow, Para, Section, SignOff, Steps, Table)
from wellsim.reports.figures import schematic_png, window_png
from wellsim.core.solver_black_oil import BLACK_OIL_UNVALIDATED

__all__ = ["trip_out_procedure", "kill_procedure", "backream_procedure", "kick_tolerance_sheet", "gel_breaking_sheet",
           "gel_steps", "fmt_minutes", "mpd_sheet", "mpd_steps"]

TEMPLATE_NOTE = ("The numbered steps are a template written around the computed limits. Align the wording, "
                 "flow-check durations and reporting lines with the operator's drilling and well-control "
                 "standards before issue.")


def _f(x, spec=",.0f", none="n/a"):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return none
    return format(x, spec)


def _meta(case, kind: str) -> list[tuple[str, str]]:
    return [("Well / case", case.name), ("Document", kind), ("Date", _dt.date.today().isoformat()),
            ("Revision", "A (draft)"), ("Prepared by", ""), ("Approved by", "")]


def _with_highlights(highlights, *args, **kw) -> Document:
    d = Document(*args, **kw)
    d.highlights = list(highlights)
    return d


def _string_table(drilling) -> Table:
    rows = []
    for c in drilling.string:
        rows.append([c.name or "-", "to surface" if c.length is None else _f(c.length), f"{c.od:.3f}",
                     f"{c.id:.3f}", "-" if not c.tool_joint_od else f"{c.tool_joint_od:.3f} x {c.tool_joint_length:g} ft"])
    return Table(["Component (bit up)", "Length, ft", "OD, in", "ID, in", "Tool joint"], rows,
                 widths=[2.2, 1.1, 0.9, 0.9, 1.6])


def _hole_table(well) -> Table:
    return Table(["Section", "Top, ft MD", "Bottom, ft MD", "ID, in"],
                 [[h.kind.replace("_", " "), _f(h.top_md), _f(h.bottom_md), f"{h.id:.3f}"] for h in well.hole],
                 widths=[2, 1.3, 1.3, 1])


def _speed_chart(rows, practical: float) -> bytes:
    import matplotlib

    from wellsim.reports import style as _S

    _S.apply_mpl()
    import matplotlib.pyplot as plt

    d = [r["bit_md"] for r in rows]
    fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=150)
    ax.plot([min(r["pull_avg_ft_min"], 400) for r in rows], d, "o-", color="#257DE0", label="max average pulling speed")
    ax.plot([min(r["run_avg_ft_min"], 400) for r in rows], d, "s--", color="#F47230", label="max average running speed")
    ax.axvline(practical, color="#DC3C3D", lw=1.2, ls=":", label=f"practical pulling speed {practical:g} ft/min")
    ax.invert_yaxis()
    ax.set_xlabel("Average pipe speed, ft/min (capped at 400 on the chart)")
    ax.set_ylabel("Bit depth, ft MD")
    ax.grid(alpha=0.3)
    _S.finish(ax)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return buf.getvalue()


def trip_out_procedure(case, sched: dict, gel: dict | None = None) -> Document:
    dr = case.drilling
    tr = dr.trip
    well = case.well
    hb = sched["mud"]
    rows = sched["rows"]
    shoe = well.shoe_md
    dyn = bool(sched.get("dynamic"))
    # with the transient check the governing speeds and pump-out rows are the checked ones (Q3b)
    PULL, PULLS, RUN, RUNS, PUMP = (("pull_dyn_avg_ft_min", "pull_dyn_s_per_stand", "run_dyn_avg_ft_min",
                                     "run_dyn_s_per_stand", "pump_out_dynamic") if dyn else
                                    ("pull_avg_ft_min", "pull_s_per_stand", "run_avg_ft_min", "run_s_per_stand",
                                     "pump_out"))
    pump_rows = [r for r in rows if r[PUMP]]
    deepest_safe_elev = next((r for r in rows if not r[PUMP]), None)
    secs: list[Section] = []

    secs.append(Section("Purpose and scope", [
        Para(f"Pull the drillstring from {_f(well.total_depth_md)} ft MD to surface without swabbing the open hole "
             f"below the pore pressure plus a {tr.swab_margin:g} ppg trip margin, and run back in without surging it "
             f"above the fracture pressure less {tr.surge_margin:g} ppg. The speeds below are steady-state limits "
             "computed for this string, hole and mud."),
        Callout("note", TEMPLATE_NOTE),
    ]))
    secs.append(Section("Well and string data", [
        _hole_table(well),
        _string_table(dr),
        Table(["Item", "Value"], [
            ["Mud weight", f"{dr.mud.density:.2f} ppg"],
            ["Rheology", hb.describe() + (f" (fit RMS {hb.fit_rms:.2f} lbf/100ft2)" if hb.fit_rms is not None else "")],
            ["Float in string", "yes (closed-end displacement)" if dr.bit.float_valve else "no (open-ended)"],
            ["Bit TFA", "-" if not dr.bit.tfa else f"{dr.bit.tfa:.3f} in2"],
            ["Casing shoe", "-" if shoe is None else f"{shoe:,.0f} ft MD"],
            ["Stand length", f"{tr.stand_length:g} ft"],
            ["Pipe eccentricity", f"{dr.eccentricity:g} (components may override)" if dr.eccentricity
             else "0: concentric, the highest-friction case"],
        ], widths=[1.6, 5]),
        Table(["TVD, ft", "Pore, ppg EMW", "Fracture, ppg EMW"],
              [[_f(w.tvd), f"{w.pore_emw:.2f}", f"{w.frac_emw:.2f}"] for w in dr.window], widths=[1, 1, 1],
              caption="Pore and fracture pressure used for the limits (linear in TVD between points)."),
        ImageRow([Image(schematic_png(case), "", 2.15),
                  Image(window_png(case, dr.backream.pump_rate if dr.backream else 400.0, tr.practical_pull_speed,
                                   90.0), "", 4.15)],
                 "Left: the well as modelled (radial scale exaggerated). Right: the pressure window with the static "
                 "mud weight, circulating ECD, the swab EMW at the practical pulling speed and the surge EMW at "
                 "90 ft/min (bit on bottom, peak speeds)."),
    ]))
    sched_rows, hl = [], []
    for i, r in enumerate(rows):
        pump = "-"
        if r[PUMP]:
            hl.append(i)
            if r.get("feasible"):
                pump = f"pump out {_f(r['q_min_gpm'])} to {_f(r['q_max_gpm'])} gpm"
            elif r.get("q_min_gpm") is None:
                pump = "pump rate cannot hold swab margin"
            else:
                pump = "no pump rate inside the window"
        sched_rows.append([_f(r["bit_md"]), _f(r[PULL], ".0f"), _f(r[PULLS], ".0f"),
                           _f(r[RUN], ".0f"), _f(r[RUNS], ".0f"), pump])
    secs.append(Section("Trip schedule", [
        Para(f"Limits are on the PEAK pipe speed; the table gives AVERAGE speed over a stand, the peak divided by "
             f"{tr.peak_factor:g}. Seconds per stand are the minimum time for a {tr.stand_length:g} ft stand. Shaded "
             f"rows are slower than the practical pulling speed of {tr.practical_pull_speed:g} ft/min: pump out there."),
        Callout("hold" if dyn else "warning",
                (f"TRANSIENT-CHECKED speeds: every row is a simulated stand, brought to speed over no less than "
                 f"{tr.accel_time:g} s and stopped over no less than {tr.decel_time:g} s, whose pressure peaks stay inside "
                 "every open-hole limit. Faster acceleration or a harder stop than this voids the schedule.") if dyn else
                ("STEADY-STATE speeds: the acceleration and stop of each stand can overshoot these swab and surge values "
                 "by 10 to 45%. Run the transient check before this schedule is issued.")),
        Table(["Bit, ft MD", "Pull, ft/min", "Pull, s/stand", "Run, ft/min", "Run, s/stand", "Pulling method"],
              sched_rows, widths=[1, 1, 1, 1, 1, 2.2], highlight_rows=hl,
              caption="Each row applies from that bit depth up to the next row."),
        Image(_speed_chart([{**r, "pull_avg_ft_min": r[PULL], "run_avg_ft_min": r[RUN]} for r in rows],
                           tr.practical_pull_speed), "Maximum average trip speed against bit depth.", 6.0),
    ]))
    steps_pre = [
        "Hold a pre-job meeting: review this schedule, the pump-out interval, the trip sheet and the stop-work triggers.",
        "Circulate bottoms up (or until the hole is clean and the mud is in specification) with the string "
        "rotating and reciprocating. Confirm the mud weight in and out is "
        f"{dr.mud.density:.2f} ppg.",
        "Record slow circulating rates and pressures on each pump.",
        "Flow check on bottom. Line up the trip tank and fill the trip sheet before the first stand.",
    ]
    steps = [Steps(steps_pre, start=1)]
    if pump_rows:
        top = min(r["bit_md"] for r in pump_rows)
        feas = [r for r in pump_rows if r.get("feasible")]
        if feas:
            q_lo = max(r["q_min_gpm"] for r in feas)
            q_hi = min(r["q_max_gpm"] for r in feas)
            if q_lo <= q_hi:
                q_txt = f"between {_f(q_lo)} and {_f(q_hi)} gpm (the window common to every pump-out row)"
            else:
                q_txt = "inside each row's own window from the schedule table (no single rate fits every row)"
        else:
            q_txt = "NOT AVAILABLE: no rate holds the swab margin inside fracture; see the warning below"
        steps.append(Steps([
            f"PUMP OUT from TD to {_f(top)} ft MD at {q_txt}, pulling no faster than "
            f"{tr.practical_pull_speed:g} ft/min average. Do not rotate unless backreaming is planned separately.",
            "Monitor the trip tank continuously; stop and flow check on any gain or on fill below the calculated displacement.",
            f"At {_f(top)} ft MD stop the pumps, flow check, and confirm the well is static before pulling on elevators.",
        ]))
        if not feas or any(not r.get("feasible") for r in pump_rows):
            steps.append(Callout("warning", "At least one depth has no pump rate that both holds the swab margin while "
                                 "pulling at the practical speed and keeps the ECD below fracture. Pull slower than the "
                                 "practical speed there or revise the mud or the margins."))
    else:
        steps.append(Callout("note", "No pump-out interval: the schedule allows pulling on elevators from TD at or "
                             f"above the practical speed of {tr.practical_pull_speed:g} ft/min."))
    steps.append(Steps([
        (f"Bring each stand to speed over at least {tr.accel_time:g} s and stop it over at least {tr.decel_time:g} s. "
         if dyn else "") +
        "Pull on elevators at or below the schedule speed for each depth. Time each stand; the limit is the "
        "seconds-per-stand column.",
        f"Flow check with the bit at the shoe ({'-' if shoe is None else _f(shoe)} ft MD) and before the BHA enters the stack.",
        "Pump a slug only if required, and only after the flow check at the shoe; record its volume on the trip sheet.",
        "Continue to surface, filling the hole and reconciling the trip sheet every five stands.",
    ]))
    if gel is not None:
        steps.append(Para("Gel breaking (first movement after a pause, first pump stroke after a static period):"))
        steps.append(Steps(gel_steps(gel)))
    secs.append(Section("Procedure", steps))
    secs.append(Section("Running back in", [
        Para("Run in no faster than the running column of the schedule; the surge limit is the fracture pressure less "
             f"{tr.surge_margin:g} ppg over the whole open hole. Break circulation slowly at the shoe and on bottom."),
    ]))
    secs.append(Section("Assumptions and limitations", [Bullets(sched["warnings"] + [
        "Steady-state swab and surge: mud incompressible, pipe rigid, no acceleration peaks; " +
        ("gel-breaking peaks at the start of each stand are checked separately (gel steps above)." if gel is not None
         else "NO gel-breaking peaks (no gel strengths given)."),
        "Gauge hole: washouts reduce swab and surge. Eccentricity as stated above (laminar flow only).",
        "Herschel-Bulkley laminar flow solved exactly; turbulence by a generalised-Reynolds friction factor (correlation).",
    ])]))
    secs.append(Section("Approval", [SignOff(["Drilling engineer", "Drilling superintendent", "Toolpusher",
                                              "Company representative"])]))
    slow = min(rows, key=lambda r: r[PULL])
    slow_run = min(rows, key=lambda r: r[RUN])
    def _spd(v):
        return "over 400 ft/min" if v >= 400 else f"{_f(v)} ft/min"

    hl_ = [("Slowest pulling speed", f"{_spd(slow[PULL])} at {_f(slow['bit_md'])} ft"),
           ("Slowest running speed", f"{_spd(slow_run[RUN])}" + ("" if slow_run[RUN] >= 400 else
                                                                   f" at {_f(slow_run['bit_md'])} ft")),
           ("Pump-out stations", f"{len(pump_rows)} of {len(rows)}"),
           ("Static EMW on bottom", f"{rows[0]['static_bhp_emw']:.2f} ppg")]
    return _with_highlights(hl_, f"Trip out of hole: {case.name}", "Swab-controlled trip schedule and pump-out procedure",
                    _meta(case, "Tripping procedure"), secs)


def _emw_chart(rows, case) -> bytes:
    import matplotlib

    from wellsim.reports import style as _S

    _S.apply_mpl()
    import matplotlib.pyplot as plt

    d = [r["bit_md"] for r in rows]
    fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=150)
    for key, lab, sty in (("static", "static mud column", "k:"), ("pump_out", "pumping out", "o-"),
                          ("backream", "backreaming, pulling", "s-"), ("backream_held", "backreaming, pipe held", "^--")):
        ax.plot([r[key]["emw_td"] for r in rows], d, sty, label=lab, ms=4)
    tdv = case.well.md_to_tvd(case.well.total_depth_md)
    from wellsim.core.hydraulics.surge import _window

    pore, frac = _window(case.drilling, tdv, [])
    tr = case.drilling.trip
    ax.axvline(pore + tr.swab_margin, color="#DC3C3D", ls=":", lw=1, label="pore + swab margin at TD")
    ax.axvline(frac - tr.surge_margin, color="#0E2A47", ls=":", lw=1, label="fracture - surge margin at TD")
    ax.invert_yaxis()
    ax.set_xlabel("Equivalent mud weight at TD, ppg")
    ax.set_ylabel("Bit depth, ft MD")
    ax.grid(alpha=0.3)
    _S.finish(ax)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return buf.getvalue()


def backream_procedure(case, an: dict) -> Document:
    bk = an["settings"]
    tr = case.drilling.trip
    rows = an["rows"]
    slip = an["slip"]
    secs: list[Section] = []
    secs.append(Section("Purpose and scope", [
        Para(f"Backream from {_f(rows[0]['bit_md'])} ft MD to the shoe at {bk.pump_rate:g} gpm, {bk.rpm:g} rpm and "
             f"{bk.pull_speed:g} ft/min average, keeping the open hole above pore pressure plus {tr.swab_margin:g} ppg and "
             f"below fracture less {tr.surge_margin:g} ppg, and keeping the cuttings moving."),
        Callout("note", TEMPLATE_NOTE),
    ]))
    bad_swab = [r for r in rows if not r["ok_swab"]]
    bad_frac = [r for r in rows if not r["ok_frac"]]
    poor = [r for r in rows if r["poor_cleaning"]]
    t_rows, hl = [], []
    for i, r in enumerate(rows):
        if not (r["ok_swab"] and r["ok_frac"]) or r["poor_cleaning"]:
            hl.append(i)
        t_rows.append([_f(r["bit_md"]), f"{r['static']['emw_td']:.2f}", f"{r['pump_out']['emw_td']:.2f}",
                       f"{r['backream']['emw_td']:.2f}", f"{r['backream_held']['emw_td']:.2f}",
                       f"{r['backream_held']['emw_shoe']:.2f}", _f(r["backream"]["swab_margin_psi"]),
                       _f(r["backream_held"]["frac_margin_psi"]), f"{r['transport']['worst']['transport_ratio']:.2f}"])
    secs.append(Section("Downhole conditions", [
        Para("Equivalent mud weight at TD in four states at each bit depth, the margins over the whole open hole, and "
             "the worst cuttings transport ratio in the annulus. Margins are in psi; negative means the limit is crossed."),
        Table(["Bit, ft MD", "Static", "Pump out", "Backream", "Held", "Shoe, held", "Swab margin", "Frac margin", "Rt"],
              t_rows, widths=[1, 0.8, 0.8, 0.9, 0.8, 0.9, 1, 1, 0.6], highlight_rows=hl,
              caption="EMW in ppg. 'Held' is pumping and rotating with the pipe stopped, the ECD peak between stands."),
        Image(_emw_chart(rows, case), "EMW at TD against bit depth for each state.", 6.0),
        Table(["Cuttings load", *[f"{int(c * 100)}%" for c in (0.01, 0.03, 0.05)]],
              [[f"EMW at TD, bit at {_f(r['bit_md'])} ft"] + [f"{r['cuttings_sensitivity'][c]['emw_td']:.2f}"
                                                            for c in (0.01, 0.03, 0.05)] for r in rows[:3]],
              widths=[2.4, 1, 1, 1], caption="Pipe held, pumps and rotation on: the effect of the cuttings load."),
        Para(f"Cuttings ({bk.cuttings_diameter:g} in, SG {bk.cuttings_sg:g}) slip at {slip.v_slip * 60:.1f} ft/min in this "
             f"mud (particle Re {slip.re_p:.2g}). Yield-stress suspension number {an['suspension_y']:.3f} against "
             f"{an['suspension_threshold']:g} for a sphere at rest."),
    ]))
    steps = [
        "Confirm the mud properties, the trip sheet, and the torque, drag and standpipe-pressure baselines on bottom.",
        f"Bring the pumps up in stages to {bk.pump_rate:g} gpm, watching standpipe pressure; then bring rotation up to "
        f"{bk.rpm:g} rpm.",
        f"Pull at no more than {bk.pull_speed:g} ft/min average, working each stand through tight spots without "
        "exceeding the torque limit.",
        "Treat a rise in standpipe pressure, a torque spike or a loss of returns as a pack-off: stop pulling, keep "
        "rotating if torque allows, reduce the pump rate, and work the pipe down before continuing.",
        "Circulate the hole clean at the shoe before pulling into the casing on elevators per the trip schedule.",
    ]
    proc = [Steps(steps, start=1)]
    if bad_swab:
        proc.append(Callout("warning", f"The swab margin is crossed while backreaming at {len(bad_swab)} depth(s): "
                            "raise the pump rate or pull slower there."))
    if bad_frac:
        proc.append(Callout("warning", f"The ECD reaches fracture less the margin at {len(bad_frac)} depth(s): lower the "
                            "pump rate or rotation, or clean up the cuttings load before continuing."))
    if poor:
        proc.append(Callout("warning", f"The transport ratio is below {0.5:g} somewhere in the annulus at {len(poor)} "
                            "depth(s): cuttings are not being carried; increase the rate or improve the rheology."))
    secs.append(Section("Procedure", proc))
    secs.append(Section("Assumptions and limitations", [Bullets(an["warnings"])]))
    secs.append(Section("Approval", [SignOff(["Drilling engineer", "Drilling superintendent", "Company representative"])]))
    fails = [r for r in rows if not (r["ok_swab"] and r["ok_frac"])]
    hl_ = [("Pump rate and rotation", f"{bk.pump_rate:g} gpm, {bk.rpm:g} rpm"),
           ("Pulling speed", f"{bk.pull_speed:g} ft/min"),
           ("Stations outside the window", f"{len(fails)} of {len(rows)}"),
           ("Poor hole cleaning", f"{len(poor)} station{'s' if len(poor) != 1 else ''}")]
    return _with_highlights(hl_, f"Backreaming: {case.name}", "Backreaming parameters, downhole conditions and procedure",
                    _meta(case, "Backreaming procedure"), secs)


def kill_procedure(case, result) -> Document:
    k = result.kill or {}
    dk = case.dynamic_kill
    q = (k.get("q_k_min") or {}).get("q_k_min_bpm")
    st = k.get("static_hold") or {}
    bs = k.get("blount_soeiinah") or {}
    shoe = k.get("shoe")
    rw = k.get("relief_well")
    oil = result.fluid_type == "black_oil"
    design = dk.rate_bpm
    secs: list[Section] = []
    secs.append(Section("Purpose and scope", [
        Para(f"Kill the {('oil' if oil else 'gas')} blowout on {case.name} dynamically by injecting "
             f"{k.get('rho_k_ppg', 0):.2f} ppg kill fluid at {_f(k.get('z_inj_tvd_ft'))} ft TVD, at a rate high enough that "
             "the well has no flowing solution, then hold it with the static kill column."),
        Callout("note", TEMPLATE_NOTE),
    ] + ([Callout("warning", BLACK_OIL_UNVALIDATED)] if oil else [])))
    rate_rows = [
        ["Blowout rate", (f"{_f(result.oil_rate)} stb/d oil, " if oil else "") +
         f"{_f(result.gas_rate)} Mscf/d gas, {_f(result.water_rate)} stb/d water"],
        ["Sandface flowing pressure", f"{_f(result.pwf)} psia (reservoir {_f(result.reservoir_pressure)} psia)"],
        ["Minimum kill rate", f"{_f(q, '.2f')} bbl/min (the smallest rate proven to kill, to 1%)"],
        ["Design kill rate", f"{design:g} bbl/min (case input)" if design else
         "NOT SET: the operator's margin over the minimum must be chosen and entered"],
        ["Blount-Soeiinah single-phase rate", f"{_f(bs.get('q_bpm'), '.2f')} bbl/min"],
        ["Static hold", ("holds, margin " if st.get("ok") else "FAILS, margin ") + f"{_f(st.get('margin_psi'))} psi"],
    ]
    if shoe:
        rate_rows += [["Shoe during kill", f"{_f(shoe.get('p_dynamic_psia'))} psia against fracture "
                       f"{_f(shoe['p_fracture_psia'])} psia (margin {_f(shoe.get('dynamic_margin_psi'))} psi)"],
                      ["Shoe after kill (static column)", f"{_f(shoe['p_static_kill_column_psia'])} psia "
                       f"(margin {_f(shoe['static_margin_psi'])} psi)"]]
    secs.append(Section("Kill design", [Table(["Item", "Value"], rate_rows, widths=[2, 4.6])]))
    if rw:
        ak = rw.get("at_kill") or {}
        sched = rw.get("schedule") or []
        secs.append(Section("Relief-well pumping", [
            Table(["Item", "Value"], [["Pump pressure at the minimum rate", f"{_f(ak.get('p_pump_psig'))} psig"],
                                      ["Hydraulic horsepower", f"{_f(ak.get('hhp'))} hp"],
                                      ["Pressure at the intersection", f"{_f(rw.get('p_zinj_psia'))} psia"]],
                  widths=[2.4, 4.2]),
            Table(["Rate, bbl/min", "Pump, psig", "HHP", "Over a limit"],
                  [[_f(p["q_bpm"], ".2f"), _f(p["p_pump_psig"]), _f(p["hhp"]),
                    "yes" if any(v is True for v in p["limits"].values()) else "no"] for p in sched],
                  widths=[1, 1, 1, 1], caption="Pump schedule from the minimum kill rate upward."),
        ]))
    steps = [
        "Confirm kill-fluid volume on location, its density and rheology, and pump and line integrity tests.",
        "Confirm the intersection / injection path and that all returns and well-site positions are as planned.",
        f"Bring the pumps on and up to the design rate as fast as the equipment allows; the well is NOT dead below "
        f"{_f(q, '.2f')} bbl/min.",
        "Hold the design rate until the blowout flow has stopped and returns are kill fluid only.",
        ("Reduce rate in steps only once the static kill column is established; the static column holds "
         f"with a {_f(st.get('margin_psi'))} psi margin." if st.get("ok") else
         "The static kill column does NOT hold reservoir pressure: keep pumping and plan the heavier fluid or "
         "mechanical barrier before stopping."),
        "Monitor the well for flow after stopping; follow with the permanent barrier programme.",
    ]
    secs.append(Section("Procedure", [Steps(steps, start=1)]))
    if shoe and not shoe.get("ok"):
        secs[-1].blocks.append(Callout("warning", "A shoe margin is negative: the kill as specified risks breaking down "
                                       "the shoe. Revise the kill fluid, the rate or the injection depth."))
    secs.append(Section("Assumptions and warnings", [Bullets(list(result.warnings))]))
    secs.append(Section("Approval", [SignOff(["Well-control engineer", "Relief-well superintendent",
                                              "Company representative"])]))
    hl_ = [("Minimum kill rate", f"{_f(q, '.2f')} bbl/min"),
           ("Kill fluid", f"{k.get('rho_k_ppg', 0):.2f} ppg"),
           ("Blowout gas rate", f"{_f(result.gas_rate)} Mscf/d"),
           ("Static hold margin", f"{_f(st.get('margin_psi'))} psi")]
    return _with_highlights(hl_, f"Dynamic kill: {case.name}", "Dynamic kill design and pumping procedure",
                    _meta(case, "Kill procedure"), secs)


def _kt_chart(rows, xkey: str, xlabel: str, ykey: str = "volume_bbl", invert: bool = False, mark=None) -> bytes:
    import matplotlib

    from wellsim.reports import style as _S

    _S.apply_mpl()
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6.4, 3.8), dpi=150)
    if invert:
        ax.plot([r[ykey] for r in rows], [r[xkey] for r in rows], "o-", color="#257DE0")
        ax.invert_yaxis()
        ax.set_xlabel("Kick tolerance, bbl (pit gain at shut-in)")
        ax.set_ylabel(xlabel)
    else:
        ax.plot([r[xkey] for r in rows], [r[ykey] for r in rows], "o-", color="#257DE0")
        ax.set_xlabel(xlabel)
        ax.set_ylabel("Kick tolerance, bbl (pit gain at shut-in)")
        if mark is not None:
            ax.axvline(mark, color="#DC3C3D", ls=":", lw=1.2, label=f"design intensity {mark:g} ppg")
            _S.finish(ax)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return buf.getvalue()


def kick_tolerance_sheet(case, r: dict, by_intensity: list | None = None, by_depth: list | None = None) -> Document:
    """Q4: the kick tolerance sheet for the open-hole section, from kick_tolerance.kick_tolerance()."""
    dr = case.drilling
    k = dr.kick
    secs: list[Section] = []
    vol = r["volume_bbl"]
    secs.append(Section("Purpose and scope", [
        Para(f"The largest gas kick the open hole below the shoe can take with the bit at "
             f"{_f(r['bit_md'])} ft MD ({_f(r['bit_tvd'])} ft TVD): shut in, and circulated out at constant "
             "bottomhole pressure, without the pressure at any open-hole point exceeding its fracture pressure "
             f"less {k.safety_margin:g} ppg. The rig's kick detection must shut the well in well inside this volume."),
        Callout("note", TEMPLATE_NOTE),
    ]))
    basis = [
        ["Mud weight", f"{dr.mud.density:.2f} ppg"],
        ["Kick intensity", f"{r['intensity_ppg']:.2f} ppg over the static mud column at the bit"],
        ["Formation pressure at the bit", f"{_f(r['p_bh_psia'])} psia"],
        ["Influx", f"gas, gravity {r['gas_sg']:.2f}, one bubble, real-gas (DAK z)"],
        ["Fracture limit", "LOT/FIT at the shoe; the pore/fracture window elsewhere in the open hole"],
        ["Safety margin", f"{k.safety_margin:g} ppg EMW below fracture at every point"],
        ["Surface rating", "not checked" if k.surface_rating is None else f"{k.surface_rating:,.0f} psi"],
    ]
    secs.append(Section("Design basis", [Table(["Item", "Value"], basis, widths=[2.2, 4.4])]))
    if r.get("zero_fails"):
        res_rows = [["Kick tolerance", "ZERO: the shut-in mud column alone breaks down the open hole at this intensity"]]
    elif r.get("unlimited"):
        res_rows = [["Kick tolerance", f"NOT LIMITED by the open hole: {vol:,.0f} bbl of gas fills the annulus to "
                     "surface before any open-hole point reaches fracture; the surface equipment rating governs"],
                    ["SIDPP", f"{_f(r['sidpp_psi'])} psi"]]
    else:
        res_rows = [
            ["Kick tolerance", f"{vol:.1f} bbl pit gain at shut-in ({_f(r.get('scf'))} scf of gas)"],
            ["Governing point", f"{r['governing']}, {r['phase']}"],
            ["Shut-in limit alone", f"{_f(r.get('shut_in_volume_bbl'), '.1f')} bbl" +
             (" (circulating the gas out governs)" if r.get("circulation_governs") else " (shut-in governs)")],
            ["Gas column at shut-in", f"{_f(r['gas_height_ft'])} ft MD above the bit"],
            ["SIDPP", f"{_f(r['sidpp_psi'])} psi"],
            ["SICP at the limit", f"{_f(r['sicp_psi'])} psi"],
        ]
    res_rows += [["MAASP (shoe, current mud)", f"{_f(r.get('maasp_psi'))} psi"],
                 ["Largest intensity for a vanishing kick", f"{r['max_intensity_ppg']:.2f} ppg"]]
    blocks = [Table(["Item", "Value"], res_rows, widths=[2.4, 4.2])]
    if not r.get("zero_fails") and not r.get("unlimited") and vol < 25.0:
        blocks.append(Callout("warning", f"Kick tolerance is {vol:.1f} bbl. Confirm the rig can detect and shut in a "
                              "kick reliably well inside this volume before drilling ahead; if not, raise the "
                              "formation strength (casing point) or change the mud weight."))
    secs.append(Section("Kick tolerance", blocks))
    if by_intensity:
        secs.append(Section("Against kick intensity", [
            Image(_kt_chart(by_intensity, "intensity_ppg", "Kick intensity, ppg", mark=r["intensity_ppg"]),
                  "Kick tolerance against kick intensity, bit at the design depth.", 6.0),
            Table(["Intensity, ppg", "Tolerance, bbl", "Governing"],
                  [[f"{x['intensity_ppg']:.2f}", _f(x["volume_bbl"], ".1f"), f"{x['governing']}, {x['phase']}"]
                   for x in by_intensity], widths=[1.1, 1.1, 4.4]),
        ]))
    if by_depth:
        secs.append(Section("Through the section", [
            Image(_kt_chart(by_depth, "bit_md", "Bit depth, ft MD", invert=True),
                  f"Kick tolerance as the section is drilled, intensity {r['intensity_ppg']:.2f} ppg.", 6.0),
            Table(["Bit, ft MD", "Tolerance, bbl", "Max intensity, ppg", "Governing"],
                  [[_f(x["bit_md"]), _f(x["volume_bbl"], ".1f"), f"{x['max_intensity_ppg']:.2f}",
                    f"{x['governing']}, {x['phase']}"] for x in by_depth], widths=[1.0, 1.1, 1.3, 3.2]),
        ]))
    steps = [
        (f"Set the pit-gain alarm and flow-check practice so that a kick is shut in well below {vol:.0f} bbl."
         if not r.get("unlimited") else "Set the pit-gain alarm and flow-check practice to the rig's standard; the "
         "open hole does not limit the kick volume, the surface equipment does."),
        f"Post the MAASP of {_f(r.get('maasp_psi'))} psi at the choke panel; recompute it with every mud-weight change.",
        "Recompute this sheet at every casing point, mud-weight change, BHA change or new LOT/FIT.",
        "On a kick: shut in, record SIDPP, SICP and pit gain; compare the pit gain with this sheet before "
        "choosing the kill method.",
    ]
    secs.append(Section("Actions", [Steps(steps, start=1)]))
    secs.append(Section("Assumptions and warnings", [Bullets(list(r["warnings"]))]))
    secs.append(Section("Approval", [SignOff(["Drilling engineer", "Drilling superintendent", "Company representative"])]))
    hl_ = [("Kick tolerance", "zero" if r.get("zero_fails") else (f"{vol:.1f} bbl" if vol is not None else "n/a")),
           ("Kick intensity", f"{r['intensity_ppg']:.2f} ppg"),
           ("Largest intensity", f"{_f(r.get('max_intensity_ppg'), '.2f')} ppg"),
           ("Governed by", str(r.get("governing", "n/a")).replace("_", " "))]
    return _with_highlights(hl_, f"Kick tolerance: {case.name}", "Kick tolerance for the open-hole section", _meta(case, "Kick tolerance"),
                    secs)


def fmt_minutes(t) -> str:
    """A longest-safe-pause figure in words: 'none', minutes, hours, or 'over a week'."""
    if t is None:
        return "n/a"
    if not math.isfinite(t):
        return "over a week"
    if t <= 0.0:
        return "none"
    if t < 1.0:
        return f"{t * 60.0:.0f} s"
    if t < 60.0:
        return f"{t:.1f} min"
    return f"{t / 60.0:.1f} h"


def _gel_limits(a: dict) -> dict:
    rows = a["rows"]
    return {"pull": min(rows, key=lambda r: r["pull_t_max_min"]),
            "run": min(rows, key=lambda r: r["run_t_max_min"]),
            "pump": min(rows, key=lambda r: r["pump_t_max_min"]),
            "pull_fail": [r for r in rows if not r["pull_ok"]]}


def gel_steps(a: dict) -> list[str]:
    """Q5: the gel-breaking steps for a trip procedure, from gel.analysis()."""
    lim = _gel_limits(a)
    ts = a["slips_time"]
    out = []
    if lim["pull_fail"]:
        deep = [r["bit_md"] for r in lim["pull_fail"]]
        out.append(f"GEL SWAB: from {_f(max(deep))} up to {_f(min(deep))} ft MD the first pull after {ts:g} min in the "
                   "slips swabs below the trip margin. There, pause no longer than "
                   f"{fmt_minutes(lim['pull']['pull_t_max_min'])} (at {_f(lim['pull']['bit_md'])} ft MD), or rotate "
                   "and/or pump to break the gel before the first pull.")
    else:
        out.append(f"Keep slips time under {fmt_minutes(lim['pull']['pull_t_max_min'])} (tightest at "
                   f"{_f(lim['pull']['bit_md'])} ft MD) so the gel's swab on the first pull stays inside the trip "
                   "margin; after a longer stop, rotate and/or pump before pulling.")
    run, pump = lim["run"], lim["pump"]
    if math.isfinite(run["run_t_max_min"]):
        out.append(f"Running in: pause no longer than {fmt_minutes(run['run_t_max_min'])} (tightest at "
                   f"{_f(run['bit_md'])} ft MD) or the gel's surge on the first movement crosses the fracture limit.")
    else:
        out.append("Running in: the gel's surge on the first movement stays inside the fracture limit after any pause "
                   "up to a week (gel extrapolated past the last reading).")
    spp = (f"Expect about {_f(a['bottom']['spp_psi'])} psi on the standpipe to break the gel on bottom after "
           f"{a['static_time']:g} min static.")
    if math.isfinite(pump["pump_t_max_min"]):
        out.append(f"Break circulation within {fmt_minutes(pump['pump_t_max_min'])} of static time (tightest at "
                   f"{_f(pump['bit_md'])} ft MD), in stages on the way in if needed; rotate first, then bring the pumps "
                   f"up slowly. {spp}")
    else:
        out.append(f"Breaking circulation stays inside the fracture limit after any static time up to a week (gel "
                   f"extrapolated past the last reading); still "
                   f"rotate first and bring the pumps up slowly. {spp}")
    return out


def _gel_chart(a: dict) -> bytes:
    import matplotlib

    from wellsim.reports import style as _S

    _S.apply_mpl()
    import matplotlib.pyplot as plt

    rows = a["rows"]
    cap = 7 * 24 * 60.0
    fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=150)
    for key, lab, col, sty in (("pull_t_max_min", "first pull (swab)", "#257DE0", "o-"),
                               ("run_t_max_min", "first run (surge)", "#F47230", "s--"),
                               ("pump_t_max_min", "breaking circulation", "#00B894", "^:")):
        xs = [min(max(r[key], 0.05), cap) for r in rows]
        ax.plot(xs, [r["bit_md"] for r in rows], sty, color=col, label=lab, ms=5)
    ax.axvline(a["slips_time"], color="#5B6675", ls=":", lw=1.2, label=f"slips time {a['slips_time']:g} min")
    ax.axvline(a["static_time"], color="#DC3C3D", ls=":", lw=1.0, label=f"static time {a['static_time']:g} min")
    ax.set_xscale("log")
    ax.set_xlim(0.05, cap * 1.2)
    ax.invert_yaxis()
    ax.set_xlabel("Longest pause before the gel breaks a limit, min (right edge: a week or more)")
    ax.set_ylabel("Bit depth, ft MD")
    ax.grid(alpha=0.3, which="both")
    _S.finish(ax)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return buf.getvalue()


def gel_breaking_sheet(case, a: dict) -> Document:
    """Q5: the gel-breaking sheet: longest safe pauses and the pressure to break circulation."""
    dr = case.drilling
    tr = dr.trip
    b = a["bottom"]
    secs: list[Section] = []
    secs.append(Section("Purpose and scope", [
        Para("Gelled mud must be broken before it flows. The first movement of the pipe after a pause and the first "
             "pump stroke after a static period put a pressure peak on the open hole that the steady trip schedule does "
             "not contain. This sheet gives, at each bit depth, the longest pause that keeps that peak above the pore "
             f"pressure plus {tr.swab_margin:g} ppg (pulling) and below the fracture pressure less "
             f"{tr.surge_margin:g} ppg (running, pumping), and the pressure to break circulation."),
        Callout("note", TEMPLATE_NOTE),
    ]))
    secs.append(Section("Gel data", [Table(["Item", "Value"], [
        ["Mud weight", f"{dr.mud.density:.2f} ppg"],
        ["Gel strengths", a["curve"].describe()],
        ["Gel growth", "linear in log time between readings; continued beyond the last at its log-slope"],
        ["Slips time between stands", f"{a['slips_time']:g} min"],
        ["Static time before breaking circulation", f"{a['static_time']:g} min"],
        ["Float in string", "yes (closed end)" if dr.bit.float_valve else "no (open end)"],
    ], widths=[2.4, 4.2])]))
    res = [
        ["Standpipe pressure to break circulation", f"{_f(b['spp_psi'])} psi (gel {b['tau']:.1f} lbf/100 ft2)"],
        ["Bottomhole pressure rise", f"{_f(b['bit_gel_psi'])} psi"],
        ["Smallest open-hole margin", f"{_f(b['min_margin_psi'])} psi at {_f(b['worst_md'])} ft MD"
         + ("" if b["ok"] else " (FRACTURE LIMIT EXCEEDED)")],
        ["Longest static time on bottom", fmt_minutes(b["t_max_min"])],
    ]
    blocks = [Para("Breaking circulation with the bit on bottom:"), Table(["Item", "Value"], res, widths=[2.6, 4.0])]
    if not b["ok"]:
        blocks.append(Callout("warning", "Breaking circulation on bottom after this static time exceeds the fracture "
                              "limit: break circulation in stages on the way in (at the shoe and at intervals), rotate "
                              "first, and bring the pumps up slowly."))
    secs.append(Section("Breaking circulation", blocks))
    rows, hl = [], []
    for i, r in enumerate(a["rows"]):
        if not (r["pull_ok"] and r["run_ok"] and r["pump_ok"]):
            hl.append(i)
        rows.append([_f(r["bit_md"]), _f(r["pull_gel_psi"]), _f(r["pull_margin_psi"]), fmt_minutes(r["pull_t_max_min"]),
                     _f(r["run_margin_psi"]), fmt_minutes(r["run_t_max_min"]), fmt_minutes(r["pump_t_max_min"])])
    secs.append(Section("Through the trip", [
        Para(f"Gel pressure at the bit and the smallest open-hole margin on the first pull and the first run after "
             f"{a['slips_time']:g} min in the slips, and the longest pause before each start crosses its limit. Shaded "
             "rows fail at the stated times."),
        Table(["Bit, ft MD", "Gel at bit, psi", "Pull margin, psi", "Pull: longest pause", "Run margin, psi",
               "Run: longest pause", "Break circ.: longest"], rows, widths=[0.9, 0.9, 0.9, 1.0, 0.9, 1.0, 1.0],
              highlight_rows=hl),
        Image(_gel_chart(a), "Longest pause before a gel-breaking start crosses a limit, by bit depth.", 6.0),
    ]))
    secs.append(Section("Actions", [Steps(gel_steps(a) + [
        "Measure 10-s, 10-min and 30-min gels on every mud check; recompute this sheet when they change.",
    ], start=1)]))
    secs.append(Section("Assumptions and warnings", [Bullets(list(a["warnings"]))]))
    secs.append(Section("Approval", [SignOff(["Drilling engineer", "Mud engineer", "Drilling superintendent"])]))
    lim = _gel_limits(a)
    hl_ = [("Standpipe to break circulation", f"{_f(b['spp_psi'])} psi"),
           ("Bottomhole rise on breaking", f"{_f(b['bit_gel_psi'])} psi"),
           ("Longest pause before pulling", fmt_minutes(lim["pull"]["pull_t_max_min"])),
           ("Longest static before circulating", fmt_minutes(lim["pump"]["pump_t_max_min"]))]
    return _with_highlights(hl_, f"Gel breaking: {case.name}", "Gel-breaking pressures and pause limits", _meta(case, "Gel breaking"),
                    secs)


# --- Q7: managed pressure drilling ----------------------------------------------------------------

def _sbp_chart(a: dict) -> bytes:
    import matplotlib

    from wellsim.reports import style as _S

    _S.apply_mpl()
    import matplotlib.pyplot as plt

    rows = a["rows"]
    y = [r["bit_md"] for r in rows]
    fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=150)
    ax.fill_betweenx(y, [max(r["static_lo"], 0.0) for r in rows], [r["static_hi"] for r in rows], color="#E3EEFB",
                     label="open-hole SBP window at rest")
    ax.plot([r["sbp_static"] for r in rows], y, "o-", color="#257DE0", label="hold at rest (connection)")
    ax.plot([r["sbp_circ"] for r in rows], y, "s--", color="#F47230", label=f"circulating {a['pump_rate_gpm']:g} gpm")
    ax.plot([r["sbp_strip"] for r in rows], y, "^-", color="#00B894",
            label=f"stripping {a['strip_speed_ft_min']:g} ft/min")
    if a["rcd_dynamic"] is not None:
        ax.axvline(a["rcd_dynamic"], color="#DC3C3D", ls=":", lw=1.2, label=f"RCD dynamic {a['rcd_dynamic']:g} psi")
    if a["rcd_static"] is not None:
        ax.axvline(a["rcd_static"], color="#5B6675", ls=":", lw=1.2, label=f"RCD static {a['rcd_static']:g} psi")
    ax.axvline(a["min_sbp"], color="#8A94A3", ls="-.", lw=1.0, label=f"choke minimum {a['min_sbp']:g} psi")
    ax.invert_yaxis()
    ax.set_xlim(left=0.0)
    ax.set_xlabel("Surface back pressure, psi")
    ax.set_ylabel("Bit depth, ft MD")
    ax.grid(alpha=0.3)
    _S.finish(ax)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return buf.getvalue()


def mpd_steps(a: dict, mud_density: float) -> list[str]:
    """Q7: the MPD connection, stripping and cap steps from mpd.analysis()."""
    conn = a["connection"]
    bot = a["rows"][0]
    out = [f"Drilling at {a['pump_rate_gpm']:g} gpm: hold {_f(conn[0]['sbp_set'])} psi SBP; the pressure at the "
           f"control point ({_f(a['control_md'])} ft MD) is then {a['target_emw']:.2f} ppg EMW."]
    ramp = ", ".join(f"{s['rate_gpm']:g} gpm {_f(s['sbp_set'])} psi" for s in conn)
    out.append(f"Connection: ramp the pumps down in steps and raise the SBP with them ({ramp}). Hold "
               f"{_f(max(bot['sbp_static'], 0.0))} psi with the pumps off. Flow-check on the trip tank and the "
               "flow meter before breaking the connection.")
    g = a["gel_start"]
    if g is not None:
        out.append(f"After the connection ({g['t_min']:g} min), back the SBP off to {_f(g['sbp_start'])} psi BEFORE "
                   f"the pumps start: breaking the gel adds about {_f(g['gel_ctrl_psi'])} psi at the control point. "
                   "Then ramp up through the same steps in reverse.")
    worst = min(a["rows"], key=lambda r: r["v_cbhp_ft_min"])
    out.append(f"Stripping out: at rest hold the static SBP from the table; while the pipe moves the choke adds the "
               f"swab (about {_f(bot['sbp_strip'] - max(bot['sbp_static'], 0.0))} psi at {a['strip_speed_ft_min']:g} "
               f"ft/min with the bit on bottom). Do not exceed {worst['v_cbhp_ft_min']:.0f} ft/min average (tightest "
               f"at {_f(worst['bit_md'])} ft MD).")
    if min(r["v_fixed_ft_min"] for r in a["rows"]) < 1.0:
        out.append("If the choke cannot follow the pipe (manual control), DO NOT strip: with the SBP held at its static "
                   "value the mud's yield stress swabs the open hole below pore pressure plus the trip margin at any "
                   "speed.")
    c = a["cap"]
    if c is not None and c["ok"]:
        f = c["fills"][c["recommended"]]
        fill = "cap-weight mud" if c["recommended"] == "cap" else f"the {mud_density:g} ppg active mud"
        if f.get("needed"):
            out.append(f"At {_f(c['spot_md'])} ft MD spot {f['volume_bbl']:.0f} bbl of {c['cap_density']:g} ppg cap, "
                       f"balanced in the annulus ({f['annulus_bbl']:.0f} bbl) and the string from surface to {_f(f['h_in_md'])} ft MD. Bleed the SBP "
                       "to zero in steps while watching the trip tank, flow-check, then remove the RCD element.")
            out.append(f"Pull the rest of the string keeping the hole full with {fill}. The cap holds "
                       f"{_f(f['dp_min'])} to {_f(f['dp_max'])} psi over the mud column through the pull (needed "
                       f"{_f(c['dp_req'])}, fracture allows {_f(c['dp_max'])}).")
    elif c is not None:
        out.append(f"HOLD: no {c['cap_density']:g} ppg cap works at {_f(c['spot_md'])} ft MD ({c['reason']}). Keep "
                   "the RCD and the SBP on, and re-plan the cap (weight, stages) or displace the well.")
    return out


def mpd_sheet(case, a: dict) -> Document:
    """Q7: the MPD sheet: SBP schedule, connection ramp, stripping speeds and the heavy cap."""
    dr = case.drilling
    tr = dr.trip
    secs: list[Section] = []
    secs.append(Section("Purpose and scope", [
        Para("Managed pressure drilling with surface back pressure (SBP) on a rotating control device: the SBP that "
             "holds a constant pressure at the control point with the pumps on, on connections and while stripping out "
             f"of hole, every open-hole point kept between the pore pressure plus {tr.swab_margin:g} ppg and the "
             f"fracture pressure less {tr.surge_margin:g} ppg, and the heavy cap that replaces the SBP before the RCD "
             "element comes off."),
        Callout("note", TEMPLATE_NOTE),
    ]))
    mr = a["mud_range"]
    data = [
        ["Mud weight", f"{dr.mud.density:.2f} ppg"],
        ["Control point", f"{_f(a['control_md'])} ft MD, {_f(a['control_tvd'])} ft TVD"],
        ["Target at the control point", f"{a['target_emw']:.2f} ppg EMW ({_f(a['p_target_psia'] - 14.696)} psig); "
         f"pore {a['control_pore_emw']:.2f}, fracture {a['control_frac_emw']:.2f}"],
        ["Drilling rate", f"{a['pump_rate_gpm']:g} gpm"],
        ["Choke minimum SBP", f"{a['min_sbp']:g} psi"],
        ["RCD rating static / dynamic", f"{_f(a['rcd_static'], none='not given')} / "
         f"{_f(a['rcd_dynamic'], none='not given')} psi"],
        ["Planned stripping speed", f"{a['strip_speed_ft_min']:g} ft/min average"],
        ["MPD mud weight range at TD", f"{_f(mr['lightest'], '.2f')} to {_f(mr['heaviest'], '.2f')} ppg "
         "(RCD rating to choke minimum)"],
    ]
    secs.append(Section("MPD data", [Table(["Item", "Value"], data, widths=[2.4, 4.2])]))
    crow = [[f"{s['rate_gpm']:g}", _f(s["sbp_set"]), f"{s['bhp_emw']:.2f}", _f(s["pore_margin_psi"]),
             _f(s["frac_margin_psi"]), "yes" if s["ok"] else "NO"] for s in a["connection"]]
    blocks = [Para("SBP for each pump-rate step with the bit on bottom; the pressure at the control point stays on "
                   "target. Ramp down in this order; ramp up in reverse."),
              Table(["Pump, gpm", "SBP, psi", "BHP, ppg", "Pore margin, psi", "Frac margin, psi", "OK"], crow,
                    widths=[1, 1, 1, 1.2, 1.2, 0.6],
                    highlight_rows=[i for i, s in enumerate(a["connection"]) if not s["ok"]])]
    g = a["gel_start"]
    if g is not None:
        blocks.append(Para(f"Breaking circulation after a {g['t_min']:g}-min connection (gel {g['tau']:.1f} lbf/100 ft2"
                           f"{', extrapolated' if g['extrapolated'] else ''}): {_f(g['gel_ctrl_psi'])} psi at the "
                           f"control point; start the pumps at {_f(g['sbp_start'])} psi SBP. Smallest fracture margin "
                           f"{_f(g['frac_margin_psi'])} psi at {_f(g['worst_md'])} ft MD."))
    secs.append(Section("Connection schedule", blocks))
    rows, hl = [], []
    for i, r in enumerate(a["rows"]):
        if not (r["static_ok"] and r["strip_ok"]):
            hl.append(i)
        rows.append([_f(r["bit_md"]), _f(r["sbp_static"]), f"{_f(max(r['static_lo'], 0.0))}-{_f(r['static_hi'])}",
                     _f(r["sbp_circ"]), _f(r["sbp_strip"]), f"{r['v_cbhp_ft_min']:.0f}", f"{r['v_fixed_ft_min']:.0f}"])
    secs.append(Section("SBP by bit depth and stripping out", [
        Para(f"At rest the SBP holds the target; the open-hole window is the range any SBP must stay in. Stripping SBP "
             f"is at {a['strip_speed_ft_min']:g} ft/min with the choke compensating the swab. Max speeds are averages "
             f"(peak / {a['peak_factor']:g}): with the choke compensating, and with it fixed at the static SBP. Shaded "
             "rows fail."),
        Table(["Bit, ft MD", "At rest, psi", "Window, psi", "Circ., psi", "Strip, psi", "Max CBHP, ft/min",
               "Max fixed, ft/min"], rows, widths=[0.9, 0.9, 1.1, 0.9, 0.9, 1.0, 1.0], highlight_rows=hl),
        Image(_sbp_chart(a), "SBP against bit depth: at rest, circulating, stripping, and the limits.", 6.0),
    ]))
    c = a["cap"]
    if c is not None:
        cr = []
        for k in ("cap", "base"):
            f = c["fills"][k]
            cr.append([("cap-weight mud" if k == "cap" else "active mud") + (" (recommended)" if k == c["recommended"]
                                                                             else ""),
                       _f(f.get("h_in_md")), _f(f.get("volume_bbl")), _f(f.get("dp_in")), _f(f.get("dp_out")),
                       "yes" if f.get("ok") else "NO"])
        cb = [Para(f"{c['cap_density']:g} ppg cap spotted with the bit at {_f(c['spot_md'])} ft MD. Needed over the "
                   f"mud column: {_f(c['dp_req'])} psi (the lower bound of the static SBP); allowed: {_f(c['dp_max'])} "
                   "psi. The pipe comes out wet through the float; base mud below the cap is conserved."),
              Table(["Hole kept full with", "Cap to, ft MD", "Spotted, bbl", "Pipe in, psi", "Pipe out, psi", "OK"], cr,
                    widths=[1.8, 1, 1, 1, 1, 0.6])]
        for k in ("cap", "base"):
            f = c["fills"][k]
            if f.get("reason") and not f.get("ok"):
                cb.append(Callout("warning", f"Filling with {'cap-weight' if k == 'cap' else 'active'} mud: "
                                  f"{f['reason']}."))
        secs.append(Section("Heavy cap", cb))
    errs = [f["text"] for f in a["flags"] if f["level"] == "error"]
    warn = [f["text"] for f in a["flags"] if f["level"] != "error"]
    comp = [Callout("warning", t) for t in errs] + ([Bullets(warn)] if warn else [])
    secs.append(Section("Complications", comp or [Para("None found at the stated settings.")]))
    secs.append(Section("Actions", [Steps(mpd_steps(a, dr.mud.density) + [
        "Recompute this sheet after any change of mud weight, rheology, pump rate or pore / fracture estimate.",
    ], start=1)]))
    secs.append(Section("Assumptions and warnings", [Bullets(list(a["warnings"]))]))
    secs.append(Section("Approval", [SignOff(["Drilling engineer", "MPD supervisor", "Drilling superintendent"])]))
    slow = min(a["rows"], key=lambda r: r["v_cbhp_ft_min"])
    hl_ = [(f"SBP drilling, {a['pump_rate_gpm']:g} gpm", f"{_f(a['connection'][0]['sbp_set'])} psi"),
           ("SBP on connection", f"{_f(max(a['rows'][0]['sbp_static'], 0.0))} psi"),
           ("Max stripping speed", f"{_f(slow['v_cbhp_ft_min'])} ft/min")]
    if c is not None and c["ok"] and c["fills"][c["recommended"]].get("needed"):
        hl_.append(("Heavy cap", f"{_f(c['fills'][c['recommended']]['volume_bbl'])} bbl of {c['cap_density']:g} ppg"))
    else:
        hl_.append(("SBP window at rest", f"{_f(max(a['rows'][0]['static_lo'], 0.0))} to {_f(a['rows'][0]['static_hi'])} psi"))
    return _with_highlights(hl_, f"Managed pressure drilling: {case.name}", "Surface back pressure and stripping schedule",
                            _meta(case, "MPD"), secs)
