"""The Drilling tab of the case builder: mud, pore / fracture window, drillstring, bit, trip settings."""

from __future__ import annotations

import streamlit as st

from wellsim.cases import schema as S
from wellsim.ui import forms as F

DEFAULT_FANN = {600: 50, 300: 32, 200: 25, 100: 17, 6: 6, 3: 5}


def render(case: dict, apply) -> None:
    dr = case.get("drilling") or {}
    mud = dr.get("mud") or {"density": 10.0, "fann": DEFAULT_FANN}
    trip = dr.get("trip") or {}
    bit = dr.get("bit") or {}
    TS = S.TripSettings
    rev = st.session_state.case_rev
    with st.form("f_drill", border=False):
        on = st.toggle("This case has a drilling block (mud, window, drillstring)", value=bool(case.get("drilling")),
                       key=f"dr.on.{rev}")
        c1, c2 = st.columns(2)
        with c1:
            st.markdown("**Mud**")
            dens = st.number_input("Mud weight, ppg", value=float(mud.get("density", 10.0)), step=0.1,
                                   key=f"dr.dens.{rev}")
            rmode = st.segmented_control(
                "Rheology", ["fann", "bingham"], default="fann" if mud.get("fann") else "bingham",
                format_func=lambda x: {"fann": "Viscometer readings", "bingham": "PV / YP"}[x], key=f"dr.rmode.{rev}",
            ) or "fann"
            fann_rows = [{"rpm": int(k), "dial": float(v)} for k, v in (mud.get("fann") or DEFAULT_FANN).items()]
            fann = F.table("fann", fann_rows, {
                "rpm": st.column_config.NumberColumn("rpm", format="%d"),
                "dial": st.column_config.NumberColumn("Dial, lbf/100ft2", format="%.1f"),
            }, height=250)
            pv = st.number_input("PV, cp (PV / YP mode)", value=mud.get("pv"), placeholder="PV", key=f"dr.pv.{rev}")
            yp = st.number_input("YP, lbf/100 ft2 (PV / YP mode)", value=mud.get("yp"), placeholder="YP",
                                 key=f"dr.yp.{rev}")
            fit = st.segmented_control(
                "Herschel-Bulkley fit", ["api", "least_squares"], default=mud.get("fit", "api"),
                format_func=lambda x: {"api": "API three-point", "least_squares": "Least squares"}[x],
                key=f"dr.fit.{rev}",
            ) or "api"
        with c2:
            st.markdown("**Pore and fracture window** (ppg EMW by TVD)")
            window = F.table("window", dr.get("window") or [{"tvd": 0.0, "pore_emw": 8.6, "frac_emw": 12.0}], {
                "tvd": st.column_config.NumberColumn("TVD, ft", format="%.0f"),
                "pore_emw": st.column_config.NumberColumn("Pore, ppg", format="%.2f"),
                "frac_emw": st.column_config.NumberColumn("Fracture, ppg", format="%.2f"),
            }, height=250)
            st.markdown("**Bit**")
            flt = st.toggle("Float valve in the string", value=bit.get("float_valve", True), key=f"dr.float.{rev}")
            tfa = st.number_input("Bit TFA, in2", value=bit.get("tfa"), placeholder="none", key=f"dr.tfa.{rev}")
        st.markdown("**Drillstring, from the bit upward** (leave the top component's length empty to reach surface)")
        string = F.table("dstring", dr.get("string") or [
            {"name": "BHA", "length": 500.0, "od": 6.5, "id": 2.8125},
            {"name": "drillpipe", "length": None, "od": 5.0, "id": 4.276, "tool_joint_od": 6.625,
             "tool_joint_length": 1.5, "joint_length": 31.0}], {
            "name": st.column_config.TextColumn("Component"),
            "length": st.column_config.NumberColumn("Length, ft", format="%.0f"),
            "od": st.column_config.NumberColumn("OD, in", format="%.3f"),
            "id": st.column_config.NumberColumn("ID, in", format="%.3f"),
            "tool_joint_od": st.column_config.NumberColumn("TJ OD, in", format="%.3f"),
            "tool_joint_length": st.column_config.NumberColumn("TJ length, ft", format="%.1f"),
            "joint_length": st.column_config.NumberColumn("Joint, ft", format="%.1f"),
            "eccentricity": st.column_config.NumberColumn("Eccentricity (blank = well value)", format="%.2f",
                                                          min_value=0.0, max_value=0.99),
        })
        ecc = st.slider("Pipe eccentricity in the hole (0 = centred, near 1 = lying on the wall)", 0.0, 0.95,
                        float(dr.get("eccentricity", 0.0)), 0.05, key=f"dr.ecc.{rev}",
                        help=F.field_help(S.Drilling, "eccentricity") + ". A stabilised BHA is usually near 0; "
                        "drillpipe in deviated hole lies on the low side (0.7 to 0.9).")
        st.markdown("**Trip settings** (empty boxes use the defaults, which the result lists as warnings)")
        t1, t2, t3, t4 = st.columns(4)
        with t1:
            swm = F.num(TS, "trip", trip, "swab_margin", "Swab margin, ppg", optional=True, fmt="%.2f")
            sgm = F.num(TS, "trip", trip, "surge_margin", "Surge margin, ppg", optional=True, fmt="%.2f")
        with t2:
            pf = F.num(TS, "trip", trip, "peak_factor", "Peak / average speed", optional=True, fmt="%.2f")
            stand = F.num(TS, "trip", trip, "stand_length", "Stand length, ft", optional=True)
        with t3:
            pps = F.num(TS, "trip", trip, "practical_pull_speed", "Practical pull speed, ft/min", optional=True)
            qmax = F.num(TS, "trip", trip, "max_pump_rate", "Max pump rate, gpm", optional=True)
        with t4:
            stn = F.num(TS, "trip", trip, "station_interval", "Station interval, ft", optional=True)
        st.markdown("**Backreaming** (pumping, rotating and pulling together)")
        bk = dr.get("backream") or {}
        BS = S.BackreamSettings
        bk_on = st.toggle("Analyse backreaming", value=bool(dr.get("backream")), key=f"dr.bk_on.{rev}")
        b1, b2, b3, b4 = st.columns(4)
        with b1:
            bq = F.num(BS, "bk", bk, "pump_rate", "Pump rate, gpm", optional=True)
            brpm = F.num(BS, "bk", bk, "rpm", "Rotary speed, rpm", optional=True)
        with b2:
            bv = F.num(BS, "bk", bk, "pull_speed", "Pulling speed, ft/min", optional=True)
            bconc = F.num(BS, "bk", bk, "cuttings_concentration", "Cuttings load, vol fraction", optional=True,
                          fmt="%.3f")
        with b3:
            bd = F.num(BS, "bk", bk, "cuttings_diameter", "Cuttings size, in", optional=True, fmt="%.3f")
            bsg = F.num(BS, "bk", bk, "cuttings_sg", "Cuttings SG", optional=True, fmt="%.2f")
        with b4:
            brot = F.num(BS, "bk", bk, "rotation_ecd_increase", "Measured rotation ECD rise, ppg", optional=True,
                         fmt="%.2f")
        if st.form_submit_button("Apply", icon=":material/check:", type="primary"):
            if not on:
                case["drilling"] = None
            else:
                m = {"density": dens, "fit": fit}
                if rmode == "fann":
                    m["fann"] = {int(r["rpm"]): float(r["dial"]) for r in fann if r.get("rpm") is not None}
                else:
                    m.update({"pv": pv, "yp": yp})
                for comp in string:
                    for k in ("tool_joint_od", "tool_joint_length", "joint_length", "eccentricity"):
                        if comp.get(k) is None:
                            comp.pop(k, None)
                t = {k: v for k, v in {"swab_margin": swm, "surge_margin": sgm, "peak_factor": pf,
                                       "stand_length": stand, "practical_pull_speed": pps, "max_pump_rate": qmax,
                                       "station_interval": stn}.items() if v is not None}
                case["drilling"] = {"mud": m, "window": window, "string": string,
                                    "bit": {"float_valve": flt, "tfa": tfa}, "trip": t}
                if ecc > 0.0 or "eccentricity" in dr:
                    case["drilling"]["eccentricity"] = ecc
                if bk_on:
                    case["drilling"]["backream"] = {k: v for k, v in {
                        "pump_rate": bq if bq is not None else 400.0, "rpm": brpm if brpm is not None else 60.0,
                        "pull_speed": bv if bv is not None else 15.0, "cuttings_concentration": bconc,
                        "cuttings_diameter": bd, "cuttings_sg": bsg, "rotation_ecd_increase": brot,
                    }.items() if v is not None}
            apply(case, "Drilling")
