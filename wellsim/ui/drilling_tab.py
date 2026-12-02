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
        st.markdown("**Drillstring stretch in the transient model** (empty boxes use the defaults)")
        sdd = dr.get("string_dynamics") or {}
        SDM = S.StringDynamics
        s1, s2, s3, s4 = st.columns(4)
        with s1:
            sd_el = st.toggle("Elastic drillstring", value=sdd.get("elastic", True), key=f"dr.sd_el.{rev}",
                              help=F.field_help(SDM, "elastic"))
        with s2:
            sd_fc = F.num(SDM, "sd", sdd, "friction_cased", "Friction factor, cased", optional=True, fmt="%.2f")
        with s3:
            sd_fo = F.num(SDM, "sd", sdd, "friction_open", "Friction factor, open hole", optional=True, fmt="%.2f")
        with s4:
            sd_e = F.num(SDM, "sd", sdd, "youngs_modulus", "Young's modulus, psi", optional=True, fmt="%.3g")
        st.markdown("**Kick tolerance** (empty boxes use the defaults, listed as warnings)")
        kk = dr.get("kick") or {}
        KS = S.KickSettings
        k1, k2, k3, k4 = st.columns(4)
        with k1:
            k_int = F.num(KS, "kick", kk, "intensity", "Kick intensity, ppg", optional=True, fmt="%.2f")
        with k2:
            k_sg = F.num(KS, "kick", kk, "gas_sg", "Influx gas gravity", optional=True, fmt="%.2f")
        with k3:
            k_mg = F.num(KS, "kick", kk, "safety_margin", "Margin below fracture, ppg", optional=True, fmt="%.2f")
        with k4:
            k_sr = F.num(KS, "kick", kk, "surface_rating", "Surface rating (BOP / wellhead), psi", optional=True)
        st.markdown("**Gel strengths and pauses** (gels in lbf/100 ft2; leave empty if not measured)")
        gs = dr.get("gel") or {}
        GS, DM = S.GelSettings, S.DrillingMud
        g1, g2, g3, g4, g5 = st.columns(5)
        with g1:
            gel10s = F.num(DM, "mud", mud, "gel_10s", "10-s gel", optional=True, fmt="%.1f")
        with g2:
            gel10m = F.num(DM, "mud", mud, "gel_10min", "10-min gel", optional=True, fmt="%.1f")
        with g3:
            gel30m = F.num(DM, "mud", mud, "gel_30min", "30-min gel", optional=True, fmt="%.1f")
        with g4:
            g_slips = F.num(GS, "gel", gs, "slips_time", "Slips time, min", optional=True, fmt="%.1f")
        with g5:
            g_static = F.num(GS, "gel", gs, "static_time", "Static before circulating, min", optional=True, fmt="%.0f")
        st.markdown("**Managed pressure drilling** (surface back pressure on a rotating control device)")
        mp = dr.get("mpd") or {}
        MS = S.MPDSettings
        mp_on = st.toggle("Plan MPD", value=bool(dr.get("mpd")), key=f"dr.mp_on.{rev}")
        m1, m2, m3, m4 = st.columns(4)
        with m1:
            mp_q = F.num(MS, "mpd", mp, "pump_rate", "Drilling rate, gpm", optional=True)
            mp_t = F.num(MS, "mpd", mp, "target_emw", "Target, ppg EMW", optional=True, fmt="%.2f")
            mp_c = F.num(MS, "mpd", mp, "control_md", "Control point, ft MD (TD)", optional=True)
        with m2:
            mp_min = F.num(MS, "mpd", mp, "min_sbp", "Choke minimum SBP, psi", optional=True)
            mp_rs = F.num(MS, "mpd", mp, "rcd_static_rating", "RCD static rating, psi", optional=True)
            mp_rd = F.num(MS, "mpd", mp, "rcd_dynamic_rating", "RCD dynamic rating, psi", optional=True)
        with m3:
            mp_v = F.num(MS, "mpd", mp, "strip_speed", "Stripping speed, ft/min", optional=True)
            mp_n = F.num(MS, "mpd", mp, "ramp_steps", "Connection ramp steps", optional=True, fmt="%d")
        with m4:
            mp_cd = F.num(MS, "mpd", mp, "cap_density", "Heavy cap, ppg", optional=True, fmt="%.2f")
            mp_cs = F.num(MS, "mpd", mp, "cap_spot_md", "Spot cap at, ft MD (shoe)", optional=True)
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
        st.markdown("**Downhole mud: temperature, density and rheology against pressure and temperature**")
        mt = dr.get("temperature") or {}
        pvt = (mud.get("pvt") or {})
        rheo_sets = mud.get("rheology_sets") or []
        d1, d2, d3, d4 = st.columns(4)
        with d1:
            t_on = st.toggle("Downhole temperature profile", value=bool(dr.get("temperature")), key=f"dr.t_on.{rev}")
            t_surf = st.number_input("Surface temperature, degF", value=float(mt.get("surface", 70.0)), key=f"dr.ts.{rev}")
            t_bh = st.number_input("Static bottomhole temperature, degF", value=mt.get("bottomhole"),
                                   placeholder="BHT", key=f"dr.tb.{rev}")
        with d2:
            pmode = st.segmented_control(
                "Density downhole", ["constant", "compositional", "table"], default=pvt.get("mode", "constant"),
                format_func=lambda x: {"constant": "Constant", "compositional": "From retort",
                                       "table": "Lab table"}[x], key=f"dr.pmode.{rev}") or "constant"
            t_ref = st.number_input("Mud weight measured at, degF", value=mud.get("reference_temperature"),
                                    placeholder="surface T", key=f"dr.tref.{rev}")
            t_rh = st.number_input("Main viscometer readings at, degF", value=mud.get("rheology_temperature"),
                                   placeholder="as mud weight", key=f"dr.trh.{rev}")
        with d3:
            fo = st.number_input("Retort oil, fraction", 0.0, 0.99, float(pvt.get("oil_fraction", 0.0)), 0.01,
                                 key=f"dr.fo.{rev}")
            fw = st.number_input("Retort water, fraction", 0.0, 0.99, float(pvt.get("water_fraction", 0.0)), 0.01,
                                 key=f"dr.fw.{rev}")
            sal = st.number_input("Water-phase salinity, ppm", 0.0, 400000.0, float(pvt.get("water_salinity", 0.0)),
                                  5000.0, key=f"dr.sal.{rev}")
        with d4:
            osg = st.number_input("Base-oil SG", value=pvt.get("base_oil_sg"), placeholder="0.80", key=f"dr.osg.{rev}")
            oc = st.number_input("Base-oil compressibility, 1/psi", value=pvt.get("base_oil_compressibility"),
                                 placeholder="5e-6", format="%.2e", key=f"dr.oc.{rev}")
            oa = st.number_input("Base-oil expansion, 1/degF", value=pvt.get("base_oil_expansion"),
                                 placeholder="4.5e-4", format="%.2e", key=f"dr.oa.{rev}")
        e1, e2 = st.columns(2)
        with e1:
            st.caption("Lab density table (mode 'Lab table'): pressure psia, temperature degF, density ppg")
            dtab = F.table("dens_table", pvt.get("table") or [], {
                "pressure": st.column_config.NumberColumn("p, psia", format="%.0f"),
                "temperature": st.column_config.NumberColumn("T, degF", format="%.0f"),
                "density": st.column_config.NumberColumn("Density, ppg", format="%.3f"),
            }, height=180)
        with e2:
            st.caption("Viscometer readings at other temperatures (interpolated in temperature)")
            rs_rows = [{"temperature": r["temperature"], **{f"r{k}": v for k, v in r["fann"].items()}} for r in rheo_sets]
            rcols = {"temperature": st.column_config.NumberColumn("T, degF", format="%.0f")}
            rcols.update({f"r{k}": st.column_config.NumberColumn(f"{k} rpm", format="%.1f") for k in (600, 300, 200, 100, 6, 3)})
            rsets = F.table("rheo_sets", rs_rows, rcols, height=180)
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
                kick = {k: v for k, v in {"intensity": k_int, "gas_sg": k_sg, "safety_margin": k_mg,
                                             "surface_rating": k_sr}.items()
                        if v is not None}
                if kick:
                    case["drilling"]["kick"] = kick
                sdyn = {k: v for k, v in {"friction_cased": sd_fc, "friction_open": sd_fo,
                                          "youngs_modulus": sd_e}.items() if v is not None}
                if not sd_el:
                    sdyn["elastic"] = False
                if sdyn:
                    case["drilling"]["string_dynamics"] = sdyn
                for k, v in (("gel_10s", gel10s), ("gel_10min", gel10m), ("gel_30min", gel30m)):
                    if v is not None:
                        m[k] = v
                gset = {k: v for k, v in {"slips_time": g_slips, "static_time": g_static}.items() if v is not None}
                if gset:
                    case["drilling"]["gel"] = gset
                if ecc > 0.0 or "eccentricity" in dr:
                    case["drilling"]["eccentricity"] = ecc
                if t_on and t_bh is not None:
                    case["drilling"]["temperature"] = {"surface": t_surf, "bottomhole": t_bh}
                m["reference_temperature"] = t_ref
                m["rheology_temperature"] = t_rh
                sets = []
                for r in rsets:
                    if r.get("temperature") is None:
                        continue
                    readings = {int(k[1:]): float(v) for k, v in r.items() if k.startswith("r") and v is not None}
                    if readings:
                        sets.append({"temperature": r["temperature"], "fann": readings})
                m["rheology_sets"] = sets or None
                if pmode != "constant":
                    pv_ = {"mode": pmode, "oil_fraction": fo, "water_fraction": fw, "water_salinity": sal}
                    for k, v in (("base_oil_sg", osg), ("base_oil_compressibility", oc), ("base_oil_expansion", oa)):
                        if v is not None:
                            pv_[k] = v
                    if pmode == "table":
                        pv_["table"] = [r for r in dtab if None not in (r.get("pressure"), r.get("temperature"),
                                                                        r.get("density"))]
                    m["pvt"] = pv_
                if mp_on:
                    case["drilling"]["mpd"] = {k: v for k, v in {
                        "pump_rate": mp_q if mp_q is not None else 400.0, "target_emw": mp_t, "control_md": mp_c,
                        "min_sbp": mp_min, "rcd_static_rating": mp_rs, "rcd_dynamic_rating": mp_rd,
                        "strip_speed": mp_v, "ramp_steps": int(mp_n) if mp_n is not None else None,
                        "cap_density": mp_cd, "cap_spot_md": mp_cs,
                    }.items() if v is not None}
                if bk_on:
                    case["drilling"]["backream"] = {k: v for k, v in {
                        "pump_rate": bq if bq is not None else 400.0, "rpm": brpm if brpm is not None else 60.0,
                        "pull_speed": bv if bv is not None else 15.0, "cuttings_concentration": bconc,
                        "cuttings_diameter": bd, "cuttings_sg": bsg, "rotation_ecd_increase": brot,
                    }.items() if v is not None}
            apply(case, "Drilling")
