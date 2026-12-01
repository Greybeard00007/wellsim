import copy

import streamlit as st
import yaml

from wellsim.cases import schema as S
from wellsim.ui import drilling_tab
from wellsim.ui import forms as F
from wellsim.ui.state import validate

st.title("Build the case", anchor=False)
st.caption(
    "Canonical oilfield units throughout: psia, degF, ft, in, md, cp, ppg, stb/d, Mscf/d. "
    "Each section applies when you press its button; empty optional boxes mean the schema default, "
    "and the solver lists every default it used as a warning on the result."
)

case = copy.deepcopy(st.session_state.case)
_, errors = validate(case)
if errors:
    with st.container(border=True):
        st.markdown(":red[:material/error:] **The case does not validate yet**")
        for e in errors:
            st.markdown(f"- `{e}`")


def apply(new_case: dict, what: str) -> None:
    st.session_state.case = new_case
    _, errs = validate(new_case)
    if errs:
        st.toast(f"{what} applied, but the case has {len(errs)} problem(s)", icon=":material/warning:")
    else:
        st.toast(f"{what} applied", icon=":material/check:")
    st.rerun()


tabs = st.tabs(["Case", "Reservoir", "Fluid", "Well", "Exit and temperature", "Kill", "Drilling", "Advanced (YAML)"])

# --- case ------------------------------------------------------------------------------------
with tabs[0]:
    with st.form("f_case", border=False):
        name = st.text_input("Name", value=case.get("name", ""), key=f"case.name.{st.session_state.case_rev}")
        desc = st.text_area("Description", value=case.get("description", ""), height=80,
                            key=f"case.description.{st.session_state.case_rev}")
        notes = st.text_area("Notes and assumptions", value=case.get("notes", ""), height=80,
                             key=f"case.notes.{st.session_state.case_rev}")
        if st.form_submit_button("Apply", icon=":material/check:", type="primary"):
            case.update({"name": name or "unnamed", "description": desc, "notes": notes})
            apply(case, "Case details")

# --- reservoir -------------------------------------------------------------------------------
with tabs[1]:
    r = case["reservoir"]
    R = S.Reservoir
    with st.form("f_res", border=False):
        c1, c2, c3 = st.columns(3)
        with c1:
            st.markdown("**Pressure and temperature**")
            p = F.num(R, "res", r, "pressure", "Reservoir pressure, psia", step=50.0)
            t = F.num(R, "res", r, "temperature", "Reservoir temperature, degF", step=5.0)
            depth = F.num(R, "res", r, "depth_md", "Inflow node depth, ft MD", step=100.0)
            datum = F.num(R, "res", r, "datum_tvd", "Pressure datum, ft TVD", optional=True, step=100.0)
        with c2:
            st.markdown("**Rock and drainage**")
            h = F.num(R, "res", r, "net_pay", "Net pay, ft", step=5.0)
            k = F.num(R, "res", r, "permeability", "Permeability, md", step=10.0)
            rw = F.num(R, "res", r, "wellbore_radius", "Wellbore radius, ft", step=0.01, fmt="%.3f")
            re_ = F.num(R, "res", r, "drainage_radius", "Drainage radius, ft", step=100.0)
            phi = F.num(R, "res", r, "porosity", "Porosity, fraction", optional=True, step=0.01, fmt="%.3f")
        with c3:
            st.markdown("**Completion**")
            skin = F.num(R, "res", r, "skin", "Mechanical skin", step=1.0)
            hp = F.num(R, "res", r, "exposed_interval", "Open interval h_p, ft", optional=True, step=5.0)
            h1 = F.num(R, "res", r, "exposed_top_offset", "Top of open interval below top of zone, ft", step=5.0)
            kvkh = F.num(R, "res", r, "kv_kh", "kv/kh", optional=True, step=0.05, fmt="%.3f")
            beta = F.num(R, "res", r, "non_darcy_beta", "Gas non-Darcy beta override, 1/ft", optional=True,
                         fmt="%.4g")
            pi = F.num(R, "res", r, "productivity_index", "Oil productivity index override, stb/d/psi",
                       optional=True, step=1.0)
        if st.form_submit_button("Apply", icon=":material/check:", type="primary"):
            r.update({"pressure": p, "temperature": t, "depth_md": depth, "datum_tvd": datum, "net_pay": h,
                      "permeability": k, "wellbore_radius": rw, "drainage_radius": re_, "porosity": phi,
                      "skin": skin, "exposed_interval": hp, "exposed_top_offset": h1, "kv_kh": kvkh,
                      "non_darcy_beta": beta, "productivity_index": pi})
            apply(case, "Reservoir")

# --- fluid -----------------------------------------------------------------------------------
with tabs[2]:
    fl = case["fluid"]
    ftype = st.segmented_control(
        "Fluid", ["dry_gas", "black_oil"], default=fl["type"], key=f"fluid.type.{st.session_state.case_rev}",
        format_func=lambda x: {"dry_gas": "Gas (dry, optional water)", "black_oil": "Black oil"}[x],
    ) or fl["type"]
    if ftype != fl["type"]:
        st.info("Switching the fluid type starts that fluid from typical values; press Apply to keep it.",
                icon=":material/info:")
        fl = ({"type": "black_oil", "oil_api": 32.0, "gas_sg": 0.75, "gor": 600.0} if ftype == "black_oil"
              else {"type": "dry_gas", "gas_sg": 0.65})
    with st.form("f_fluid", border=False):
        if ftype == "dry_gas":
            G = S.DryGas
            c1, c2 = st.columns(2)
            with c1:
                st.markdown("**Gas**")
                sg = F.num(G, "dg", fl, "gas_sg", "Gas specific gravity (air = 1)", step=0.01, fmt="%.3f")
                n2 = F.num(G, "dg", fl, "n2", "N2, mole fraction", step=0.01, fmt="%.3f")
                co2 = F.num(G, "dg", fl, "co2", "CO2, mole fraction", step=0.01, fmt="%.3f")
                h2s = F.num(G, "dg", fl, "h2s", "H2S, mole fraction", step=0.01, fmt="%.3f")
            with c2:
                st.markdown("**Formation water (optional)**")
                liq = case.get("liquid") or {}
                li = case.get("liquid_inflow") or {}
                has_liq = st.toggle("The well also produces water", value=bool(case.get("liquid")),
                                    key=f"dg.has_liq.{st.session_state.case_rev}")
                L, LI = S.Liquid, S.LiquidInflow
                mode = F.choice(LI, "li", li, "mode", "Water inflow", ["wgr", "pi"],
                                fmt=lambda x: {"wgr": "Water-gas ratio", "pi": "Productivity index"}[x])
                wgr = F.num(LI, "li", li, "water_gas_ratio", "Water-gas ratio, bbl/MMscf", optional=True)
                jw = F.num(LI, "li", li, "productivity_index", "Water PI, stb/d/psi", optional=True)
                rho_l = F.num(L, "liq", liq, "rho_l", "Water density, ppg", optional=True, step=0.05)
                mu_l = F.num(L, "liq", liq, "mu_l", "Water viscosity, cp", optional=True, step=0.05)
                cp_l = F.num(L, "liq", liq, "cp_l", "Water heat capacity, Btu/(lbm degF)", optional=True)
                sig = F.num(L, "liq", liq, "sigma", "Gas-water surface tension, dyne/cm", optional=True)
                c_l = F.num(L, "liq", liq, "c_l", "Water speed of sound, ft/s", optional=True)
            if st.form_submit_button("Apply", icon=":material/check:", type="primary"):
                case["fluid"] = {"type": "dry_gas", "gas_sg": sg, "n2": n2, "co2": co2, "h2s": h2s,
                                 "condensate_yield": 0.0}
                if has_liq:
                    case["liquid"] = {"rho_l": rho_l if rho_l is not None else 8.6, "mu_l": mu_l or 0.5,
                                      "cp_l": cp_l or 1.0, "sigma": sig, "c_l": c_l}
                    case["liquid_inflow"] = ({"mode": "wgr", "water_gas_ratio": wgr if wgr is not None else 0.0}
                                             if mode == "wgr" else
                                             {"mode": "pi", "productivity_index": jw if jw is not None else 0.0})
                else:
                    case["liquid"] = None
                    case["liquid_inflow"] = None
                apply(case, "Fluid")
        else:
            B = S.BlackOil
            c1, c2, c3 = st.columns(3)
            with c1:
                st.markdown("**Oil and gas**")
                api = F.num(B, "bo", fl, "oil_api", "Oil gravity, degAPI", step=1.0)
                sg = F.num(B, "bo", fl, "gas_sg", "Gas specific gravity (air = 1)", step=0.01, fmt="%.3f")
                gor = F.num(B, "bo", fl, "gor", "Producing GOR, scf/stb", step=50.0)
                pb = F.num(B, "bo", fl, "bubble_point", "Bubble point, psia", optional=True, step=50.0)
            with c2:
                st.markdown("**Water**")
                wc = F.num(B, "bo", fl, "water_cut", "Water cut, fraction", step=0.05, fmt="%.3f",
                           min_value=0.0, max_value=0.99)
                sal = F.num(B, "bo", fl, "water_salinity", "Salinity, ppm TDS", step=5000.0)
                emul = F.choice(B, "bo", fl, "emulsion", "Oil-water emulsion", ["tight", "medium", "loose", "none"])
                inv = F.num(B, "bo", fl, "inversion_water_cut", "Emulsion inversion water cut", optional=True,
                            fmt="%.2f")
            with c3:
                st.markdown("**Separator and thermal**")
                psep = F.num(B, "bo", fl, "separator_pressure", "Separator pressure, psia", optional=True)
                tsep = F.num(B, "bo", fl, "separator_temperature", "Separator temperature, degF", optional=True)
                ocp = F.num(B, "bo", fl, "oil_cp", "Oil heat capacity, Btu/(lbm degF)", optional=True,
                            fmt="%.3f")
                cl = F.num(B, "bo", fl, "c_l", "Liquid speed of sound, ft/s", optional=True)
            st.markdown("**Correlations**")
            corr = case.setdefault("options", {}).setdefault("correlations", {})
            CC = S.Correlations
            cc1, cc2 = st.columns(2)
            with cc1:
                rs_pb = F.choice(CC, "corr", corr, "rs_pb", "Rs and bubble point", ["vasquez_beggs", "standing"])
            with cc2:
                bo_m = F.choice(CC, "corr", corr, "bo", "Oil formation volume factor", ["vasquez_beggs", "standing"])
            if st.form_submit_button("Apply", icon=":material/check:", type="primary"):
                case["fluid"] = {"type": "black_oil", "oil_api": api, "gas_sg": sg, "gor": gor, "water_cut": wc,
                                 "water_salinity": sal, "bubble_point": pb, "separator_pressure": psep,
                                 "separator_temperature": tsep, "oil_cp": ocp, "emulsion": emul,
                                 "inversion_water_cut": inv, "c_l": cl}
                case["liquid"] = None
                case["liquid_inflow"] = None
                corr.update({"rs_pb": rs_pb, "bo": bo_m})
                apply(case, "Fluid")

# --- well ------------------------------------------------------------------------------------
with tabs[3]:
    w = case["well"]
    W = S.Well
    with st.form("f_well", border=False):
        c1, c2 = st.columns([1, 2])
        with c1:
            td = F.num(W, "well", w, "total_depth_md", "Total depth, ft MD", step=100.0)
            fp = F.choice(S.Case, "case", case, "flow_path", "Flow path", ["no_string", "annulus", "drillstring", "tubing"],
                          fmt=lambda x: {"no_string": "Open casing / hole (no string)", "annulus": "Annulus",
                                         "drillstring": "Inside drillstring", "tubing": "Inside tubing"}[x])
            vertical = st.toggle("Vertical well (TVD = MD)", value=w.get("survey") is None,
                                 key=f"well.vertical.{st.session_state.case_rev}")
            st.markdown("**Formation strength at the casing shoe**")
            fs = w.get("formation_strength") or {}
            fs_kind = st.segmented_control(
                "Form", ["none", "lot_emw", "fracture_pressure"],
                default="lot_emw" if fs.get("lot_emw") is not None else
                ("fracture_pressure" if fs.get("fracture_pressure") is not None else "none"),
                format_func=lambda x: {"none": "Not given", "lot_emw": "LOT / FIT EMW",
                                       "fracture_pressure": "Fracture pressure"}[x],
                key=f"well.fs_kind.{st.session_state.case_rev}", label_visibility="collapsed",
            ) or "none"
            fs_val = st.number_input(
                "EMW, ppg  /  fracture pressure, psia", value=fs.get("lot_emw") or fs.get("fracture_pressure"),
                placeholder="value", key=f"well.fs_val.{st.session_state.case_rev}",
                help="The shoe is the bottom of the deepest 'casing' hole section. Used for the shoe-pressure "
                     "check during and after a dynamic kill.")
        with c2:
            st.markdown("**Survey** from surface: MD with inclination and azimuth (TVD by minimum curvature), "
                        "or MD with TVD only. Ignored for a vertical well.")
            survey = F.table("survey", w.get("survey") or [{"md": 0.0, "tvd": 0.0}, {"md": td, "tvd": td}], {
                "md": st.column_config.NumberColumn("MD, ft", min_value=0.0, format="%.1f"),
                "inc": st.column_config.NumberColumn("Inc, deg", min_value=0.0, max_value=120.0, format="%.2f"),
                "azi": st.column_config.NumberColumn("Azi, deg", min_value=0.0, max_value=359.99, format="%.2f"),
                "tvd": st.column_config.NumberColumn("TVD, ft (computed when Inc is given)", min_value=0.0,
                                                     format="%.1f"),
            }, height=220)
        st.markdown("**Hole: casing, liner and open hole** (contiguous from surface to TD)")
        hole = F.table("hole", w.get("hole"), {
            "top_md": st.column_config.NumberColumn("Top, ft MD", format="%.1f"),
            "bottom_md": st.column_config.NumberColumn("Bottom, ft MD", format="%.1f"),
            "id": st.column_config.NumberColumn("ID, in", format="%.3f"),
            "kind": st.column_config.SelectboxColumn("Kind", options=["casing", "liner", "open_hole"],
                                                     default="casing"),
            "roughness": st.column_config.NumberColumn("Roughness, in (blank = default)", format="%.5f"),
            "caliper": st.column_config.NumberColumn("Caliper, in (blank = gauge)", format="%.3f"),
        })
        st.markdown("**String: drillpipe or tubing** (contiguous from surface; leave empty for no string)")
        string = F.table("string", w.get("string"), {
            "top_md": st.column_config.NumberColumn("Top, ft MD", format="%.1f"),
            "bottom_md": st.column_config.NumberColumn("Bottom, ft MD", format="%.1f"),
            "od": st.column_config.NumberColumn("OD, in", format="%.3f"),
            "id": st.column_config.NumberColumn("ID, in", format="%.3f"),
            "roughness": st.column_config.NumberColumn("Roughness, in", format="%.5f"),
        })
        if st.form_submit_button("Apply", icon=":material/check:", type="primary"):
            for s in string:
                if s.get("roughness") is None:
                    s.pop("roughness", None)
            if any(r.get("inc") is not None for r in survey):
                for r in survey:  # recomputed by minimum curvature on validation
                    r["tvd"] = None
            for h_ in hole:
                if h_.get("caliper") is None:
                    h_.pop("caliper", None)
            w.update({
                "total_depth_md": td,
                "survey": None if vertical else survey,
                "hole": hole,
                "string": string or None,
                "formation_strength": (None if fs_kind == "none" or fs_val is None else {fs_kind: fs_val}),
            })
            case["flow_path"] = fp
            apply(case, "Well")

# --- exit and temperature --------------------------------------------------------------------
with tabs[4]:
    ex = case["exit"]
    tm = case["temperature"]
    E, T = S.Exit, S.TemperatureModel
    with st.form("f_exit", border=False):
        c1, c2 = st.columns(2)
        with c1:
            st.markdown("**Exit**")
            pamb = F.num(E, "exit", ex, "ambient_pressure", "Discharge pressure, psia", step=0.1)
            eid = F.num(E, "exit", ex, "exit_id", "Exit restriction ID, in", optional=True, fmt="%.3f")
            cd = F.num(E, "exit", ex, "cd", "Discharge coefficient", step=0.01, fmt="%.2f", min_value=0.3,
                       max_value=1.0)
        with c2:
            st.markdown("**Temperature**")
            model = F.choice(T, "temp", tm, "model", "Temperature model", ["adiabatic", "profile"],
                             fmt=lambda x: {"adiabatic": "Adiabatic energy balance (blowouts)",
                                            "profile": "Prescribed linear profile"}[x])
            jt = F.flag(T, "temp", tm, "sandface_jt", "Joule-Thomson throttle at the sandface")
            texit = F.num(T, "temp", tm, "exit_temperature", "Exit temperature (profile only), degF", optional=True)
        if st.form_submit_button("Apply", icon=":material/check:", type="primary"):
            ex.update({"ambient_pressure": pamb, "exit_id": eid, "cd": cd})
            tm.update({"model": model, "sandface_jt": jt, "exit_temperature": texit})
            apply(case, "Exit and temperature")

# --- kill ------------------------------------------------------------------------------------
with tabs[5]:
    dk = case.get("dynamic_kill") or {}
    K = S.DynamicKill
    with st.form("f_kill", border=False):
        on = st.toggle("Run a dynamic kill with this case", value=bool(case.get("dynamic_kill")),
                       key=f"kill.on.{st.session_state.case_rev}")
        c1, c2 = st.columns(2)
        with c1:
            rho_k = F.num(K, "dk", dk, "rho_k", "Kill-fluid density, ppg", optional=True, step=0.1)
            mu_k = F.num(K, "dk", dk, "mu_k", "Kill-fluid viscosity, cp (Newtonian)", optional=True)
            cp_k = F.num(K, "dk", dk, "cp_k", "Kill-fluid heat capacity, Btu/(lbm degF)", optional=True)
            z_inj = F.num(K, "dk", dk, "z_inj", "Injection depth, ft TVD (blank = sandface)", optional=True)
        with c2:
            rate = F.num(K, "dk", dk, "rate_bpm", "Also test this kill rate, bbl/min", optional=True)
            fmin = st.toggle("Find the minimum kill rate", value=dk.get("find_min_rate", True),
                             key=f"dk.find.{st.session_state.case_rev}", help=F.field_help(K, "find_min_rate"))
            sig_k = F.num(K, "dk", dk, "sigma", "Kill-fluid surface tension, dyne/cm", optional=True)
            c_k = F.num(K, "dk", dk, "c_k", "Kill-fluid speed of sound, ft/s", optional=True)
        st.caption("A relief well, Monte Carlo ranges and inverse-mode observations are edited on the "
                   "Advanced tab.")
        if st.form_submit_button("Apply", icon=":material/check:", type="primary"):
            if on:
                new = {"rho_k": rho_k if rho_k is not None else 12.0, "mu_k": mu_k if mu_k is not None else 1.0,
                       "cp_k": cp_k if cp_k is not None else 1.0, "z_inj": z_inj, "rate_bpm": rate,
                       "find_min_rate": fmin, "sigma": sig_k, "c_k": c_k}
                for keep in ("k_f",):
                    if keep in dk:
                        new[keep] = dk[keep]
                case["dynamic_kill"] = new
            else:
                case["dynamic_kill"] = None
                case["relief_well"] = None
            apply(case, "Kill")

# --- drilling ---
with tabs[6]:
    drilling_tab.render(case, apply)

# --- advanced --------------------------------------------------------------------------------
with tabs[7]:
    st.caption("The remaining blocks as YAML: relief_well, mc (Monte Carlo), observed (inverse mode), "
               "kill, and options (correlations, numerics). Leave a block as null to switch it off.")
    adv_keys = ["relief_well", "mc", "observed", "kill", "options"]
    adv = {k: case.get(k) for k in adv_keys}
    with st.form("f_adv", border=False):
        text = st.text_area("Advanced blocks", value=yaml.safe_dump(adv, sort_keys=False), height=420,
                            key=f"adv.text.{st.session_state.case_rev}", label_visibility="collapsed")
        if st.form_submit_button("Apply", icon=":material/check:", type="primary"):
            try:
                new = yaml.safe_load(text) or {}
                if not isinstance(new, dict):
                    raise ValueError("expected a mapping of block names")
                unknown = set(new) - set(adv_keys)
                if unknown:
                    raise ValueError(f"unknown blocks: {', '.join(sorted(unknown))}")
                for k in adv_keys:
                    if k in new:
                        case[k] = new[k]
                if case.get("options") is None:
                    case["options"] = {}
                apply(case, "Advanced blocks")
            except Exception as e:  # noqa: BLE001
                st.error(f"Not applied: {e}")
