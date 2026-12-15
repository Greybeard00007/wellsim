import json

import altair as alt
import numpy as np
import pandas as pd
import streamlit as st

from wellsim.core.constants import PSI_PER_PPG_FT
from wellsim.ui import views as V
from wellsim.ui.state import case_key

st.title("Transient surge and swab", anchor=False)
st.caption("What happens DURING a stand: the mud is compressible and has inertia, so pressure waves run up and "
           "down the hole and the pressure overshoots the steady-state value when the pipe or the pumps change "
           "speed. Solved by the method of characteristics with the exact steady friction at every instant.")

d = st.session_state.case
case = V.require_valid(d)
if case.drilling is None:
    st.info("Add a drilling block (mud, window, drillstring) on **Build the case > Drilling**.", icon=":material/info:")
    st.stop()
dr = case.drilling
td = case.well.total_depth_md

with st.form("tr_form"):
    c1, c2, c3 = st.columns(3)
    with c1:
        op = st.segmented_control("Operation", ["pull", "run", "pumps"], default="pull", key="tr_op",
                                  format_func=lambda x: {"pull": "Pull a stand", "run": "Run a stand",
                                                         "pumps": "Start the pumps"}[x]) or "pull"
        bit = st.number_input("Bit depth, ft MD", 100.0, float(td), float(td), 100.0, key="tr_bit")
    with c2:
        speed = st.number_input("Peak pipe speed, ft/min", 1.0, 1000.0, 90.0, 5.0, key="tr_v",
                                help="The peak, not the stand average")
        t_acc = st.number_input("Acceleration time, s", 0.1, 60.0, 3.0, 0.5, key="tr_ta")
        t_dec = st.number_input("Deceleration time, s", 0.1, 60.0, 3.0, 0.5, key="tr_td")
    with c3:
        q_gpm = st.number_input("Pump rate (start the pumps), gpm", 0.0, 3000.0,
                                float(dr.backream.pump_rate if dr.backream else 400.0), 25.0, key="tr_q")
        t_ramp = st.number_input("Pump ramp time, s", 0.1, 120.0, 10.0, 1.0, key="tr_tr")
        c_mud = st.number_input("Mud compressibility, 1/psi (blank = default)", value=None, format="%.2e",
                                placeholder="3e-6", key="tr_c")
        elastic = st.toggle("Elastic drillstring", value=dr.string_dynamics.elastic, key="tr_el",
                            help="The bit follows the block through stress waves in the steel; off = rigid string")
    go = st.form_submit_button("Simulate", type="primary", icon=":material/play_arrow:")

params = {"op": op, "bit": bit, "speed": speed, "t_acc": t_acc, "t_dec": t_dec, "q": q_gpm, "t_ramp": t_ramp,
          "c": c_mud, "elastic": elastic}
key = case_key({"well": d["well"], "drilling": d["drilling"]}, "transient|" + json.dumps(params, sort_keys=True))
st.session_state.setdefault("transients", {})
if go:
    from wellsim.core.hydraulics import surge, transient as T

    tr = dr.trip
    if op == "pumps":
        q = q_gpm / surge.GPM_PER_FT3S
        mo = T.MotionProfile(np.array([0.0, t_ramp, t_ramp + 60.0]), np.zeros(3), np.array([0.0, q, q]))
        steady_v, steady_q = 0.0, q
    else:
        v = speed / 60.0 * (1.0 if op == "pull" else -1.0)
        mo = T.trip_stand_motion(v, tr.stand_length, t_acc, t_dec, 10.0)
        steady_v, steady_q = v, 0.0
    with st.spinner("Simulating the pressure waves..."):
        try:
            res = T.simulate(case.well, dr, bit, mo, mud_compressibility=c_mud, elastic=elastic)
            hb = surge.mud_model(dr.mud)
            geom = surge.build_geometry(case.well, dr, bit)
            steady = surge.profile(case.well, dr, hb, geom, steady_v, steady_q, [p["md"] for p in res["points"]])
            st.session_state.transients[key] = {"ok": True, "res": res, "steady": steady}
        except Exception as e:  # noqa: BLE001
            st.session_state.transients[key] = {"ok": False, "error": f"{type(e).__name__}: {e}"}
rec = st.session_state.transients.get(key)
if rec is None:
    st.stop()
if not rec["ok"]:
    st.error(rec["error"], icon=":material/block:")
    st.stop()
res, steady = rec["res"], rec["steady"]
tr = dr.trip
pts = res["points"]
deep = max(pts, key=lambda p: p["md"])
shoe = min(pts, key=lambda p: abs(p["md"] - (case.well.shoe_md or 0.0)))
st_deep = max(steady.points, key=lambda p: p["md"])
dyn = deep["max_dp_psi"] if op != "pull" else deep["min_dp_psi"]
static_p = deep["emw"][0] * PSI_PER_PPG_FT * deep["tvd"] + 14.696  # t = 0: the column at rest
stdy_dp = st_deep["p_psia"] - static_p
over = (dyn / stdy_dp - 1.0) if stdy_dp else float("nan")
extreme_emw = deep["min_emw"] if op == "pull" else deep["max_emw"]
limit = (deep["pore_emw"] + tr.swab_margin) if op == "pull" else (deep["frac_emw"] - tr.surge_margin)
ok = extreme_emw >= limit if op == "pull" else extreme_emw <= limit
with st.container(horizontal=True):
    st.metric("Peak dynamic pressure at TD", V.fmt(dyn, "+,.0f", "psi"), border=True)
    st.metric("Steady-state value", V.fmt(stdy_dp, "+,.0f", "psi"), border=True)
    st.metric("Dynamic overshoot", V.fmt(100 * over, "+.0f", "%"), border=True,
              help="How far the transient peak exceeds the steady model at the same peak speed or rate")
    st.metric("Extreme EMW at TD", V.fmt(extreme_emw, ".2f", "ppg"), border=True,
              delta=("inside " if ok else "CROSSES ") + f"{limit:.2f} ppg limit", delta_color="off", delta_arrow="off")
    st.metric("Wave speed", V.fmt(res["wave_speed_ft_s"], ",.0f", "ft/s"), border=True)

rows = []
for p in pts:
    lab = "TD" if p is deep else ("shoe" if p is shoe else f"{p['md']:,.0f} ft MD")
    for tt, e in zip(res["t"][::5], p["emw"][::5]):
        rows.append({"Time, s": tt, "EMW, ppg": e, "Depth": lab})
tdf = pd.DataFrame(rows)
lims = pd.DataFrame([{"EMW, ppg": deep["pore_emw"] + tr.swab_margin, "Limit": "pore + margin at TD"},
                     {"EMW, ppg": deep["frac_emw"] - tr.surge_margin, "Limit": "fracture - margin at TD"}])
lines = alt.Chart(tdf).mark_line().encode(x="Time, s:Q", y=alt.Y("EMW, ppg:Q", scale=alt.Scale(zero=False)),
                                         color=alt.Color("Depth:N", legend=alt.Legend(orient="bottom", title=None)),
                                         tooltip=["Depth:N", alt.Tooltip("Time, s:Q", format=".2f"),
                                                  alt.Tooltip("EMW, ppg:Q", format=".3f")])
rules = alt.Chart(lims).mark_rule(strokeDash=[5, 4]).encode(y="EMW, ppg:Q", color=alt.value("#B03A2E"),
                                                           tooltip=["Limit:N", "EMW, ppg:Q"])
st.altair_chart((lines + rules).properties(height=420))
mo = res["motion"]
if res.get("elastic"):
    st.markdown("**The drillstring: block against bit**")
    with st.container(horizontal=True):
        st.metric("String period", V.fmt(res["string_period_s"], ".2f", "s"), border=True,
                  help=f"4 L / c, steel wave speed {res['string_wave_speed_ft_s']:,.0f} ft/s with the bore mud carried")
        st.metric("Largest bit lag", V.fmt(res["max_bit_lag_ft_s"] * 60.0, ",.0f", "ft/min"), border=True,
                  help="Largest difference between bit and block speed")
        st.metric("Hook load swing", f"{res['hook_load_change_lbf'].min():+,.0f} / {res['hook_load_change_lbf'].max():+,.0f} lbf",
                  border=True, help="Dynamic change of the hook load from the static string")
        st.metric("Wall friction capacity", V.fmt(res["wall_friction_capacity_lbf"], ",.0f", "lbf"), border=True,
                  help="Soft-string Coulomb friction the whole string can mobilise")
    tt = res["t"][::2]
    vdf = pd.concat([
        pd.DataFrame({"Time, s": tt, "Speed, ft/min": np.interp(tt, mo.t, mo.vp) * 60.0, "Where": "block"}),
        pd.DataFrame({"Time, s": tt, "Speed, ft/min": res["bit_velocity"][::2] * 60.0, "Where": "bit"})])
    st.altair_chart(alt.Chart(vdf).mark_line().encode(
        x="Time, s:Q", y="Speed, ft/min:Q", color=alt.Color("Where:N", legend=alt.Legend(orient="bottom", title=None)),
        tooltip=["Where:N", alt.Tooltip("Time, s:Q", format=".2f"), alt.Tooltip("Speed, ft/min:Q", format=".1f")])
        .properties(height=260))
mdf = pd.DataFrame({"Time, s": mo.t, "Pipe speed, ft/min": mo.vp * 60.0, "Pump, gpm": mo.q_pump * 448.8311688})
with st.expander("Motion and run details", icon=":material/timeline:"):
    st.dataframe(mdf, hide_index=True)
    st.caption(f"{res['nodes']} grid nodes in {res['reaches']} reaches, time step {res['dt'] * 1000:.2f} ms, largest "
               f"wave-speed adjustment {res['wave_speed_adjustment']:.1%}, effective compressibility "
               f"{res['c_eff_per_psi']:.2e} 1/psi.")
V.messages(res["warnings"])
