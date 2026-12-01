import copy

import altair as alt
import numpy as np
import pandas as pd
import streamlit as st

from wellsim.ui import views as V
from wellsim.ui.state import case_key, run_solve, strip_kill

st.title("Parameter sweep", anchor=False)
st.caption("Vary one input across a range and solve the blowout rate at each value, everything else held "
           "at the current case. Kill blocks are ignored. Each point is a full nodal solve.")

d = st.session_state.case
case = V.require_valid(d)
oil = d["fluid"]["type"] == "black_oil"

PARAMS = {
    "reservoir.pressure": "Reservoir pressure, psia",
    "reservoir.permeability": "Permeability, md",
    "reservoir.net_pay": "Net pay, ft",
    "reservoir.skin": "Mechanical skin",
    "reservoir.exposed_interval": "Open interval h_p, ft",
    "exit.exit_id": "Exit restriction ID, in",
    "exit.cd": "Exit discharge coefficient",
    "exit.ambient_pressure": "Discharge pressure, psia",
    "fluid.gas_sg": "Gas specific gravity",
}
if oil:
    PARAMS.update({"fluid.gor": "Producing GOR, scf/stb", "fluid.water_cut": "Water cut, fraction",
                   "fluid.oil_api": "Oil gravity, degAPI"})
elif d.get("liquid_inflow") and d["liquid_inflow"]["mode"] == "wgr":
    PARAMS["liquid_inflow.water_gas_ratio"] = "Water-gas ratio, bbl/MMscf"


def get(path):
    a, b = path.split(".")
    return (d.get(a) or {}).get(b)


with st.form("sweep_form"):
    c1, c2, c3, c4 = st.columns([2, 1, 1, 1])
    with c1:
        param = st.selectbox("Input to vary", list(PARAMS), format_func=PARAMS.get, key="sweep_param")
    cur = get(param)
    base = float(cur) if cur is not None else 1.0
    with c2:
        lo = st.number_input("From", value=round(base * 0.5, 6), key="sweep_lo")
    with c3:
        hi = st.number_input("To", value=round(base * 1.5, 6), key="sweep_hi")
    with c4:
        n = st.number_input("Points", min_value=2, max_value=25, value=7, step=1, key="sweep_n")
    log = st.toggle("Logarithmic spacing", value=param == "reservoir.permeability", key="sweep_log")
    go = st.form_submit_button("Run sweep", type="primary", icon=":material/play_arrow:")

st.caption(f"Current value: {V.fmt(cur, ',.4g')}")
skey = case_key(strip_kill(d), f"sweep|{param}|{lo}|{hi}|{n}|{log}")
st.session_state.setdefault("sweeps", {})
if go:
    if log and (lo <= 0 or hi <= 0):
        st.error("Logarithmic spacing needs positive bounds.")
        st.stop()
    values = np.geomspace(lo, hi, int(n)) if log else np.linspace(lo, hi, int(n))
    rows = []
    bar = st.progress(0.0, text="Solving...")
    for i, v in enumerate(values):
        e = copy.deepcopy(strip_kill(d))
        a, b = param.split(".")
        e.setdefault(a, {})[b] = float(v)
        rec = run_solve(e)
        row = {"value": float(v), "ok": rec["ok"], "seconds": rec["seconds"]}
        if rec["ok"]:
            r = rec["result"]
            row.update({"q_g": r.gas_rate, "q_o": r.oil_rate, "q_w": r.water_rate, "pwf": r.pwf,
                        "choked": bool(r.exit and r.exit.choked), "flowing": r.flowing, "error": ""})
        else:
            row.update({"error": rec["error"]})
        rows.append(row)
        bar.progress((i + 1) / len(values), text=f"Solved {i + 1} of {len(values)}")
    bar.empty()
    st.session_state.sweeps[skey] = pd.DataFrame(rows)

df = st.session_state.sweeps.get(skey)
if df is None:
    st.info("Set the range and press **Run sweep**.", icon=":material/tune:")
    st.stop()

label = PARAMS[param]
rate_col, rate_label = ("q_o", "Oil rate, stb/d") if oil else ("q_g", "Gas rate, Mscf/d")
ok = df[df["ok"]].copy()
if len(ok):
    ok[label] = ok["value"]
    ok[rate_label] = ok[rate_col]
    ok["Sandface pressure, psia"] = ok["pwf"]
    xs = alt.X(f"{label}:Q", scale=alt.Scale(type="log" if log else "linear", zero=False))
    c1, c2 = st.columns(2)
    with c1:
        st.altair_chart(alt.Chart(ok).mark_line(point=True).encode(
            x=xs, y=alt.Y(f"{rate_label}:Q"), tooltip=[f"{label}:Q", f"{rate_label}:Q", "choked:N"]))
    with c2:
        st.altair_chart(alt.Chart(ok).mark_line(point=True).encode(
            x=xs, y=alt.Y("Sandface pressure, psia:Q", scale=alt.Scale(zero=False)),
            tooltip=[f"{label}:Q", "Sandface pressure, psia:Q"]))
show = df.rename(columns={"value": label, "q_g": "Gas, Mscf/d", "q_o": "Oil, stb/d", "q_w": "Water, stb/d",
                         "pwf": "pwf, psia"})
st.dataframe(show, hide_index=True)
st.download_button("Download sweep as CSV", show.to_csv(index=False), file_name="sweep.csv", mime="text/csv",
                   icon=":material/download:")
if (~df["ok"]).any():
    st.warning(f"{int((~df['ok']).sum())} point(s) were refused by the solver; the reason is in the table.",
               icon=":material/warning:")
