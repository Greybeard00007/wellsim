import pandas as pd
import streamlit as st

from wellsim.ui import views as V
from wellsim.ui.state import case_key, validate

st.title("PVT sensitivity", anchor=False)
st.caption("Black-oil cases only (M4-5). Solves the case three times, one factor moved from the base: the "
           "other oil correlation (Vasquez-Beggs or Standing), and the emulsion switched off (or on). "
           "Pass criterion: the VB-Standing difference in shoe pressure during the kill is under 25% of the "
           "smaller margin to fracture.")

d = st.session_state.case
case = V.require_valid(d)
if d["fluid"]["type"] != "black_oil":
    st.info("The current case is not a black-oil case.", icon=":material/info:")
    st.stop()
V.black_oil_notice()
if case.dynamic_kill is None or case.well.formation_strength is None:
    st.warning("The verdict needs a dynamic kill and a formation strength at the shoe; without them the rates "
               "are still compared but the shoe criterion is not evaluable.", icon=":material/warning:")
st.caption("Three full solves including the kill search: several minutes for an oil well.")

key = case_key(d, "pvt_sensitivity")
st.session_state.setdefault("pvt_sens", {})
if st.button("Run PVT sensitivity", type="primary", icon=":material/play_arrow:"):
    from wellsim.core import pvt_sensitivity as ps

    with st.status("Running three solves...") as status:
        try:
            rep = ps.run(case)
            st.session_state.pvt_sens[key] = rep
            status.update(label=f"Done in {rep['seconds']:.0f} s", state="complete")
        except Exception as e:  # noqa: BLE001
            status.update(label="Refused", state="error")
            st.error(f"{type(e).__name__}: {e}")
rep = st.session_state.pvt_sens.get(key)
if rep is None:
    st.stop()

v = rep["verdict"]
if not v.get("evaluable"):
    st.info(v["text"], icon=":material/info:")
elif v["flag"]:
    st.error(v["text"], icon=":material/flag:")
else:
    st.success(v["text"], icon=":material/check_circle:")

rows = pd.DataFrame([{
    "Run": r["label"], "Rs/Pb": r["rs_pb"], "Bo": r["bo"], "Emulsion": r["emulsion"],
    "Oil, stb/d": r["q_o_stbd"], "Gas, Mscf/d": r["q_g_mscfd"], "Water, stb/d": r["q_w_stbd"],
    "Kill rate, bbl/min": r["q_k_min_bpm"], "Static hold, ppg": r["static_hold_ppg"],
    "Shoe in kill, psia": r["p_shoe_dynamic_psia"], "Fracture, psia": r["p_fracture_psia"],
    "Shoe margin, psi": r["shoe_margin_psi"], "Pump, psig": r["p_pump_psig"],
} for r in rep["rows"]])
st.dataframe(rows, hide_index=True, column_config={
    c: st.column_config.NumberColumn(format="%.2f" if c.startswith(("Kill", "Static")) else "%.0f")
    for c in rows.columns if c not in ("Run", "Rs/Pb", "Bo", "Emulsion")})
st.caption("Not produced: " + rep["not_produced"] + ".")
