import json

import streamlit as st

from wellsim.ui import views as V

st.title("Blowout rate", anchor=False)
st.caption("The nodal solve for the current case: inflow from the reservoir against outflow up the flow "
           "path to the exit. Any kill blocks are ignored here; run them on the Dynamic kill page.")

d = st.session_state.case
case = V.require_valid(d)
rec = V.solve_cached(d, "rate", "Run blowout rate")
if rec is None:
    st.stop()
res = rec["result"]

if not res.flowing:
    st.warning(f"The well does not flow at these inputs (nodal status: {res.nodal.status}).",
               icon=":material/do_not_disturb_on:")
V.rate_metrics(res)

profile_tab, nodal_tab, data_tab = st.tabs(["Profiles", "Nodal plot", "Raw result"])
with profile_tab:
    V.profile_charts(res, case, "rate")
with nodal_tab:
    V.nodal_chart(res)
with data_tab:
    payload = json.dumps(res.as_dict(), default=str, indent=1)
    st.download_button("Download result as JSON", payload, file_name=f"{res.case_name}_result.json",
                       mime="application/json", icon=":material/download:")
    st.json({"correlations": res.correlations, "ipr": res.ipr, "temperature": res.temperature,
             "exit_entry": res.exit_entry}, expanded=False)

V.messages(res.warnings, res.notes, res.range_warnings)
