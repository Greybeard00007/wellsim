import altair as alt
import pandas as pd
import streamlit as st

from wellsim.ui import views as V
from wellsim.ui.state import case_key

st.title("Tripping: swab, surge and pump-out", anchor=False)
st.caption("Steady-state swab and surge for the drillstring in the drilling block: the fastest safe pulling "
           "and running speed at each bit depth against the pore and fracture window over the whole open hole, "
           "and where the rig must pump out of the hole, with the pump-rate window.")

d = st.session_state.case
case = V.require_valid(d)
if case.drilling is None:
    st.info("This case has no drilling block. Add the mud, pressure window and drillstring on "
            "**Build the case > Drilling**, or open the example drilling_trip.yaml.", icon=":material/info:")
    st.stop()

key = case_key({"well": d["well"], "drilling": d["drilling"]}, "trip")
st.session_state.setdefault("trips", {})
if st.button("Compute trip schedule", type="primary", icon=":material/play_arrow:"):
    from wellsim.core.hydraulics import surge

    with st.spinner("Solving swab and surge at every station..."):
        try:
            st.session_state.trips[key] = {"ok": True, "s": surge.schedule(case.well, case.drilling)}
        except Exception as e:  # noqa: BLE001
            st.session_state.trips[key] = {"ok": False, "error": f"{type(e).__name__}: {e}"}
rec = st.session_state.trips.get(key)
if rec is None:
    st.stop()
if not rec["ok"]:
    st.error(rec["error"], icon=":material/block:")
    st.stop()
s = rec["s"]
rows = s["rows"]
tr = case.drilling.trip
pump = [r for r in rows if r["pump_out"]]

with st.container(horizontal=True):
    st.metric("Mud", f"{case.drilling.mud.density:.2f} ppg", border=True, help=s["mud"].describe())
    st.metric("Slowest pull (avg)", V.fmt(min(r["pull_avg_ft_min"] for r in rows), ".0f", "ft/min"), border=True)
    _top = min(r["bit_md"] for r in pump) if pump else None
    st.metric("Pump out", "not needed" if not pump else
              ("at TD (first stands)" if _top >= case.well.total_depth_md else f"TD up to {_top:,.0f} ft MD"),
              border=True, help="Up to the shallowest schedule station that is slower than the practical speed")
    st.metric("Practical pull speed", f"{tr.practical_pull_speed:g} ft/min", border=True)

if any(r["static_underbalanced"] for r in rows):
    st.error("At some depths the static mud column is already below pore pressure plus the swab margin: no pulling "
             "speed is safe there. Check the mud weight and the margin.", icon=":material/dangerous:")
if pump and any(not r.get("feasible") for r in pump):
    st.warning("Some pump-out depths have no pump rate that both holds the swab margin and stays below fracture at "
               "the practical speed.", icon=":material/warning:")

df = pd.DataFrame([{
    "Bit, ft MD": r["bit_md"], "Max pull, ft/min": r["pull_avg_ft_min"], "Pull, s/stand": r["pull_s_per_stand"],
    "Max run, ft/min": r["run_avg_ft_min"], "Run, s/stand": r["run_s_per_stand"], "Pump out": r["pump_out"],
    "Pump min, gpm": r["q_min_gpm"], "Pump max, gpm": r["q_max_gpm"], "Static EMW at TD, ppg": r["static_bhp_emw"],
} for r in rows])
long = pd.concat([
    pd.DataFrame({"Bit, ft MD": df["Bit, ft MD"], "Speed, ft/min": df["Max pull, ft/min"].clip(upper=600),
                  "Limit": "pulling (swab)"}),
    pd.DataFrame({"Bit, ft MD": df["Bit, ft MD"], "Speed, ft/min": df["Max run, ft/min"].clip(upper=600),
                  "Limit": "running (surge)"}),
])
base = alt.Chart(long).mark_line(point=True).encode(
    x=alt.X("Speed, ft/min:Q", title="Maximum average speed, ft/min (chart capped at 600)"),
    y=alt.Y("Bit, ft MD:Q", scale=alt.Scale(reverse=True)), color="Limit:N", order="Bit, ft MD:Q",
    tooltip=["Bit, ft MD:Q", "Speed, ft/min:Q", "Limit:N"])
rule = alt.Chart(pd.DataFrame({"x": [tr.practical_pull_speed]})).mark_rule(strokeDash=[4, 4], color="#c0392b").encode(x="x:Q")
st.altair_chart((base + rule).properties(height=420))
st.dataframe(df, hide_index=True, column_config={
    c: st.column_config.NumberColumn(format="%.0f") for c in df.columns if c not in ("Pump out", "Static EMW at TD, ppg")}
    | {"Static EMW at TD, ppg": st.column_config.NumberColumn(format="%.2f")})

st.subheader("Procedure", anchor=False)
from wellsim.reports.document import to_docx, to_pdf  # noqa: E402
from wellsim.reports.procedures import trip_out_procedure  # noqa: E402

doc = trip_out_procedure(case, s)
with st.container(horizontal=True):
    st.download_button("Trip procedure (PDF)", to_pdf(doc), file_name=f"{case.name}_trip_procedure.pdf",
                       mime="application/pdf", icon=":material/picture_as_pdf:", type="primary")
    st.download_button("Trip procedure (Word)", to_docx(doc), file_name=f"{case.name}_trip_procedure.docx",
                       mime="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
                       icon=":material/description:")
V.messages(s["warnings"])
