import altair as alt
import pandas as pd
import streamlit as st

from wellsim.ui import views as V
from wellsim.ui.state import case_key

st.title("Tripping: swab, surge and pump-out", anchor=False)
st.caption("The fastest safe pulling and running speed at each bit depth against the pore and fracture window over "
           "the whole open hole, and where the rig must pump out of the hole. The steady schedule is quick; the "
           "transient check then simulates every stand's acceleration and stop and lowers any speed whose pressure "
           "overshoot would cross a limit.")

d = st.session_state.case
case = V.require_valid(d)
if case.drilling is None:
    st.info("This case has no drilling block. Add the mud, pressure window and drillstring on "
            "**Build the case > Drilling**, or open the example drilling_trip.yaml.", icon=":material/info:")
    st.stop()
tr = case.drilling.trip

key = case_key({"well": d["well"], "drilling": d["drilling"]}, "trip")
st.session_state.setdefault("trips", {})
with st.container(horizontal=True, vertical_alignment="center"):
    run_steady = st.button("Compute trip schedule", type="primary", icon=":material/play_arrow:")
    run_dyn = st.button("Check speeds with the transient model", icon=":material/waves:",
                        help=f"One simulated stand per station and direction ({tr.accel_time:g} s to speed, "
                             f"{tr.decel_time:g} s to stop). About 10 s per station.")
if run_steady or run_dyn:
    from wellsim.core.hydraulics import surge

    try:
        with st.spinner("Solving steady swab and surge at every station..."):
            s0 = surge.schedule(case.well, case.drilling)
        rec = {"ok": True, "s": s0, "dynamic": None}
        if run_dyn:
            from wellsim.core.hydraulics.dynamic_schedule import dynamic_schedule

            bar = st.progress(0.0, text="Simulating stands...")
            rec["dynamic"] = dynamic_schedule(case.well, case.drilling, s0,
                                              progress=lambda i, n: bar.progress(i / n, text=f"Station {i} of {n}"))
            bar.empty()
        elif key in st.session_state.trips and st.session_state.trips[key].get("dynamic"):
            rec["dynamic"] = st.session_state.trips[key]["dynamic"]
        st.session_state.trips[key] = rec
    except Exception as e:  # noqa: BLE001
        st.session_state.trips[key] = {"ok": False, "error": f"{type(e).__name__}: {e}"}
rec = st.session_state.trips.get(key)
if rec is None:
    st.stop()
if not rec["ok"]:
    st.error(rec["error"], icon=":material/block:")
    st.stop()
dyn = rec.get("dynamic")
s = dyn if dyn is not None else rec["s"]
rows = s["rows"]
pull_key = "pull_dyn_avg_ft_min" if dyn else "pull_avg_ft_min"
run_key = "run_dyn_avg_ft_min" if dyn else "run_avg_ft_min"
pump_key = "pump_out_dynamic" if dyn else "pump_out"
pump = [r for r in rows if r[pump_key]]

if dyn:
    st.success("Speeds below are TRANSIENT-CHECKED: each is a simulated stand that stays inside every open-hole limit.",
               icon=":material/verified:")
else:
    st.info("Speeds below are from the steady model. Run the transient check before issuing the schedule: the "
            "acceleration of each stand can overshoot the steady swab by 10 to 45%.", icon=":material/info:")
with st.container(horizontal=True):
    st.metric("Mud", f"{case.drilling.mud.density:.2f} ppg", border=True, help=s["mud"].describe())
    st.metric("Slowest pull (avg)", V.fmt(min(r[pull_key] for r in rows), ".0f", "ft/min"), border=True)
    _top = min(r["bit_md"] for r in pump) if pump else None
    st.metric("Pump out", "not needed" if not pump else
              ("at TD (first stands)" if _top >= case.well.total_depth_md else f"TD up to {_top:,.0f} ft MD"),
              border=True, help="Up to the shallowest schedule station that is slower than the practical speed")
    st.metric("Practical pull speed", f"{tr.practical_pull_speed:g} ft/min", border=True)
    if dyn:
        st.metric("Stand timing", f"{tr.accel_time:g} s up, {tr.decel_time:g} s down", border=True)

if any(r["static_underbalanced"] for r in rows):
    st.error("At some depths the static mud column is already below pore pressure plus the swab margin: no pulling "
             "speed is safe there. Check the mud weight and the margin.", icon=":material/dangerous:")
if pump and any(r.get("feasible") is False for r in pump):
    st.warning("Some pump-out depths have no pump rate that both holds the swab margin and stays below fracture at "
               "the practical speed.", icon=":material/warning:")

recs = []
for r in rows:
    rec_ = {"Bit, ft MD": r["bit_md"], "Pull steady, ft/min": r["pull_avg_ft_min"]}
    if dyn:
        rec_.update({"Pull transient, ft/min": r["pull_dyn_avg_ft_min"], "Pull, s/stand": r["pull_dyn_s_per_stand"],
                     "Pull overshoot": r["pull_dyn_factor"]})
    else:
        rec_["Pull, s/stand"] = r["pull_s_per_stand"]
    rec_["Run steady, ft/min"] = r["run_avg_ft_min"]
    if dyn:
        rec_.update({"Run transient, ft/min": r["run_dyn_avg_ft_min"], "Run, s/stand": r["run_dyn_s_per_stand"],
                     "Run limited by": r.get("run_dyn_governing")})
    else:
        rec_["Run, s/stand"] = r["run_s_per_stand"]
    rec_.update({"Pump out": r[pump_key], "Pump min, gpm": r.get("q_min_gpm"), "Pump max, gpm": r.get("q_max_gpm")})
    recs.append(rec_)
df = pd.DataFrame(recs)
parts = [("Pull steady, ft/min", "pulling, steady"), ("Run steady, ft/min", "running, steady")]
if dyn:
    parts += [("Pull transient, ft/min", "pulling, transient-checked"), ("Run transient, ft/min", "running, transient-checked")]
long = pd.concat([pd.DataFrame({"Bit, ft MD": df["Bit, ft MD"], "Speed, ft/min": df[c].clip(upper=600), "Limit": lab})
                  for c, lab in parts])
base = alt.Chart(long).mark_line(point=True).encode(
    x=alt.X("Speed, ft/min:Q", title="Maximum average speed, ft/min (chart capped at 600)"),
    y=alt.Y("Bit, ft MD:Q", scale=alt.Scale(reverse=True)), color=alt.Color("Limit:N", legend=alt.Legend(orient="bottom")),
    strokeDash=alt.condition("indexof(datum.Limit, 'steady') >= 0", alt.value([4, 3]), alt.value([1, 0])),
    order="Bit, ft MD:Q", tooltip=["Bit, ft MD:Q", "Speed, ft/min:Q", "Limit:N"])
rule = alt.Chart(pd.DataFrame({"x": [tr.practical_pull_speed]})).mark_rule(strokeDash=[4, 4], color="#c0392b").encode(x="x:Q")
st.altair_chart((base + rule).properties(height=440))
fmt = {c: st.column_config.NumberColumn(format="%.0f") for c in df.columns
       if c not in ("Pump out", "Pull overshoot", "Run limited by")}
fmt["Pull overshoot"] = st.column_config.NumberColumn(format="%.2f", help="Transient peak / steady value")
st.dataframe(df, hide_index=True, column_config=fmt)

st.subheader("Procedure", anchor=False)
from wellsim.reports.document import to_docx, to_pdf  # noqa: E402
from wellsim.reports.procedures import trip_out_procedure  # noqa: E402

gel_a = None
if case.drilling.mud.gel_10s is not None:
    from wellsim.core.hydraulics import gel as _gel

    try:
        gel_a = _gel.analysis(case.well, case.drilling)
    except Exception as e:  # noqa: BLE001
        st.warning(f"Gel-breaking steps left out of the procedure: {type(e).__name__}: {e}", icon=":material/warning:")
doc = trip_out_procedure(case, s, gel_a)
with st.container(horizontal=True):
    st.download_button("Trip procedure (PDF)", to_pdf(doc), file_name=f"{case.name}_trip_procedure.pdf",
                       mime="application/pdf", icon=":material/picture_as_pdf:", type="primary")
    st.download_button("Trip procedure (Word)", to_docx(doc), file_name=f"{case.name}_trip_procedure.docx",
                       mime="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
                       icon=":material/description:")
if not dyn:
    st.caption("The procedure uses the steady speeds until the transient check has been run.")
V.messages(s["warnings"])
