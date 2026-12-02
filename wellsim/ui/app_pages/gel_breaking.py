import altair as alt
import numpy as np
import pandas as pd
import streamlit as st

from wellsim.ui import views as V
from wellsim.ui.state import case_key

st.title("Gel breaking", anchor=False)
st.caption("Gelled mud has to be broken before it moves. The first pull or run after a pause in the slips, and the "
           "first pump stroke after a static period, put a pressure peak on the open hole that the steady trip "
           "schedule does not have. Force balance on the gelled annulus, every open-hole point checked.")

d = st.session_state.case
case = V.require_valid(d)
if case.drilling is None:
    st.info("This case has no drilling block. Add the mud, pressure window and drillstring on "
            "**Build the case > Drilling**, or open the example drilling_trip.yaml.", icon=":material/info:")
    st.stop()
dr = case.drilling
if dr.mud.gel_10s is None:
    st.info("The mud has no gel strengths. Enter the 10-second and 10-minute gels (and the 30-minute gel if measured) "
            "on **Build the case > Drilling**.", icon=":material/info:")
    st.stop()

key = case_key({"well": d["well"], "drilling": d["drilling"]}, "gel")
st.session_state.setdefault("gels", {})
if st.button("Compute gel breaking", type="primary", icon=":material/play_arrow:"):
    from wellsim.core.hydraulics import gel

    try:
        with st.spinner("Checking every station..."):
            st.session_state.gels[key] = {"ok": True, "a": gel.analysis(case.well, dr)}
    except Exception as e:  # noqa: BLE001
        st.session_state.gels[key] = {"ok": False, "error": f"{type(e).__name__}: {e}"}
rec = st.session_state.gels.get(key)
if rec is None:
    st.stop()
if not rec["ok"]:
    st.error(rec["error"], icon=":material/block:")
    st.stop()
a = rec["a"]
from wellsim.reports.procedures import fmt_minutes, gel_breaking_sheet  # noqa: E402

b, rows = a["bottom"], a["rows"]
tight_pull = min(rows, key=lambda r: r["pull_t_max_min"])
tight_pump = min(rows, key=lambda r: r["pump_t_max_min"])
with st.container(horizontal=True):
    st.metric("Gels", f"{a['curve'].gels[0]:g} / {a['curve'].gels[1]:g}"
              + (f" / {a['curve'].gels[2]:g}" if len(a["curve"].gels) > 2 else ""), border=True,
              help=a["curve"].describe())
    st.metric("Standpipe to break circulation", V.fmt(b["spp_psi"], ",.0f", "psi"), border=True,
              help=f"Bit on bottom after {a['static_time']:g} min static (gel {b['tau']:.1f} lbf/100 ft2): bore plus annulus")
    st.metric("Bottomhole rise", V.fmt(b["bit_gel_psi"], ",.0f", "psi"), border=True,
              help="Gel of the whole annulus, felt on bottom while circulation is broken")
    st.metric("Longest pause before pulling", fmt_minutes(tight_pull["pull_t_max_min"]), border=True,
              help=f"Tightest at {tight_pull['bit_md']:,.0f} ft MD: the first pull's gel swab reaches pore + trip margin")
    st.metric("Longest static before circulating", fmt_minutes(tight_pump["pump_t_max_min"]), border=True,
              help=f"Tightest at {tight_pump['bit_md']:,.0f} ft MD: breaking circulation reaches fracture - margin")

fails = [r for r in rows if not (r["pull_ok"] and r["run_ok"] and r["pump_ok"])]
if any(not r["pull_ok"] for r in rows):
    deep = [r["bit_md"] for r in rows if not r["pull_ok"]]
    st.error(f"Gel swab: from {max(deep):,.0f} up to {min(deep):,.0f} ft MD the first pull after {a['slips_time']:g} min "
             "in the slips takes the open hole below pore pressure plus the trip margin. Shorten the pause there, or "
             "rotate and/or pump before pulling.", icon=":material/dangerous:")
if any(not r["run_ok"] for r in rows) or any(not r["pump_ok"] for r in rows):
    st.error("Gel surge: starting the pipe down or breaking circulation crosses the fracture limit at some depths "
             "(see the table).", icon=":material/dangerous:")
if not fails:
    st.success(f"Every start passes at {a['slips_time']:g} min in the slips and breaking circulation after "
               f"{a['static_time']:g} min static.", icon=":material/check_circle:")

CAP = 7 * 24 * 60.0
c1, c2 = st.columns(2)
with c1:
    st.markdown("**Longest pause before each start crosses its limit**")
    long = pd.concat([pd.DataFrame({
        "Bit, ft MD": [r["bit_md"] for r in rows],
        "Pause, min": [min(max(r[k], 0.05), CAP) for r in rows],
        "Label": [fmt_minutes(r[k]) for r in rows],
        "Start": lab}) for k, lab in (("pull_t_max_min", "first pull (swab)"), ("run_t_max_min", "first run (surge)"),
                                       ("pump_t_max_min", "breaking circulation"))])
    ch = alt.Chart(long).mark_line(point=True).encode(
        x=alt.X("Pause, min:Q", scale=alt.Scale(type="log", domain=[0.05, CAP]),
                title="Longest pause, min (right edge: a week or more)"),
        y=alt.Y("Bit, ft MD:Q", scale=alt.Scale(reverse=True)),
        color=alt.Color("Start:N", legend=alt.Legend(orient="bottom")), order="Bit, ft MD:Q",
        tooltip=["Bit, ft MD:Q", "Start:N", "Label:N"])
    rules = alt.Chart(pd.DataFrame({"x": [a["slips_time"], a["static_time"]],
                                    "what": [f"slips {a['slips_time']:g} min", f"static {a['static_time']:g} min"]})) \
        .mark_rule(strokeDash=[4, 4], color="#c0392b").encode(x="x:Q", tooltip=["what:N"])
    st.altair_chart((ch + rules).properties(height=380))
with c2:
    st.markdown("**Gel strength against static time**")
    cv = a["curve"]
    t_hi = max(a["static_time"], cv.times[-1]) * 4.0
    ts = np.geomspace(cv.times[0], t_hi, 60)
    line = pd.DataFrame({"Time, min": ts, "Gel, lbf/100 ft2": [cv.at(t) for t in ts],
                         "Basis": ["measured range" if t <= cv.times[-1] * (1 + 1e-9) else "extrapolated" for t in ts]})
    pts = pd.DataFrame({"Time, min": list(cv.times), "Gel, lbf/100 ft2": list(cv.gels)})
    ch2 = alt.Chart(line).mark_line().encode(
        x=alt.X("Time, min:Q", scale=alt.Scale(type="log")), y="Gel, lbf/100 ft2:Q",
        strokeDash=alt.StrokeDash("Basis:N", legend=alt.Legend(orient="bottom")))
    st.altair_chart((ch2 + alt.Chart(pts).mark_point(filled=True, size=70).encode(
        x="Time, min:Q", y="Gel, lbf/100 ft2:Q", tooltip=["Time, min:Q", "Gel, lbf/100 ft2:Q"])).properties(height=380))

df = pd.DataFrame([{
    "Bit, ft MD": r["bit_md"], "Gel at bit, psi": r["pull_gel_psi"],
    "Pull margin, psi": r["pull_margin_psi"], "Pull: longest pause": fmt_minutes(r["pull_t_max_min"]),
    "Run margin, psi": r["run_margin_psi"], "Run: longest pause": fmt_minutes(r["run_t_max_min"]),
    "Break circ. margin, psi": r["pump_margin_psi"], "Break circ.: longest": fmt_minutes(r["pump_t_max_min"]),
    "SPP to break, psi": r["spp_psi"]} for r in rows])
st.dataframe(df, hide_index=True, column_config={c: st.column_config.NumberColumn(format="%.0f") for c in df.columns
                                                 if "psi" in c or c == "Bit, ft MD"})
st.caption(f"Margins at {a['slips_time']:g} min in the slips (pull, run) and {a['static_time']:g} min static (breaking "
           "circulation); a negative margin crosses the limit. Pauses past the last gel reading use the extrapolated gel.")

with st.expander("Breaking circulation on bottom: every open-hole point", icon=":material/table:"):
    st.dataframe(pd.DataFrame([{"MD, ft": p["md"], "TVD, ft": p["tvd"], "Static, psia": p["p_static_psia"],
                                "Gel, psi": p["gel_psi"], "EMW, ppg": p["emw"], "Fracture, ppg": p["frac_emw"],
                                "Margin, psi": p["margin_psi"]} for p in b["points"]]), hide_index=True,
                 column_config={"EMW, ppg": st.column_config.NumberColumn(format="%.2f"),
                                "Fracture, ppg": st.column_config.NumberColumn(format="%.2f"),
                                **{c: st.column_config.NumberColumn(format="%.0f")
                                   for c in ("MD, ft", "TVD, ft", "Static, psia", "Gel, psi", "Margin, psi")}})

st.subheader("Gel-breaking sheet", anchor=False)
from wellsim.reports.document import to_docx, to_pdf  # noqa: E402

doc = gel_breaking_sheet(case, a)
with st.container(horizontal=True):
    st.download_button("Gel breaking (PDF)", to_pdf(doc), file_name=f"{case.name}_gel_breaking.pdf",
                       mime="application/pdf", icon=":material/picture_as_pdf:", type="primary")
    st.download_button("Gel breaking (Word)", to_docx(doc), file_name=f"{case.name}_gel_breaking.docx",
                       mime="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
                       icon=":material/description:")
V.messages(a["warnings"])
