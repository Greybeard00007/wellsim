import altair as alt
import pandas as pd
import streamlit as st

from wellsim.ui import views as V
from wellsim.ui.state import case_key

st.title("Backreaming", anchor=False)
st.caption("What pumping, rotating and pulling at once does downhole, compared with the static column and with "
           "pumping out: EMW over the open hole against the pore and fracture window, the ECD peak with the pipe "
           "held, and whether the cuttings are carried.")

d = st.session_state.case
case = V.require_valid(d)
if case.drilling is None or case.drilling.backream is None:
    st.info("Set the backreaming parameters on **Build the case > Drilling** (pump rate, rpm, pulling speed), or "
            "open the example drilling_trip.yaml.", icon=":material/info:")
    st.stop()

key = case_key({"well": d["well"], "drilling": d["drilling"]}, "backream")
st.session_state.setdefault("backreams", {})
if st.button("Analyse backreaming", type="primary", icon=":material/play_arrow:"):
    from wellsim.core.hydraulics import backream

    with st.spinner("Solving each state at every station..."):
        try:
            st.session_state.backreams[key] = {"ok": True, "a": backream.analyse(case.well, case.drilling)}
        except Exception as e:  # noqa: BLE001
            st.session_state.backreams[key] = {"ok": False, "error": f"{type(e).__name__}: {e}"}
rec = st.session_state.backreams.get(key)
if rec is None:
    st.stop()
if not rec["ok"]:
    st.error(rec["error"], icon=":material/block:")
    st.stop()
a = rec["a"]
rows = a["rows"]
bk = a["settings"]
worst_frac = min(r["backream_held"]["frac_margin_psi"] for r in rows)
worst_swab = min(r["backream"]["swab_margin_psi"] for r in rows)
worst_rt = min(r["transport"]["worst"]["transport_ratio"] for r in rows)
with st.container(horizontal=True):
    st.metric("Parameters", f"{bk.pump_rate:g} gpm, {bk.rpm:g} rpm", border=True, help=f"pulling {bk.pull_speed:g} ft/min")
    st.metric("Lowest margin to fracture", V.fmt(worst_frac, ",.0f", "psi"), border=True,
              delta="ok" if worst_frac >= 0 else "crossed", delta_color="off", delta_arrow="off")
    st.metric("Lowest margin above pore", V.fmt(worst_swab, ",.0f", "psi"), border=True,
              delta="ok" if worst_swab >= 0 else "crossed", delta_color="off", delta_arrow="off")
    st.metric("Worst transport ratio", f"{worst_rt:.2f}", border=True,
              delta="ok" if worst_rt >= 0.5 else "poor cleaning", delta_color="off", delta_arrow="off")
    st.metric("Cuttings slip", f"{a['slip'].v_slip * 60:.1f} ft/min", border=True)

long = pd.DataFrame([{"Bit, ft MD": r["bit_md"], "EMW at TD, ppg": r[k]["emw_td"], "State": lab}
                     for r in rows for k, lab in (("static", "static"), ("pump_out", "pumping out"),
                                                  ("backream", "backreaming, pulling"),
                                                  ("backream_held", "backreaming, pipe held"))])
st.altair_chart(alt.Chart(long).mark_line(point=True).encode(
    x=alt.X("EMW at TD, ppg:Q", scale=alt.Scale(zero=False)), y=alt.Y("Bit, ft MD:Q", scale=alt.Scale(reverse=True)),
    color="State:N", order="Bit, ft MD:Q", tooltip=["Bit, ft MD:Q", "EMW at TD, ppg:Q", "State:N"]).properties(height=380))

tab = pd.DataFrame([{
    "Bit, ft MD": r["bit_md"], "Static": r["static"]["emw_td"], "Pump out": r["pump_out"]["emw_td"],
    "Backream": r["backream"]["emw_td"], "Held": r["backream_held"]["emw_td"], "Shoe, held": r["backream_held"]["emw_shoe"],
    "Rotation effect, psi": r["rotation_effect_psi"], "Swab margin, psi": r["backream"]["swab_margin_psi"],
    "Frac margin, psi": r["backream_held"]["frac_margin_psi"], "Transport ratio": r["transport"]["worst"]["transport_ratio"],
    "1% cuttings": r["cuttings_sensitivity"][0.01]["emw_td"], "3%": r["cuttings_sensitivity"][0.03]["emw_td"],
    "5%": r["cuttings_sensitivity"][0.05]["emw_td"],
} for r in rows])
st.dataframe(tab, hide_index=True, column_config={c: st.column_config.NumberColumn(format="%.2f") for c in tab.columns
                                                  if c not in ("Bit, ft MD", "Swab margin, psi", "Frac margin, psi",
                                                               "Rotation effect, psi")})
st.caption("EMW in ppg. 'Held' is pumps and rotation on with the pipe stopped. The rotation effect is the concentric "
           "solution (negative: rotation lowered friction); read the warnings below before relying on its sign.")

st.subheader("Procedure", anchor=False)
from wellsim.reports.document import to_docx, to_pdf  # noqa: E402
from wellsim.reports.procedures import backream_procedure  # noqa: E402

doc = backream_procedure(case, a)
with st.container(horizontal=True):
    st.download_button("Backreaming procedure (PDF)", to_pdf(doc), file_name=f"{case.name}_backream_procedure.pdf",
                       mime="application/pdf", icon=":material/picture_as_pdf:", type="primary")
    st.download_button("Backreaming procedure (Word)", to_docx(doc), file_name=f"{case.name}_backream_procedure.docx",
                       mime="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
                       icon=":material/description:")
V.messages(a["warnings"])
