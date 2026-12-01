import pandas as pd
import streamlit as st

from wellsim.ui import views as V

st.title("Dynamic kill", anchor=False)
st.caption("The smallest kill-fluid rate at which the well has no flowing solution, proven to its own "
           "tolerance; the static hold of the kill column; the Blount-Soeiinah single-phase rate; the shoe "
           "against fracture pressure; and the relief-well pump balance when the case has one.")

d = st.session_state.case
case = V.require_valid(d)
if case.dynamic_kill is None:
    st.info("This case has no dynamic kill. Switch it on in **Build the case > Kill**.", icon=":material/info:")
    st.stop()
st.caption("The kill search runs many outflow evaluations: seconds for a dry-gas well, about a minute for "
           "gas-water, and two to three minutes for an oil well.")
rec = V.solve_cached(d, "full", "Run blowout rate and kill")
if rec is None:
    st.stop()
res = rec["result"]
k = res.kill or {}

st.subheader("Kill requirement", anchor=False)
q = k.get("q_k_min") or {}
st_h = k.get("static_hold") or {}
bs = k.get("blount_soeiinah") or {}
with st.container(horizontal=True):
    st.metric("Minimum kill rate", V.fmt(q.get("q_k_min_bpm"), ".2f", "bbl/min"), border=True,
              help="The upper end of a bracket narrower than the search tolerance: the smallest rate PROVEN "
                   "to kill. Read it as at or just above the true answer.")
    st.metric("Kill fluid", V.fmt(k.get("rho_k_ppg"), ".2f", "ppg"), border=True)
    st.metric("Injection depth", V.fmt(k.get("z_inj_tvd_ft"), ",.0f", "ft TVD"), border=True)
    st.metric("Blount-Soeiinah rate", V.fmt(bs.get("q_bpm"), ".2f", "bbl/min"), border=True,
              help="Single-phase kill column from z_inj to the exit matching reservoir pressure (MEMORY "
                   "attribution).")
    st.metric("Static hold margin", V.fmt(st_h.get("margin_psi"), ",.0f", "psi"), border=True,
              delta="holds" if st_h.get("ok") else "dynamically dead only", delta_color="off", delta_arrow="off")
if q.get("bracket_bpm"):
    lo, hi = q["bracket_bpm"]
    st.caption(f"Search bracket {V.fmt(lo, '.4f')} to {V.fmt(hi, '.4f')} bbl/min, "
               f"{q.get('evaluations', 0)} outflow evaluations, {q.get('seconds', 0.0):.1f} s.")
if q.get("note"):
    st.warning(q["note"], icon=":material/warning:")

if k.get("at_rate"):
    a = k["at_rate"]
    (st.success if a["killed"] else st.error)(
        f"At the tested rate of {a['q_k_bpm']:g} bbl/min the well is "
        + ("killed (no flowing solution)." if a["killed"] else "NOT killed: it still has a flowing solution."))

shoe = k.get("shoe")
st.subheader("Casing shoe", anchor=False)
if shoe:
    with st.container(horizontal=True):
        st.metric("Fracture pressure at shoe", V.fmt(shoe["p_fracture_psia"], ",.0f", "psia"), border=True)
        st.metric("Shoe pressure during kill", V.fmt(shoe.get("p_dynamic_psia"), ",.0f", "psia"), border=True,
                  delta=V.fmt(shoe.get("dynamic_margin_psi"), ",.0f", "psi margin"), delta_color="off",
                  delta_arrow="off")
        st.metric("Shoe pressure, static kill column", V.fmt(shoe["p_static_kill_column_psia"], ",.0f", "psia"),
                  border=True, delta=V.fmt(shoe["static_margin_psi"], ",.0f", "psi margin"), delta_color="off",
                  delta_arrow="off")
    st.caption(f"Shoe at {shoe['md_shoe_ft']:,.0f} ft MD ({shoe['tvd_shoe_ft']:,.0f} ft TVD). "
               + ("Both margins are positive." if shoe["ok"] else ":red[A margin is negative: the kill risks "
                                                                  "breaking down the shoe.]"))
else:
    st.caption("No shoe comparison: the case needs a casing section and a formation strength "
               "(Build the case > Well).")

rw = k.get("relief_well")
if rw:
    st.subheader("Relief well", anchor=False)
    ak = rw.get("at_kill") or {}
    with st.container(horizontal=True):
        st.metric("Pump pressure", V.fmt(ak.get("p_pump_psig"), ",.0f", "psig"), border=True)
        st.metric("Hydraulic horsepower", V.fmt(ak.get("hhp"), ",.0f", "hp"), border=True)
        st.metric("Pressure at z_inj", V.fmt(rw.get("p_zinj_psia"), ",.0f", "psia"), border=True)
        ff = (rw.get("free_fall") or {}).get("q_free_fall_bpm")
        st.metric("Free-fall rate", V.fmt(ff, ".2f", "bbl/min"), border=True)
    if rw.get("schedule"):
        sched = pd.DataFrame([{
            "Rate, bbl/min": p["q_bpm"], "Pump, psig": p["p_pump_psig"], "HHP": p["hhp"],
            "String friction, psi": p["dp_friction_string_psi"], "Surface lines, psi": p["dp_friction_surface_psi"],
            "Restriction, psi": p["dp_restriction_psi"], "On vacuum": p["on_vacuum"],
            "Over a limit": any(v is True for v in p["limits"].values()),
        } for p in rw["schedule"]])
        st.dataframe(sched, hide_index=True, column_config={
            c: st.column_config.NumberColumn(format="%.1f") for c in sched.columns if sched[c].dtype.kind == "f"})
    for n in rw.get("notes", []):
        st.caption(n)

st.subheader("Kill procedure", anchor=False)
from wellsim.reports.document import to_docx, to_pdf  # noqa: E402
from wellsim.reports.procedures import kill_procedure  # noqa: E402

_doc = kill_procedure(case, res)
with st.container(horizontal=True):
    st.download_button("Kill procedure (PDF)", to_pdf(_doc), file_name=f"{case.name}_kill_procedure.pdf",
                       mime="application/pdf", icon=":material/picture_as_pdf:", type="primary")
    st.download_button("Kill procedure (Word)", to_docx(_doc), file_name=f"{case.name}_kill_procedure.docx",
                       mime="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
                       icon=":material/description:")
if case.dynamic_kill.rate_bpm is None:
    st.caption("No design rate is set, so the procedure says the operator must choose the margin over the "
               "minimum. Set it under Build the case > Kill > Also test this kill rate.")

st.subheader("Blowout rate for this case", anchor=False)
V.rate_metrics(res)
V.messages(res.warnings, res.notes, res.range_warnings)
