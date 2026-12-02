import altair as alt
import numpy as np
import pandas as pd
import streamlit as st

from wellsim.ui import views as V
from wellsim.ui.state import case_key

st.title("Kick tolerance", anchor=False)
st.caption("The largest gas kick the open hole can take: shut in, then circulated out at constant bottomhole "
           "pressure, without breaking down the shoe or any other open-hole point. A single real-gas bubble moved "
           "up the actual annulus (BHA and drillpipe, survey, downhole mud density).")

d = st.session_state.case
case = V.require_valid(d)
if case.drilling is None:
    st.info("This case has no drilling block. Add the mud, pressure window and drillstring on "
            "**Build the case > Drilling**, or open the example drilling_trip.yaml.", icon=":material/info:")
    st.stop()
well, dr = case.well, case.drilling
if well.shoe_md is None:
    st.info("The hole needs a casing section: kick tolerance is about the open hole below the shoe.",
            icon=":material/info:")
    st.stop()
if well.formation_strength is None:
    st.warning("No LOT/FIT in the well (well.formation_strength): the shoe uses the window's fracture EMW.",
               icon=":material/warning:")

key = case_key({"well": d["well"], "drilling": d["drilling"]}, "kick")
st.session_state.setdefault("kicks", {})
with st.container(horizontal=True, vertical_alignment="bottom"):
    curves = st.toggle("Also against intensity and through the section", value=True,
                       help="About 15 more solves; a few seconds, up to a minute with a compressible mud")
    go = st.button("Compute kick tolerance", type="primary", icon=":material/play_arrow:")
if go:
    from wellsim.core import kick_tolerance as K

    try:
        with st.spinner("Moving the gas up the annulus..."):
            r = K.kick_tolerance(well, dr)
        rec = {"ok": True, "r": r, "ki": None, "depth": None}
        if curves:
            bar = st.progress(0.0, text="Against kick intensity...")
            top = r["max_intensity_ppg"]
            kis = sorted({round(x, 3) for x in np.linspace(0.0, max(min(top, 4.0) * 0.98, 0.05), 8)} |
                         {round(r["intensity_ppg"], 3)})
            rec["ki"] = K.tolerance_vs_intensity(well, dr, kis, progress=lambda i, n: bar.progress(0.5 * i / n))
            shoe, td = well.shoe_md, well.total_depth_md
            depths = list(np.linspace(shoe + min(250.0, 0.1 * (td - shoe)), td, 8))
            bar.progress(0.5, text="Through the section...")
            rec["depth"] = K.tolerance_vs_depth(well, dr, depths,
                                                progress=lambda i, n: bar.progress(0.5 + 0.5 * i / n))
            bar.empty()
        st.session_state.kicks[key] = rec
    except Exception as e:  # noqa: BLE001
        st.session_state.kicks[key] = {"ok": False, "error": f"{type(e).__name__}: {e}"}
rec = st.session_state.kicks.get(key)
if rec is None:
    st.stop()
if not rec["ok"]:
    st.error(rec["error"], icon=":material/block:")
    st.stop()
r = rec["r"]

if r.get("zero_fails"):
    st.error(f"Kick tolerance is ZERO at {r['intensity_ppg']:.2f} ppg: the shut-in mud column alone breaks down the "
             f"open hole. The largest intensity the hole takes is {r['max_intensity_ppg']:.2f} ppg.",
             icon=":material/dangerous:")
with st.container(horizontal=True):
    st.metric("Kick tolerance", "not limited" if r.get("unlimited") else V.fmt(r["volume_bbl"], ",.1f", "bbl"),
              border=True, help=(f"No open-hole limit even with {r['volume_bbl']:,.0f} bbl of gas filling the annulus "
                                 "to surface; set a surface rating to check the BOP and wellhead") if r.get("unlimited")
              else "Pit gain at shut-in: the largest gas kick that can be shut in and circulated out")
    st.metric("Governs", r["governing"], border=True, help=r["phase"])
    st.metric("When", "shut in" if r["phase"] == "shut in" else "circulating out", border=True, help=r["phase"])
    st.metric("Kick intensity", f"{r['intensity_ppg']:.2f} ppg", border=True,
              help=f"Largest for a vanishing kick: {r['max_intensity_ppg']:.2f} ppg")
    st.metric("MAASP", V.fmt(r.get("maasp_psi"), ",.0f", "psi"), border=True, help="At the shoe, current mud")
    if not r.get("zero_fails"):
        st.metric("SIDPP / SICP at the limit", f"{r['sidpp_psi']:,.0f} / {r['sicp_psi']:,.0f} psi", border=True)
if r.get("unlimited"):
    st.warning(f"Not limited by the open hole: even with the annulus full of gas to surface ({r['volume_bbl']:,.0f} bbl) "
               "the gas column keeps every open-hole point below fracture. The surface equipment is then the limit"
               + ("." if dr.kick.surface_rating is not None else ": enter its rating on Build the case > Drilling."),
               icon=":material/info:")
elif not r.get("zero_fails"):
    st.caption(f"Shut-in alone would allow {r.get('shut_in_volume_bbl', float('nan')):.1f} bbl; "
               + ("circulating the expanding gas past the weak point is what limits it."
                  if r.get("circulation_governs") else "the shut-in state is the worst (the gas is longest beside the "
                  "BHA and shortens in the wider annulus above).")
               + f" Gas column at shut-in {r['gas_height_ft']:,.0f} ft MD; {r['scf']:,.0f} scf.")

c1, c2 = st.columns(2)
if rec.get("ki"):
    with c1:
        df = pd.DataFrame(rec["ki"])
        ch = alt.Chart(df).mark_line(point=True).encode(
            x=alt.X("intensity_ppg:Q", title="Kick intensity, ppg"),
            y=alt.Y("volume_bbl:Q", title="Kick tolerance, bbl"),
            shape=alt.Shape("unlimited:N", title="Not limited by the open hole"),
            tooltip=[alt.Tooltip("intensity_ppg:Q", format=".2f"), alt.Tooltip("volume_bbl:Q", format=".1f"),
                     "governing:N", "phase:N"])
        rule = alt.Chart(pd.DataFrame({"x": [r["intensity_ppg"]]})).mark_rule(strokeDash=[4, 4], color="#c0392b") \
            .encode(x="x:Q")
        st.markdown("**Against kick intensity**")
        st.altair_chart((ch + rule).properties(height=340))
if rec.get("depth"):
    with c2:
        df = pd.DataFrame(rec["depth"])
        ch = alt.Chart(df).mark_line(point=True).encode(
            x=alt.X("volume_bbl:Q", title="Kick tolerance, bbl"),
            y=alt.Y("bit_md:Q", title="Bit depth, ft MD", scale=alt.Scale(reverse=True, zero=False)),
            order="bit_md:Q", shape=alt.Shape("unlimited:N", title="Not limited by the open hole"),
            tooltip=[alt.Tooltip("bit_md:Q", format=",.0f"), alt.Tooltip("volume_bbl:Q", format=".1f"),
                     alt.Tooltip("max_intensity_ppg:Q", format=".2f"), "governing:N", "phase:N"])
        st.markdown(f"**Through the section** (intensity {r['intensity_ppg']:.2f} ppg)")
        st.altair_chart(ch.properties(height=340))

with st.expander("Check points and limits", icon=":material/table:"):
    st.dataframe(pd.DataFrame([{"Point": p["label"], "TVD, ft": p["tvd"], "Limit, psia": p["p_allow_psia"]}
                               for p in r["points"]]), hide_index=True,
                 column_config={"TVD, ft": st.column_config.NumberColumn(format="%.0f"),
                                "Limit, psia": st.column_config.NumberColumn(format="%.0f")})

st.subheader("Kick tolerance sheet", anchor=False)
from wellsim.reports.document import to_docx, to_pdf  # noqa: E402
from wellsim.reports.procedures import kick_tolerance_sheet  # noqa: E402

doc = kick_tolerance_sheet(case, r, rec.get("ki"), rec.get("depth"))
with st.container(horizontal=True):
    st.download_button("Kick tolerance (PDF)", to_pdf(doc), file_name=f"{case.name}_kick_tolerance.pdf",
                       mime="application/pdf", icon=":material/picture_as_pdf:", type="primary")
    st.download_button("Kick tolerance (Word)", to_docx(doc), file_name=f"{case.name}_kick_tolerance.docx",
                       mime="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
                       icon=":material/description:")
V.messages(r["warnings"])
