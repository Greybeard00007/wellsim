import altair as alt
import pandas as pd
import streamlit as st

from wellsim.ui import views as V
from wellsim.ui.state import case_key

st.title("Managed pressure drilling", anchor=False)
st.caption("Surface back pressure (SBP) on a rotating control device holds the pressure at the control point "
           "constant: pumps on, on connections and while stripping out of hole. Every open-hole point is kept between "
           "pore + trip margin and fracture - trip margin, and the SBP inside the choke and RCD limits.")

d = st.session_state.case
case = V.require_valid(d)
if case.drilling is None:
    st.info("This case has no drilling block. Add the mud, pressure window and drillstring on "
            "**Build the case > Drilling**, or open the example drilling_mpd.yaml.", icon=":material/info:")
    st.stop()
dr = case.drilling
if dr.mpd is None:
    st.info("This case has no MPD settings. Turn on **Managed pressure drilling** on **Build the case > Drilling** "
            "(drilling rate, target, RCD ratings), or open the example drilling_mpd.yaml.", icon=":material/info:")
    st.stop()

key = case_key({"well": d["well"], "drilling": d["drilling"]}, "mpd")
st.session_state.setdefault("mpds", {})
if st.button("Compute MPD schedule", type="primary", icon=":material/play_arrow:"):
    from wellsim.core.hydraulics import mpd

    try:
        with st.spinner("Solving the SBP at every station..."):
            st.session_state.mpds[key] = {"ok": True, "a": mpd.analysis(case.well, dr)}
    except Exception as e:  # noqa: BLE001
        st.session_state.mpds[key] = {"ok": False, "error": f"{type(e).__name__}: {e}"}
rec = st.session_state.mpds.get(key)
if rec is None:
    st.stop()
if not rec["ok"]:
    st.error(rec["error"], icon=":material/block:")
    st.stop()
a = rec["a"]
rows, conn = a["rows"], a["connection"]
bot = rows[0]
worst = min(rows, key=lambda r: r["v_cbhp_ft_min"])

with st.container(horizontal=True):
    st.metric("Target", f"{a['target_emw']:.2f} ppg", border=True,
              help=f"Held at {a['control_md']:,.0f} ft MD (pore {a['control_pore_emw']:.2f}, fracture "
                   f"{a['control_frac_emw']:.2f} ppg)")
    st.metric("SBP drilling", V.fmt(conn[0]["sbp_set"], ",.0f", "psi"), border=True,
              help=f"Pumps on at {a['pump_rate_gpm']:g} gpm, bit on bottom")
    st.metric("SBP on connection", V.fmt(max(bot["sbp_static"], 0.0), ",.0f", "psi"), border=True,
              help="Pumps off, bit on bottom: replaces the annulus friction")
    st.metric("SBP window at rest", f"{max(bot['static_lo'], 0):,.0f} to {bot['static_hi']:,.0f} psi", border=True,
              help="Any SBP with the pumps off must stay in this range for every open-hole point")
    st.metric("Max stripping speed", f"{worst['v_cbhp_ft_min']:.0f} ft/min", border=True,
              help=f"Average, choke compensating the swab; tightest at {worst['bit_md']:,.0f} ft MD")

for f in a["flags"]:
    (st.error if f["level"] == "error" else st.warning)(
        f["text"], icon=":material/dangerous:" if f["level"] == "error" else ":material/warning:")
if not a["flags"]:
    st.success("Every station, the connection ramp, the gel start and the cap pass at the stated settings.",
               icon=":material/check_circle:")

c1, c2 = st.columns(2)
with c1:
    st.markdown("**SBP against bit depth**")
    long = pd.concat([pd.DataFrame({"Bit, ft MD": [r["bit_md"] for r in rows],
                                    "SBP, psi": [r[k] for r in rows], "Case": lab})
                      for k, lab in (("sbp_static", "at rest"), ("sbp_circ", f"circulating {a['pump_rate_gpm']:g} gpm"),
                                     ("sbp_strip", f"stripping {a['strip_speed_ft_min']:g} ft/min"))])
    band = pd.DataFrame({"Bit, ft MD": [r["bit_md"] for r in rows], "lo": [max(r["static_lo"], 0.0) for r in rows],
                         "hi": [r["static_hi"] for r in rows]})
    area = alt.Chart(band).mark_area(opacity=0.25, orient="horizontal").encode(
        y=alt.Y("Bit, ft MD:Q", scale=alt.Scale(reverse=True)), x=alt.X("lo:Q", title="SBP, psi"), x2="hi:Q",
        tooltip=["Bit, ft MD:Q", alt.Tooltip("lo:Q", format=",.0f"), alt.Tooltip("hi:Q", format=",.0f")])
    lines = alt.Chart(long).mark_line(point=True).encode(
        x="SBP, psi:Q", y=alt.Y("Bit, ft MD:Q", scale=alt.Scale(reverse=True)), order="Bit, ft MD:Q",
        color=alt.Color("Case:N", legend=alt.Legend(orient="bottom")),
        tooltip=["Bit, ft MD:Q", "Case:N", alt.Tooltip("SBP, psi:Q", format=",.0f")])
    lims = [(a["min_sbp"], "choke minimum")]
    if a["rcd_dynamic"] is not None:
        lims.append((a["rcd_dynamic"], "RCD dynamic"))
    if a["rcd_static"] is not None:
        lims.append((a["rcd_static"], "RCD static"))
    rules = alt.Chart(pd.DataFrame({"x": [x for x, _ in lims], "what": [w for _, w in lims]})).mark_rule(
        strokeDash=[4, 4], color="#c0392b").encode(x="x:Q", tooltip=["what:N", "x:Q"])
    st.altair_chart((area + lines + rules).properties(height=380))
    st.caption("Shaded: the open-hole SBP window at rest.")
with c2:
    st.markdown("**Connection ramp, bit on bottom**")
    cdf = pd.DataFrame([{"Pump, gpm": s["rate_gpm"], "SBP, psi": s["sbp_set"], "BHP, ppg": s["bhp_emw"],
                         "Pore margin, psi": s["pore_margin_psi"], "Frac margin, psi": s["frac_margin_psi"],
                         "OK": s["ok"]} for s in conn])
    st.altair_chart(alt.Chart(cdf).mark_line(point=True, interpolate="step-after").encode(
        x=alt.X("Pump, gpm:Q", scale=alt.Scale(reverse=True)), y="SBP, psi:Q",
        tooltip=["Pump, gpm:Q", alt.Tooltip("SBP, psi:Q", format=",.0f")]).properties(height=220))
    st.dataframe(cdf, hide_index=True, column_config={
        "BHP, ppg": st.column_config.NumberColumn(format="%.2f"),
        **{c: st.column_config.NumberColumn(format="%.0f") for c in ("Pump, gpm", "SBP, psi", "Pore margin, psi",
                                                                     "Frac margin, psi")}})
    g = a["gel_start"]
    if g is not None:
        st.caption(f"Breaking circulation after a {g['t_min']:g}-min connection: the gel adds {g['gel_ctrl_psi']:,.0f} "
                   f"psi at the control point, so start the pumps at {g['sbp_start']:,.0f} psi SBP.")

st.markdown("**Stripping out of hole**")
df = pd.DataFrame([{
    "Bit, ft MD": r["bit_md"], "At rest, psi": r["sbp_static"], "Window low, psi": max(r["static_lo"], 0.0),
    "Window high, psi": r["static_hi"], "Circulating, psi": r["sbp_circ"], "Stripping, psi": r["sbp_strip"],
    "Strip OK": r["strip_ok"], "Max, choke compensating, ft/min": r["v_cbhp_ft_min"],
    "Max, choke fixed, ft/min": r["v_fixed_ft_min"]} for r in rows])
st.dataframe(df, hide_index=True, column_config={c: st.column_config.NumberColumn(format="%.0f") for c in df.columns
                                                 if c != "Strip OK"})
st.caption(f"Stripping SBP at {a['strip_speed_ft_min']:g} ft/min average with the choke holding the control point on "
           f"target; speeds are averages (peak / {a['peak_factor']:g}).")

cap = a["cap"]
if cap is not None:
    st.markdown(f"**Heavy cap: {cap['cap_density']:g} ppg spotted with the bit at {cap['spot_md']:,.0f} ft MD**")
    st.dataframe(pd.DataFrame([{
        "Hole kept full with": ("cap-weight mud" if k == "cap" else "active mud")
        + (" (recommended)" if k == cap["recommended"] else ""),
        "Cap to, ft MD": f.get("h_in_md"), "Spotted, bbl": f.get("volume_bbl"), "Pipe in, psi": f.get("dp_in"),
        "Pipe out, psi": f.get("dp_out"), "OK": f.get("ok"), "Why not": f.get("reason", "")}
        for k, f in cap["fills"].items()]), hide_index=True,
        column_config={c: st.column_config.NumberColumn(format="%.0f") for c in ("Cap to, ft MD", "Spotted, bbl",
                                                                               "Pipe in, psi", "Pipe out, psi")})
    st.caption(f"Needed over the mud column: {cap['dp_req']:,.0f} psi; the fracture limit allows {cap['dp_max']:,.0f}.")
mr = a["mud_range"]
st.caption("MPD mud-weight range at TD: "
           + (f"{mr['lightest']:.2f}" if mr["lightest"] is not None else "n/a") + " to "
           + (f"{mr['heaviest']:.2f}" if mr["heaviest"] is not None else "n/a")
           + " ppg (lightest: the SBP reaches an RCD rating; heaviest: the drilling SBP falls to the choke minimum).")

st.subheader("MPD sheet", anchor=False)
from wellsim.reports.document import to_docx, to_pdf  # noqa: E402
from wellsim.reports.procedures import mpd_sheet  # noqa: E402

doc = mpd_sheet(case, a)
with st.container(horizontal=True):
    st.download_button("MPD sheet (PDF)", to_pdf(doc), file_name=f"{case.name}_mpd.pdf", mime="application/pdf",
                       icon=":material/picture_as_pdf:", type="primary")
    st.download_button("MPD sheet (Word)", to_docx(doc), file_name=f"{case.name}_mpd.docx",
                       mime="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
                       icon=":material/description:")
V.messages(a["warnings"])
