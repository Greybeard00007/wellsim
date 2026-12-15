"""Rendering helpers for results: metrics, profile and nodal charts, messages."""

from __future__ import annotations

import math

import altair as alt
import numpy as np
import pandas as pd
import streamlit as st

from wellsim.ui.state import case_key, run_solve, strip_kill, validate

__all__ = ["solve_cached", "rate_metrics", "profile_charts", "nodal_chart", "messages", "fmt", "require_valid"]


def fmt(x, spec: str = ",.1f", unit: str = "") -> str:
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "n/a"
    return f"{format(x, spec)}{(' ' + unit) if unit else ''}"


def require_valid(d: dict):
    case, errors = validate(d)
    if case is None:
        st.error("The current case does not validate. Fix it on the **Build the case** page.",
                 icon=":material/error:")
        for e in errors:
            st.markdown(f"- `{e}`")
        st.stop()
    return case


def solve_cached(d: dict, kind: str, label: str) -> dict | None:
    """Look up a result for this exact case; compute it only when ``label`` is clicked.
    ``kind`` 'rate' strips the kill blocks; 'full' keeps them."""
    run_dict = strip_kill(d) if kind == "rate" else d
    key = case_key(run_dict, kind)
    store = st.session_state.results
    rec = store.get(key)
    with st.container(horizontal=True, vertical_alignment="center"):
        clicked = st.button(label, type="primary", icon=":material/play_arrow:", key=f"run_{kind}")
        if rec is not None:
            st.caption(f"Result for the current case, computed in {rec['seconds']:.1f} s")
        else:
            st.caption("No result for the current inputs yet")
    if clicked:
        with st.status("Solving...", expanded=False) as status:
            rec = run_solve(run_dict)
            status.update(label=f"Done in {rec['seconds']:.1f} s" if rec["ok"] else "The solver refused the case",
                          state="complete" if rec["ok"] else "error")
        if len(store) >= 24:
            store.pop(next(iter(store)))
        store[key] = rec
    if rec is not None and not rec["ok"]:
        st.error(rec["error"], icon=":material/block:")
        return None
    return rec


def black_oil_notice() -> None:
    """The banner every black-oil result is shown under: the path has not passed G3."""
    from wellsim.core.solver_black_oil import BLACK_OIL_UNVALIDATED

    st.warning(BLACK_OIL_UNVALIDATED, icon=":material/science:")


def rate_metrics(res) -> None:
    oil = res.fluid_type == "black_oil"
    if oil:
        black_oil_notice()
    with st.container(horizontal=True):
        if oil:
            st.metric("Oil rate", fmt(res.oil_rate, ",.0f", "stb/d"), border=True)
        st.metric("Gas rate", fmt(res.gas_rate, ",.0f", "Mscf/d"), border=True)
        if oil or res.water_rate > 0.0 or (res.inputs or {}).get("liquid"):
            st.metric("Water rate", fmt(res.water_rate, ",.0f", "stb/d"), border=True)
        st.metric("Flowing sandface pressure", fmt(res.pwf, ",.0f", "psia"), border=True)
        st.metric("Drawdown", fmt(res.drawdown, ",.0f", "psi"), border=True)
        ex = res.exit
        if ex is not None:
            st.metric("Exit pressure", fmt(ex.p, ",.1f", "psia"), border=True,
                      delta="choked" if ex.choked else "unchoked", delta_color="off",
                      delta_arrow="off")


def _profile_frame(res, case) -> pd.DataFrame | None:
    pr = res.profile
    if pr is None or len(pr.md) == 0:
        return None
    md = np.asarray(pr.md, dtype=float)
    df = pd.DataFrame({
        "MD, ft": md,
        "TVD, ft": [case.well.md_to_tvd(x) for x in md],
        "Pressure, psia": np.asarray(pr.p, dtype=float),
        "Temperature, degF": np.asarray(pr.t, dtype=float),
        "Velocity, ft/s": np.asarray(pr.v, dtype=float),
        "Mach": np.asarray(pr.mach, dtype=float),
        "Conduit": list(pr.conduit),
    })
    if pr.alpha_g is not None:
        df["Gas fraction (in situ)"] = np.asarray(pr.alpha_g, dtype=float)
        df["Regime"] = list(pr.regime)
    return df.sort_values("MD, ft")


def profile_charts(res, case, key: str) -> None:
    df = _profile_frame(res, case)
    if df is None:
        st.info("No profile: the well is not flowing at these inputs.", icon=":material/info:")
        return
    options = [c for c in ("Pressure, psia", "Temperature, degF", "Gas fraction (in situ)", "Velocity, ft/s", "Mach")
               if c in df]
    pick = st.pills("Show", options, default=options[:3], selection_mode="multi", key=f"prof_{key}")
    pick = pick or options[:1]
    cols = st.columns(len(pick))
    for col, var in zip(cols, pick):
        with col:
            tooltip = ["MD, ft:Q", "TVD, ft:Q", f"{var}:Q", "Conduit:N"] + (["Regime:N"] if "Regime" in df else [])
            ch = (
                alt.Chart(df)
                .mark_line(interpolate="linear")
                .encode(
                    x=alt.X(f"{var}:Q", scale=alt.Scale(zero=False)),
                    y=alt.Y("TVD, ft:Q", scale=alt.Scale(reverse=True)),
                    order="MD, ft:Q",
                    tooltip=tooltip,
                )
                .properties(height=420)
            )
            st.altair_chart(ch)
    with st.expander("Profile table"):
        st.dataframe(df, hide_index=True)


def nodal_chart(res) -> None:
    n = res.nodal
    if n is None or not n.q_scan:
        return
    oil = res.fluid_type == "black_oil"
    qlab = "Oil rate, stb/d" if oil else "Gas rate, Mscf/d"
    rows = []
    for q, pi, pv in zip(n.q_scan, n.pwf_ipr, n.pwf_vlp):
        if pi is not None:
            rows.append({qlab: q, "Sandface pressure, psia": pi, "Curve": "Inflow (IPR)"})
        if pv is not None and q is not None:
            rows.append({qlab: q, "Sandface pressure, psia": pv, "Curve": "Outflow (VLP)"})
    if not rows:
        return
    df = pd.DataFrame(rows)
    lines = (
        alt.Chart(df)
        .mark_line(point=True)
        .encode(x=alt.X(f"{qlab}:Q"), y=alt.Y("Sandface pressure, psia:Q", scale=alt.Scale(zero=False)),
                color=alt.Color("Curve:N"), tooltip=[f"{qlab}:Q", "Sandface pressure, psia:Q", "Curve:N"])
    )
    pts = pd.DataFrame([{qlab: i.q, "Sandface pressure, psia": i.pwf,
                         "Root": "stable (operating point)" if i is n.operating else
                         ("stable" if i.stable else "unstable")} for i in n.intersections])
    layers = [lines]
    if len(pts):
        layers.append(alt.Chart(pts).mark_point(size=160, filled=True, shape="diamond").encode(
            x=f"{qlab}:Q", y="Sandface pressure, psia:Q", color=alt.Color("Root:N"),
            tooltip=[f"{qlab}:Q", "Sandface pressure, psia:Q", "Root:N"]))
    st.altair_chart(alt.layer(*layers).resolve_scale(color="independent").properties(height=380))
    st.caption("Scanned sandface pressures between ambient and reservoir pressure. Points where the "
               "wellbore cannot pass the inflow rate have no outflow value.")


def messages(warnings: list[str], notes: list[str] | None = None, range_warnings: list[str] | None = None) -> None:
    if warnings:
        with st.expander(f"Assumptions and warnings ({len(warnings)})", icon=":material/warning:", expanded=True):
            for w in warnings:
                st.markdown(f"- {w}")
    if notes:
        with st.expander(f"Notes ({len(notes)})", icon=":material/notes:"):
            for n in notes:
                st.markdown(f"- {n}")
    if range_warnings:
        with st.expander(f"Correlations used outside their published range ({len(range_warnings)})",
                         icon=":material/rule:"):
            for r in range_warnings:
                st.markdown(f"- {r}")
