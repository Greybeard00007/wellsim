import altair as alt
import numpy as np
import pandas as pd
import streamlit as st

from wellsim.core.constants import PSI_PER_PPG_FT

from wellsim.ui import views as V

st.title("Well design", anchor=False)
st.caption("The well as built in the case: schematic, survey, and the pressure window with the mud weight, "
           "the circulating ECD and the swab and surge EMW against depth.")

d = st.session_state.case
case = V.require_valid(d)
well = case.well
dr = case.drilling
td = well.total_depth_md

left, right = st.columns([1, 2])

# --- schematic ---------------------------------------------------------------------------------
with left:
    st.subheader("Schematic", anchor=False)
    shapes = []
    for h in well.hole:
        top_t, bot_t = well.md_to_tvd(h.top_md), well.md_to_tvd(h.bottom_md)
        r = h.id / 2.0
        if h.kind in ("casing", "liner"):
            for sgn in (-1, 1):
                shapes.append({"x": sgn * r, "x2": sgn * (r + 0.45), "y": top_t, "y2": bot_t,
                               "part": "casing / liner", "label": f"{h.kind} {h.id:g} in ID to {h.bottom_md:,.0f} ft MD"})
        else:
            rc = (h.flow_id) / 2.0
            for sgn in (-1, 1):
                shapes.append({"x": sgn * rc, "x2": sgn * (rc + 0.25), "y": top_t, "y2": bot_t,
                               "part": "open hole", "label": f"open hole {h.id:g} in"
                               + (f", caliper {h.caliper:g} in" if h.caliper else "")})
    if dr is not None:
        z = td
        for c in dr.string:
            length = c.length if c.length is not None else z
            top = max(z - length, 0.0)
            ro, ri = c.od / 2.0, c.id / 2.0
            for sgn in (-1, 1):
                shapes.append({"x": sgn * ri, "x2": sgn * ro, "y": well.md_to_tvd(top), "y2": well.md_to_tvd(z),
                               "part": "drillstring", "label": f"{c.name or 'component'} {c.od:g} x {c.id:g} in"})
            z = top
            if z <= 0:
                break
    elif well.string:
        for s_ in well.string:
            for sgn in (-1, 1):
                shapes.append({"x": sgn * s_.id / 2, "x2": sgn * s_.od / 2, "y": well.md_to_tvd(s_.top_md),
                               "y2": well.md_to_tvd(s_.bottom_md), "part": "drillstring",
                               "label": f"string {s_.od:g} x {s_.id:g} in"})
    sdf = pd.DataFrame(shapes)
    colors = alt.Scale(domain=["casing / liner", "open hole", "drillstring"], range=["#1F3A5F", "#A0522D", "#7A8C9E"])
    sch = alt.Chart(sdf).mark_rect().encode(
        x=alt.X("x:Q", title="Radius, in", scale=alt.Scale(zero=False)), x2="x2:Q",
        y=alt.Y("y:Q", title="TVD, ft", scale=alt.Scale(reverse=True, domain=[0, well.md_to_tvd(td)])), y2="y2:Q",
        color=alt.Color("part:N", scale=colors, legend=alt.Legend(orient="bottom", title=None)),
        tooltip=["label:N"])
    st.altair_chart(sch.properties(height=560))
    if well.shoe_md:
        st.caption(f"Casing shoe {well.shoe_md:,.0f} ft MD ({well.md_to_tvd(well.shoe_md):,.0f} ft TVD); "
                   f"TD {td:,.0f} ft MD ({well.md_to_tvd(td):,.0f} ft TVD). Radial scale exaggerated.")

# --- pressure window ----------------------------------------------------------------------------
with right:
    st.subheader("Pressure window", anchor=False)
    if dr is None:
        st.info("Add a drilling block (mud and pore / fracture window) on **Build the case > Drilling** to see the "
                "window, the ECD and the swab / surge EMW.", icon=":material/info:")
    else:
        from wellsim.core.hydraulics import surge

        bk = dr.backream
        c1, c2, c3 = st.columns(3)
        with c1:
            q_gpm = st.number_input("Circulating rate for ECD, gpm", 0.0, 3000.0,
                                    float(bk.pump_rate if bk else 400.0), 25.0, key="wd_q")
        with c2:
            pull = st.number_input("Pulling speed for swab, ft/min", 0.0, 600.0, float(dr.trip.practical_pull_speed),
                                   5.0, key="wd_pull")
        with c3:
            run = st.number_input("Running speed for surge, ft/min", 0.0, 600.0, 90.0, 5.0, key="wd_run")

        @st.cache_data(max_entries=16, show_spinner="Computing the window...")
        def window_curves(case_json: str, q_gpm: float, pull: float, run: float):
            from wellsim.cases.schema import Case

            c = Case.model_validate_json(case_json)
            hb = surge.mud_model(c.drilling.mud)
            geom = surge.build_geometry(c.well, c.drilling, c.well.total_depth_md)
            mds = list(np.linspace(0.0, c.well.total_depth_md, 61)[1:])
            pf = c.drilling.trip.peak_factor
            warns: list[str] = []
            out = {}
            for key, vp, q in (("Static mud column (ESD)", 0.0, 0.0), (f"ECD at {q_gpm:g} gpm", 0.0, q_gpm / surge.GPM_PER_FT3S),
                               (f"Swab EMW, pulling {pull:g} ft/min", pull / 60.0 * pf, 0.0),
                               (f"Surge EMW, running {run:g} ft/min", -run / 60.0 * pf, 0.0)):
                p = surge.profile(c.well, c.drilling, hb, geom, vp, q, mds, warns)
                out[key] = [(pt["tvd"], pt["emw"]) for pt in p.points]
            return out, warns

        curves, warns = window_curves(case.model_dump_json(), q_gpm, pull, run)
        rows = []
        for name, pts in curves.items():
            rows += [{"TVD, ft": t, "EMW, ppg": e, "Curve": name} for t, e in pts]
        tv = np.linspace(0.0, well.md_to_tvd(td), 61)[1:]
        for t in tv:
            pore, frac = surge._window(dr, t, [])
            rows.append({"TVD, ft": t, "EMW, ppg": pore, "Curve": "Pore pressure"})
            rows.append({"TVD, ft": t, "EMW, ppg": frac, "Curve": "Fracture pressure"})
            rows.append({"TVD, ft": t, "EMW, ppg": pore + dr.trip.swab_margin, "Curve": "Pore + trip margin"})
        wdf = pd.DataFrame(rows)
        order = ["Pore pressure", "Pore + trip margin", "Fracture pressure", "Static mud column (ESD)"] + \
            [k for k in curves if k != "Static mud column (ESD)"]
        palette = ["#B03A2E", "#E59866", "#1F3A5F", "#000000", "#27AE60", "#8E44AD", "#D35400"]
        dash = alt.condition(alt.FieldOneOfPredicate("Curve", ["Pore + trip margin"]), alt.value([4, 3]),
                             alt.value([1, 0]))
        ch = alt.Chart(wdf).mark_line().encode(
            x=alt.X("EMW, ppg:Q", scale=alt.Scale(zero=False)),
            y=alt.Y("TVD, ft:Q", scale=alt.Scale(reverse=True)),
            color=alt.Color("Curve:N", scale=alt.Scale(domain=order, range=palette[:len(order)]),
                            legend=alt.Legend(orient="bottom", columns=2, title=None)),
            strokeDash=dash, order="TVD, ft:Q",
            tooltip=["Curve:N", alt.Tooltip("TVD, ft:Q", format=",.0f"), alt.Tooltip("EMW, ppg:Q", format=".2f")])
        layers = [ch]
        if well.shoe_md:
            shoe_t = well.md_to_tvd(well.shoe_md)
            layers.append(alt.Chart(pd.DataFrame({"y": [shoe_t], "t": [f"shoe {shoe_t:,.0f} ft TVD"]}))
                          .mark_rule(color="#666", strokeDash=[2, 2]).encode(y="y:Q", tooltip=["t:N"]))
        st.altair_chart(alt.layer(*layers).properties(height=560))
        st.caption("Bit on bottom. Swab and surge at the PEAK speed (average x the peak factor). EMW is gauge "
                   "pressure over TVD. Every check the trip schedule makes is against these lines over the open hole.")
        from wellsim.core.hydraulics.mud_pvt import LBM_FT3_PER_PPG, mud_state

        ms = mud_state(dr, well)
        if not ms.constant:
            tvds = np.linspace(0.0, well.md_to_tvd(td), 41)
            mrows = []
            for t_ in tvds:
                T = ms.temperature(t_)
                p_ = ms.static_pressure(t_, dr.trip.surface_pressure)
                mrows.append({"TVD, ft": t_, "Value": ms.density(p_, T) / LBM_FT3_PER_PPG, "Quantity": "Local density, ppg"})
                if t_ > 0:
                    mrows.append({"TVD, ft": t_, "Value": (p_ - 14.696) / (PSI_PER_PPG_FT * t_),
                                  "Quantity": "Static column EMW (ESD), ppg"})
            mdf = pd.DataFrame(mrows)
            st.markdown("**Mud downhole** (static column)")
            st.altair_chart(alt.Chart(mdf).mark_line().encode(
                x=alt.X("Value:Q", title="ppg", scale=alt.Scale(zero=False)),
                y=alt.Y("TVD, ft:Q", scale=alt.Scale(reverse=True)), color=alt.Color("Quantity:N", legend=alt.Legend(
                    orient="bottom", title=None)), order="TVD, ft:Q",
                tooltip=["Quantity:N", alt.Tooltip("TVD, ft:Q", format=",.0f"), alt.Tooltip("Value:Q", format=".3f")])
                .properties(height=300))
            st.caption(f"Surface mud weight {dr.mud.density:.2f} ppg. Temperature {ms.temperature(0):.0f} to "
                       f"{ms.temperature(well.md_to_tvd(td)):.0f} degF, static (geothermal).")
        V.messages(sorted(set(warns)))

if well.survey is not None:
    with st.expander("Survey", icon=":material/explore:"):
        sv = pd.DataFrame([{"MD, ft": p.md, "TVD, ft": p.tvd, "Inclination, deg": well.inclination_at(p.md),
                            "Azimuth, deg": p.azi} for p in well.survey])
        st.dataframe(sv, hide_index=True)
