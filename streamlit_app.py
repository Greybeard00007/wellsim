"""wellsim: steady-state blowout-rate and dynamic-kill modeling.

Run from the repository root:

    .venv\\Scripts\\streamlit run streamlit_app.py

The UI only builds cases and displays results; every number comes from wellsim.core, the
same code the test suite checks.
"""

from pathlib import Path

import streamlit as st

from wellsim.ui.state import case_to_yaml, case_from_yaml_text, list_examples, load_example_dict, validate

ASSETS = Path(__file__).parent / "wellsim" / "ui" / "assets"
st.set_page_config(
    page_title="WellSim — Blowout & Dynamic Kill — Kirk Keel",
    page_icon=str(ASSETS / "icon.svg"),
    layout="wide",
)
st.logo(str(ASSETS / "logo.svg"), icon_image=str(ASSETS / "icon.svg"), size="large")

DEFAULT_EXAMPLE = "dry_gas_vertical.yaml"

st.session_state.setdefault("case", None)
st.session_state.setdefault("case_rev", 0)  # bumped on every load so form widgets re-read the case
st.session_state.setdefault("results", {})
if st.session_state.case is None:
    st.session_state.case = load_example_dict(DEFAULT_EXAMPLE)


def _set_case(d: dict) -> None:
    st.session_state.case = d
    st.session_state.case_rev += 1


page = st.navigation(
    {
        "Model": [
            st.Page("wellsim/ui/app_pages/model.py", title="Build the case", icon=":material/construction:",
                    default=True),
        ],
        "Results": [
            st.Page("wellsim/ui/app_pages/blowout.py", title="Blowout rate", icon=":material/local_fire_department:"),
            st.Page("wellsim/ui/app_pages/kill.py", title="Dynamic kill", icon=":material/water_drop:"),
        ],
        "Drilling": [
            st.Page("wellsim/ui/app_pages/well_design.py", title="Well design", icon=":material/stacked_line_chart:"),
            st.Page("wellsim/ui/app_pages/kick_tolerance.py", title="Kick tolerance", icon=":material/warning:"),
            st.Page("wellsim/ui/app_pages/tripping.py", title="Tripping and pump-out", icon=":material/swap_vert:"),
            st.Page("wellsim/ui/app_pages/gel_breaking.py", title="Gel breaking", icon=":material/hourglass_top:"),
            st.Page("wellsim/ui/app_pages/mpd.py", title="Managed pressure drilling", icon=":material/compress:"),
            st.Page("wellsim/ui/app_pages/backreaming.py", title="Backreaming", icon=":material/rotate_right:"),
            st.Page("wellsim/ui/app_pages/transient.py", title="Transient surge", icon=":material/waves:"),
        ],
        "Studies": [
            st.Page("wellsim/ui/app_pages/sweep.py", title="Parameter sweep", icon=":material/tune:"),
            st.Page("wellsim/ui/app_pages/pvt_sensitivity.py", title="PVT sensitivity", icon=":material/science:"),
            st.Page("wellsim/ui/app_pages/monte_carlo.py", title="Monte Carlo", icon=":material/casino:"),
        ],
    },
    position="sidebar",
)

with st.sidebar:
    st.caption("Blowout & Dynamic Kill · Kirk Keel")
    case = st.session_state.case
    _, errors = validate(case)
    st.caption("Current case")
    st.markdown(f"**{case.get('name', 'unnamed')}**")
    if errors:
        st.badge(f"{len(errors)} input problem{'s' if len(errors) > 1 else ''}", icon=":material/error:",
                 color="red")
    else:
        st.badge("Valid", icon=":material/check_circle:", color="green")
    st.caption(f"Fluid: {case['fluid']['type'].replace('_', ' ')}  ·  flow path: {case['flow_path'].replace('_', ' ')}")

    with st.popover("Open a case", icon=":material/folder_open:", width="stretch"):
        ex = st.selectbox("Example", list_examples(), key="sidebar_example")
        if st.button("Load example", icon=":material/upload_file:", width="stretch"):
            _set_case(load_example_dict(ex))
            st.rerun()
        up = st.file_uploader("Or upload a YAML / JSON case", type=["yaml", "yml", "json"], key="sidebar_upload")
        if up is not None and st.button("Load uploaded file", icon=":material/upload:", width="stretch"):
            try:
                _set_case(case_from_yaml_text(up.getvalue().decode("utf-8")))
                st.rerun()
            except Exception as e:  # noqa: BLE001 - shown to the user
                st.error(f"Could not load the file: {e}")
    st.download_button(
        "Save case as YAML", case_to_yaml(case), file_name=f"{case.get('name', 'case')}.yaml",
        mime="text/yaml", icon=":material/download:", width="stretch",
    )
    st.caption("Steady state. Every assumption the solver makes is listed as a warning on its result.")

page.run()
