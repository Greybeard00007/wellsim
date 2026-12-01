"""UI smoke test: every page of the Streamlit app renders without an exception for each
shipped example (no solve is run; the buttons are not pressed). COMPUTED: a wiring check,
not a physics check. The solves behind the buttons are the same functions the rest of the
suite pins."""

from pathlib import Path

import pytest

st_testing = pytest.importorskip("streamlit.testing.v1")

from wellsim.ui.state import list_examples, load_example_dict  # noqa: E402

APP = str(Path(__file__).resolve().parents[2] / "streamlit_app.py")
PAGES = ["model", "well_design", "blowout", "kill", "tripping", "backreaming", "transient", "sweep", "pvt_sensitivity", "monte_carlo"]


@pytest.mark.parametrize("example", list_examples())
def test_every_page_renders(example):
    at = st_testing.AppTest.from_file(APP, default_timeout=60)
    at.run()
    assert not at.exception
    at.session_state["case"] = load_example_dict(example)
    at.session_state["case_rev"] += 1
    for p in PAGES:
        at.switch_page(f"wellsim/ui/app_pages/{p}.py").run()
        assert not at.exception, (example, p, [str(e.value) for e in at.exception])
