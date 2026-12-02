"""UI smoke test: every page of the Streamlit app renders without an exception for each
shipped example (no solve is run; the buttons are not pressed). COMPUTED: a wiring check,
not a physics check. The solves behind the buttons are the same functions the rest of the
suite pins."""

from pathlib import Path

import pytest

st_testing = pytest.importorskip("streamlit.testing.v1")

from wellsim.ui.state import list_examples, load_example_dict  # noqa: E402

APP = str(Path(__file__).resolve().parents[2] / "streamlit_app.py")
PAGES = ["model", "well_design", "kick_tolerance", "blowout", "kill", "tripping", "gel_breaking", "mpd", "backreaming", "transient", "sweep", "pvt_sensitivity", "monte_carlo"]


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


def test_kick_tolerance_page_computes():
    """Press the button on the kick tolerance page (drilling_trip) and render the result and the
    PDF/Word sheet. COMPUTED: a wiring check."""
    at = st_testing.AppTest.from_file(APP, default_timeout=120)
    at.run()
    at.session_state["case"] = load_example_dict("drilling_trip.yaml")
    at.session_state["case_rev"] += 1
    at.switch_page("wellsim/ui/app_pages/kick_tolerance.py").run()
    at.button[0].click().run()
    assert not at.exception, [str(e.value) for e in at.exception]
    assert any(m.label == "Kick tolerance" for m in at.metric)


def test_gel_breaking_page_computes():
    """Press the button on the gel-breaking page (drilling_trip) and render the result and the PDF/Word
    sheet. COMPUTED: a wiring check."""
    at = st_testing.AppTest.from_file(APP, default_timeout=120)
    at.run()
    at.session_state["case"] = load_example_dict("drilling_trip.yaml")
    at.session_state["case_rev"] += 1
    at.switch_page("wellsim/ui/app_pages/gel_breaking.py").run()
    at.button[0].click().run()
    assert not at.exception, [str(e.value) for e in at.exception]
    assert any(m.label == "Standpipe to break circulation" for m in at.metric)


def test_mpd_page_computes():
    """Q7: press the button on the MPD page (drilling_mpd) and render the result and the PDF/Word sheet.
    COMPUTED: a wiring check."""
    at = st_testing.AppTest.from_file(APP, default_timeout=120)
    at.run()
    at.session_state["case"] = load_example_dict("drilling_mpd.yaml")
    at.session_state["case_rev"] += 1
    at.switch_page("wellsim/ui/app_pages/mpd.py").run()
    at.button[0].click().run()
    assert not at.exception, [str(e.value) for e in at.exception]
    assert any(m.label == "SBP on connection" for m in at.metric)


def test_transient_page_shows_the_elastic_string():
    """Q6: simulate a stand on the transient page (drilling_trip, elastic default) and render the block-against-bit
    chart and metrics. COMPUTED: a wiring check."""
    at = st_testing.AppTest.from_file(APP, default_timeout=300)
    at.run()
    at.session_state["case"] = load_example_dict("drilling_trip.yaml")
    at.session_state["case_rev"] += 1
    at.switch_page("wellsim/ui/app_pages/transient.py").run()
    at.button[0].click().run()
    assert not at.exception, [str(e.value) for e in at.exception]
    assert any(m.label == "String period" for m in at.metric)
