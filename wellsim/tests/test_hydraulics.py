"""D2/D3: Herschel-Bulkley rheology, exact laminar slot and pipe flow, turbulence blend, swab /
surge profiles, the trip schedule and the procedures.

The laminar checks compare the general closed-form solution in laminar.py against INDEPENDENT
textbook closed forms for special cases (Newtonian Couette-Poiseuille, Hagen-Poiseuille,
Buckingham-Reiner, the Bingham slot, the power-law pipe): different formulas, the same
physics, so agreement to 1e-9 says the general integral is right. Those special-case forms
are standard results (MEMORY as to their printed form); they are re-derivable and the test
tolerance is machine-level, not fitted.
"""

from __future__ import annotations

import io
import math
import zipfile
import xml.dom.minidom

import pytest

from wellsim.cases.loader import load_case
from wellsim.core.hydraulics import flow, laminar as L, surge
from wellsim.core.hydraulics.rheology import HerschelBulkley, RPM_TO_PER_S, fit_api, fit_least_squares

FANN = {600: 62, 300: 40, 200: 32, 100: 23, 6: 8, 3: 7}


@pytest.fixture
def trip_case(examples_dir):
    return load_case(examples_dir / "drilling_trip.yaml")


# --- rheology --------------------------------------------------------------------------------------

def test_api_fit_reproduces_its_own_points():
    hb = fit_api(FANN)
    # COMPUTED: the three-point fit passes through the 300 and 600 readings by construction
    assert hb.dial(300) == pytest.approx(40.0, rel=1e-12)
    assert hb.dial(600) == pytest.approx(62.0, rel=2e-3)  # n carries the 3.32 ~ 1/log10(2) rounding
    assert hb.tau_y == 2 * 7 - 8


def test_least_squares_fit_is_no_worse_than_api():
    a, b = fit_api(FANN), fit_least_squares(FANN)
    assert b.fit_rms <= a.fit_rms + 1e-12  # COMPUTED: it minimises the same residual


def test_bingham_and_newtonian_constructors():
    hb = HerschelBulkley.bingham(20.0, 10.0)
    # COMPUTED: 1 cp = 2.0885434e-3 lbf s / 100 ft2; stress at 511 1/s = YP + PV x 511 in those units
    assert hb.stress(300 * RPM_TO_PER_S) == pytest.approx(10.0 + 20.0 * 2.0885434e-3 * 300 * RPM_TO_PER_S, rel=1e-12)
    assert HerschelBulkley.newtonian(1.0).n == 1.0


# --- exact laminar --------------------------------------------------------------------------------

def test_slot_newtonian_couette_poiseuille():
    hb = HerschelBulkley.newtonian(20.0)
    mu = hb.k_psf
    h, vp = 0.1, 0.5
    for g in (0.5, -0.3, 2.0, 1e-4):
        # q = V_p h / 2 + G h^3 / (12 mu): the plane Couette-Poiseuille closed form
        assert L.slot_flow(hb, g, vp, h) == pytest.approx(vp * h / 2 + g * h ** 3 / (12 * mu), rel=1e-9)


def test_pipe_newtonian_hagen_poiseuille():
    hb = HerschelBulkley.newtonian(35.0)
    r = 0.15
    for g in (0.4, -0.7):
        assert L.pipe_flow(hb, g, r) == pytest.approx(math.pi * g * r ** 4 / (8 * hb.k_psf), rel=1e-9)


def test_pipe_bingham_buckingham_reiner():
    hb = HerschelBulkley.bingham(25.0, 15.0)
    mu, ty = hb.k_psf, hb.tau_y_psf
    r = 0.12
    # above the yield gradient 2 tau_y / r = 2.5 lbf/ft3, where the closed form applies
    for g in (3.0, 10.0, 40.0):
        tw = g * r / 2
        x = ty / tw
        expect = math.pi * r ** 4 * g / (8 * mu) * (1 - 4 / 3 * x + x ** 4 / 3)
        assert L.pipe_flow(hb, g, r) == pytest.approx(expect, rel=1e-9)
    # below the yield gradient nothing moves
    assert L.pipe_flow(hb, 0.9 * 2 * ty / r, r) == 0.0


def test_slot_bingham_stationary_walls():
    hb = HerschelBulkley.bingham(25.0, 15.0)
    mu, ty = hb.k_psf, hb.tau_y_psf
    h = 0.08
    # above the yield gradient 2 tau_y / h = 3.75 lbf/ft3
    for g in (5.0, 20.0):
        tw = g * h / 2
        x = ty / tw
        expect = g * h ** 3 / (12 * mu) * (1 - 1.5 * x + 0.5 * x ** 3)
        assert L.slot_flow(hb, g, 0.0, h) == pytest.approx(expect, rel=1e-9)


def test_pipe_power_law():
    hb = HerschelBulkley(0.0, 0.6, 0.65)
    k, n = hb.k_psf, hb.n
    r = 0.1
    g = 2.0
    tw = g * r / 2
    assert L.pipe_flow(hb, g, r) == pytest.approx(math.pi * r ** 3 * n / (3 * n + 1) * (tw / k) ** (1 / n), rel=1e-9)


@pytest.mark.parametrize("vp", [0.0, 0.7, -1.2])
def test_inversions_round_trip(vp):
    hb = fit_api(FANN)
    h, r = 0.09, 0.14
    for q in (0.02, -0.03, 0.0):
        g = L.slot_gradient(hb, q, vp, h)
        assert L.slot_flow(hb, g, vp, h) == pytest.approx(q, abs=1e-10)
    for q in (0.05, -0.02):
        g = L.pipe_gradient(hb, q, r)
        assert L.pipe_flow(hb, g, r) == pytest.approx(q, rel=1e-8)


def test_fluid_at_rest_has_no_friction():
    hb = fit_api(FANN)  # yield stress present
    assert L.slot_gradient(hb, 0.0, 0.0, 0.1) == 0.0
    assert L.pipe_gradient(hb, 0.0, 0.1) == 0.0


def test_turbulence_blend_is_continuous_and_monotone():
    hb = fit_api(FANN)
    rho = 12.5 * 7.480519480
    gs = [flow.pipe(hb, rho, q, 4.276).g for q in [0.05 * i for i in range(1, 60)]]
    assert all(b > a for a, b in zip(gs, gs[1:]))  # COMPUTED: friction rises with rate through transition
    regimes = {flow.pipe(hb, rho, q, 4.276).regime for q in (0.05, 2.5)}
    assert regimes == {"laminar", "turbulent"}


# --- swab / surge -----------------------------------------------------------------------------------

def test_static_profile_is_the_mud_column(trip_case):
    hb = surge.mud_model(trip_case.drilling.mud)
    geom = surge.build_geometry(trip_case.well, trip_case.drilling, 12000.0)
    p = surge.profile(trip_case.well, trip_case.drilling, hb, geom, 0.0, 0.0)
    for pt in p.points:
        # COMPUTED: surface 14.696 + rho TVD / 144, EMW exactly the mud weight
        assert pt["emw"] == pytest.approx(12.5, rel=1e-12)
    assert p.friction_psi == 0.0


def test_closed_end_newtonian_surge_matches_hand_formula(trip_case):
    d = trip_case.model_dump()
    d["drilling"]["mud"] = {"density": 10.0, "pv": 30.0, "yp": 0.0}
    d["drilling"]["string"] = [{"name": "pipe", "od": 5.0, "id": 4.276}]
    d["well"]["hole"] = [{"top_md": 0, "bottom_md": 12000, "id": 8.5, "kind": "casing"}]
    d["well"]["formation_strength"] = None
    c = type(trip_case).model_validate(d)
    hb = surge.mud_model(c.drilling.mud)
    geom = surge.build_geometry(c.well, c.drilling, 12000.0)
    vp = -1.0  # running in at 1 ft/s
    p = surge.profile(c.well, c.drilling, hb, geom, vp, 0.0, [12000.0])
    do, di = 8.5 / 12, 5.0 / 12
    h, w = (do - di) / 2, math.pi * (do + di) / 2
    q = -vp * math.pi * di ** 2 / 4 / w  # closed-end displacement up the annulus, per unit width
    g = 12 * hb.k_psf * (q - vp * h / 2) / h ** 3  # Newtonian Couette-Poiseuille solved for G
    # laminar here (checked), so the profile friction is G L / 144 exactly
    assert flow.annulus(hb, 10.0 * 7.480519480, q * w, vp, 8.5, 5.0).regime == "laminar"
    assert p.friction_psi == pytest.approx(g * 12000.0 / 144.0, rel=1e-8)
    assert p.friction_psi > 0.0  # surge raises bottomhole pressure


def test_swab_grows_with_speed_and_open_end_swabs_less(trip_case):
    hb = surge.mud_model(trip_case.drilling.mud)
    geom = surge.build_geometry(trip_case.well, trip_case.drilling, 12000.0)
    fr = [surge.profile(trip_case.well, trip_case.drilling, hb, geom, v, 0.0, [12000.0]).friction_psi
          for v in (0.1, 0.5, 1.0, 2.0)]
    assert all(b < a < 0 for a, b in zip(fr, fr[1:]))  # swab: negative and growing
    d = trip_case.model_dump()
    d["drilling"]["bit"]["float_valve"] = False
    c = type(trip_case).model_validate(d)
    po = surge.profile(c.well, c.drilling, hb, geom, 1.0, 0.0, [12000.0])
    assert po.open_end and po.q_rel is not None
    assert fr[2] < po.friction_psi < 0  # COMPUTED: part of the displacement comes down the bore


def test_trip_schedule_example(trip_case):
    s = surge.schedule(trip_case.well, trip_case.drilling)
    td = s["rows"][0]
    assert td["bit_md"] == 12000.0
    # COMPUTED regression pins at the 0.5% bisection tolerance on speed
    assert td["pull_avg_ft_min"] == pytest.approx(43.6, rel=0.01)
    assert td["pump_out"] and td["feasible"]
    assert td["q_min_gpm"] <= td["q_max_gpm"]
    # pulling speed limits relax as the bit comes up (less pipe to drag, less open hole below)
    pulls = [r["pull_avg_ft_min"] for r in s["rows"]]
    assert all(b >= a for a, b in zip(pulls, pulls[1:]))
    # the pump-out rate window really works: at q_min the swab margin holds at the practical speed
    hb = s["mud"]
    geom = surge.build_geometry(trip_case.well, trip_case.drilling, 12000.0)
    tr = trip_case.drilling.trip
    v = tr.practical_pull_speed / 60.0 * tr.peak_factor
    m = surge.profile(trip_case.well, trip_case.drilling, hb, geom, v, td["q_min_gpm"] / surge.GPM_PER_FT3S * 1.001).min_swab_margin
    assert m >= 0.0


# --- procedures -------------------------------------------------------------------------------------

def test_trip_procedure_renders_both_formats(trip_case):
    from wellsim.reports.document import to_docx, to_pdf
    from wellsim.reports.procedures import trip_out_procedure

    doc = trip_out_procedure(trip_case, surge.schedule(trip_case.well, trip_case.drilling))
    pdf = to_pdf(doc)
    assert pdf[:5] == b"%PDF-"
    z = zipfile.ZipFile(io.BytesIO(to_docx(doc)))
    for n in z.namelist():
        if n.endswith((".xml", ".rels")):
            xml.dom.minidom.parseString(z.read(n))
    body = z.read("word/document.xml").decode()
    assert "Trip schedule" in body and "PUMP OUT" in body and "word/media/image1.png" in z.namelist()


def test_kill_procedure_without_design_rate_says_so(trip_case):
    from types import SimpleNamespace

    from wellsim.reports.document import to_docx
    from wellsim.reports.procedures import kill_procedure

    d = trip_case.model_dump()
    d["dynamic_kill"] = {"rho_k": 14.0, "mu_k": 10.0}
    c = type(trip_case).model_validate(d)
    res = SimpleNamespace(fluid_type="dry_gas", oil_rate=0.0, gas_rate=150000.0, water_rate=0.0, pwf=5000.0,
                          reservoir_pressure=7400.0, warnings=["w1"],
                          kill={"rho_k_ppg": 14.0, "z_inj_tvd_ft": 11950.0, "q_k_min": {"q_k_min_bpm": 40.0},
                                "static_hold": {"ok": True, "margin_psi": 1200.0}, "blount_soeiinah": {"q_bpm": 30.0}})
    body = zipfile.ZipFile(io.BytesIO(to_docx(kill_procedure(c, res)))).read("word/document.xml").decode()
    assert "NOT SET" in body and "40.00 bbl/min" in body


def test_trip_procedure_uses_transient_speeds_when_checked(trip_case):
    """Q3b wiring, on a schedule dict marked dynamic (the transient search itself is proven in
    test_transient): the procedure must print the checked speeds, the stand timing, and the hold
    point, and must not print the steady speeds as the schedule."""
    from wellsim.reports.document import to_docx
    from wellsim.reports.procedures import trip_out_procedure

    s = surge.schedule(trip_case.well, trip_case.drilling)
    for r in s["rows"]:
        r.update({"pull_dyn_avg_ft_min": 0.5 * r["pull_avg_ft_min"], "pull_dyn_s_per_stand": 2 * r["pull_s_per_stand"],
                  "run_dyn_avg_ft_min": 0.5 * r["run_avg_ft_min"], "run_dyn_s_per_stand": 2 * r["run_s_per_stand"],
                  "pump_out_dynamic": True, "q_min_gpm": 100.0, "q_max_gpm": 500.0, "feasible": True})
    s["dynamic"] = True
    body = zipfile.ZipFile(io.BytesIO(to_docx(trip_out_procedure(trip_case, s)))).read("word/document.xml").decode()
    assert "TRANSIENT-CHECKED" in body and "HOLD POINT" in body and "Bring each stand to speed over at least 3 s" in body
    td = s["rows"][0]
    assert f">{td['pull_dyn_avg_ft_min']:.0f}<" in body
