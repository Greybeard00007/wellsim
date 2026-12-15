"""M4: black-oil PVT inputs, the black-oil stream and march, the oil IPR, the oil-well
kill, the shoe check and the PVT sensitivity run.

Every expected value carries its provenance tag (docs/PROVENANCE.md). Most are COMPUTED
(identities, limits, internal consistency); the published-value checks of the black-oil
correlations themselves stay in test_pvt_oil.py and are still on the hand-check list.
"""

from __future__ import annotations

import math
import warnings

import pytest

from wellsim.cases.loader import load_case
from wellsim.cases.schema import Case
from wellsim.core.ipr.oil import OilIPR
from wellsim.core.pvt import BlackOilPVT, RangeWarning, make_pvt
from wellsim.core.pvt.black_oil import (
    WOELFLIN,
    emulsion_viscosity,
    vasquez_beggs_gas_sg_correction,
)
from wellsim.core.vlp.black_oil_stream import STB_FT3, BlackOilStream, outflow_profile_bo


@pytest.fixture(autouse=True)
def _quiet():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RangeWarning)
        yield


@pytest.fixture
def kill_case(examples_dir):
    return load_case(examples_dir / "black_oil_kill.yaml")


# --- M4-1 PVT inputs ---------------------------------------------------------------------

def test_vb_gravity_correction_is_identity_at_reference():
    # COMPUTED: log10(114.7/114.7) = 0, so the correction is exactly 1
    assert vasquez_beggs_gas_sg_correction(0.75, 32.0, 80.0, 114.7) == 0.75


def test_vb_gravity_correction_direction():
    # COMPUTED: a separator above 100 psig keeps the heavy ends in solution, so the measured
    # gravity is LOWER than the 100 psig gravity and the correction raises it (and vice versa)
    assert vasquez_beggs_gas_sg_correction(0.75, 32.0, 80.0, 300.0) > 0.75
    assert vasquez_beggs_gas_sg_correction(0.75, 32.0, 80.0, 50.0) < 0.75


def test_separator_default_is_warned_and_uncorrected():
    b = BlackOilPVT(32.0, 0.75, 600.0, rs_pb_method="vasquez_beggs", bo_method="vasquez_beggs")
    assert b.separator_defaulted and b.gas_sg_vb == 0.75  # COMPUTED
    assert any("separator conditions not given" in a for a in b.assumptions)
    c = BlackOilPVT(32.0, 0.75, 600.0, rs_pb_method="vasquez_beggs", bo_method="vasquez_beggs",
                    separator_pressure=300.0, separator_temperature=90.0)
    assert not c.separator_defaulted and c.gas_sg_vb > 0.75
    assert not any("separator" in a for a in c.assumptions)
    # Standing sees the gravity as given; only VB sees the corrected one
    s = BlackOilPVT(32.0, 0.75, 600.0, separator_pressure=300.0, separator_temperature=90.0)
    assert s._sg_rs == 0.75 and s._sg_bo == 0.75


def test_emulsion_forms():
    mu_o, mu_w = 3.0, 0.4
    # COMPUTED: no water, no emulsion effect
    assert emulsion_viscosity(mu_o, mu_w, 0.0, 0.2, "tight", 0.6) == mu_o
    # COMPUTED: 'none' is volume-weighted
    assert emulsion_viscosity(mu_o, mu_w, 0.25, 0.2, "none", 0.6) == pytest.approx(0.75 * 3.0 + 0.25 * 0.4, rel=1e-12)
    # MEMORY/search-summary coefficients (NEEDS HAND CHECK), the form evaluated: exp(a phi + b phi^2)
    a, b = WOELFLIN["tight"]
    assert (a, b) == (2.1102, 5.2456)
    assert emulsion_viscosity(mu_o, mu_w, 0.2, 0.2, "tight", 0.6) == pytest.approx(
        mu_o * math.exp(a * 0.2 + b * 0.04), rel=1e-12)
    # COMPUTED: above the inversion water cut the stream is water-continuous: mu_w
    assert emulsion_viscosity(mu_o, mu_w, 0.7, 0.7, "tight", 0.6) == mu_w
    # COMPUTED, and recorded as a DEFECT of the unverified coefficients, not a property of
    # emulsions: with the search-summary pairs the curves do NOT keep the order their names
    # imply. Loose sits above tight at phi 0.1 and above medium at 0.3; tight is on top only
    # from about phi 0.15. A correct table should not cross like this, which is one more
    # reason the pairs are on the hand-check list. Pinned so a corrected table shows up here.
    def r(k, phi):
        return emulsion_viscosity(1.0, 0.4, phi, phi, k, 0.6)
    assert r("loose", 0.1) > r("tight", 0.1) > r("medium", 0.1)
    assert r("tight", 0.3) > r("loose", 0.3) > r("medium", 0.3)
    assert r("tight", 0.5) > r("medium", 0.5) > r("loose", 0.5)


def test_oil_props_equals_separate_calls():
    # COMPUTED: the one-shot property call is the same arithmetic as rs, bo, oil_viscosity
    for kw in ({}, {"rs_pb_method": "vasquez_beggs", "bo_method": "vasquez_beggs",
                    "separator_pressure": 300.0, "separator_temperature": 90.0}):
        b = BlackOilPVT(32.0, 0.75, 600.0, 0.2, 35000.0, **kw)
        for t in (80.0, 200.0, 250.0):
            for p in (20.0, 1000.0, 2900.0, 6000.0):
                assert b.oil_props(p, t) == (b.rs(p, t), b.bo(p, t), b.oil_viscosity(p, t))


def test_schema_defaults_are_vasquez_beggs(kill_case):
    # owner decision (docs/M4-design.md 2): VB primary, Standing the toggle
    c = kill_case.options.correlations
    assert c.rs_pb == "vasquez_beggs" and c.bo == "vasquez_beggs"


# --- M4-2 the stream ---------------------------------------------------------------------------

def test_stream_conserves_mass(kill_case):
    bo = make_pvt(kill_case.fluid, kill_case.options.correlations)
    s = BlackOilStream(bo, 15000.0, 3750.0, bo.gor, 15.0)
    for p, t in ((5000.0, 200.0), (4000.0, 200.0), (1500.0, 190.0), (100.0, 150.0), (14.7, 120.0)):
        sp = s.split(p, t)
        # COMPUTED: the gas leaving solution is exactly the gas the free phase gains
        assert (sp.w_g + sp.w_l) == pytest.approx(s.w_total, rel=1e-13)


def test_stream_split_trends(kill_case):
    bo = make_pvt(kill_case.fluid, kill_case.options.correlations)
    s = BlackOilStream(bo, 15000.0, 3750.0, bo.gor, 0.0)
    pb = bo.bubble_point(200.0)
    # COMPUTED: no free gas above the bubble point, more of it the lower the pressure
    assert s.split(pb + 200.0, 200.0).w_g == 0.0
    w = [s.split(p, 200.0).w_g for p in (pb - 100.0, 1500.0, 500.0, 50.0)]
    assert all(a < b for a, b in zip(w, w[1:]))
    # COMPUTED: the oil gets denser and more viscous as gas leaves it
    assert s.split(50.0, 200.0).rho_l > s.split(pb, 200.0).rho_l
    assert s.split(50.0, 200.0).mu_o > s.split(pb, 200.0).mu_o


def test_stream_values_pinned(kill_case):
    # COMPUTED regression pins (1e-6, evaluations): the split at three states of the
    # black_oil_kill fluid at 15,000 stb/d oil, 3,750 stb/d water, 15 scf/stb water gas
    bo = make_pvt(kill_case.fluid, kill_case.options.correlations)
    s = BlackOilStream(bo, 15000.0, 3750.0, bo.gor, 15.0)
    sp = s.split(1500.0, 190.0)
    assert sp.w_g == pytest.approx(3.4417660093552764, rel=1e-6)
    assert sp.rho_l == pytest.approx(50.382541724043136, rel=1e-6)
    assert sp.mu_l == pytest.approx(1.7271143958323978, rel=1e-6)
    sp = s.split(100.0, 150.0)
    assert sp.w_g == pytest.approx(5.8836392516628635, rel=1e-6)
    assert sp.rho_l == pytest.approx(53.778332748770616, rel=1e-6)


def test_dead_oil_liquid_limit(kill_case):
    """The M4-2 proving check, the black-oil counterpart of M3-2's 200 gpm liquid limit:
    dead oil (GOR 0, no water) at 5,000 stb/d up 9,000 ft of 6.276 in casing. The march must
    match an independent RK4 of hydrostatic plus Colebrook friction with the oil's own Bo
    and viscosity, run at the march's exit and sandface temperatures (it heats 1.1 degF on
    the way down from friction and the pressure term). COMPUTED: 3227.594 against 3226.932
    to 3227.905 psia; the tolerance is the width of that temperature bracket, not a fit."""
    d = kill_case.model_dump()
    d["fluid"].update({"gor": 0.0, "water_cut": 0.0})
    d["dynamic_kill"] = None
    dc = Case.model_validate(d)
    bo = make_pvt(dc.fluid, dc.options.correlations)
    out = outflow_profile_bo(dc, bo, BlackOilStream(bo, 5000.0, 0.0, 0.0, 0.0))
    assert out.profile.ok and not out.exit.choked
    assert 3226.932 <= out.pwf <= 3227.905
    assert out.pwf == pytest.approx(3227.5943474088735, rel=1e-6)  # COMPUTED regression pin


# --- M4-3 the oil IPR and the solve ----------------------------------------------------------

def test_oil_ipr_composite_vogel():
    bo = BlackOilPVT(32.0, 0.75, 600.0, rs_pb_method="vasquez_beggs", bo_method="vasquez_beggs")
    ipr = OilIPR(bo, 4500.0, 200.0, 150.0, 50.0, 1500.0, 0.354)
    pb = ipr.pb
    # COMPUTED: Darcy J in field units (141.2, MEMORY)
    j = 150.0 * 50.0 / (141.2 * ipr.bo_res * ipr.mu_res * (math.log(1500.0 / 0.354) - 0.75))
    assert ipr.j == pytest.approx(j, rel=1e-12)
    # COMPUTED: straight line above pb, continuous at pb, Vogel q_max at zero pwf
    assert ipr.rate(4500.0) == 0.0
    assert ipr.rate(4000.0) == pytest.approx(j * 500.0, rel=1e-12)
    assert ipr.rate(pb - 1e-7) == pytest.approx(ipr.rate(pb + 1e-7), rel=1e-9)
    assert ipr.rate(0.0) == pytest.approx(j * (4500.0 - pb) + j * pb / 1.8, rel=1e-12)
    # saturated reservoir: plain Vogel, q_max = J p_r / 1.8
    sat = OilIPR(bo, 1500.0, 200.0, 150.0, 50.0, 1500.0, 0.354)
    assert sat.pb == 1500.0 and sat.rate(0.0) == pytest.approx(sat.j * 1500.0 / 1.8, rel=1e-12)


def test_oil_ipr_user_pi():
    bo = BlackOilPVT(32.0, 0.75, 600.0)
    ipr = OilIPR(bo, 4500.0, 200.0, 150.0, 50.0, 1500.0, 0.354, productivity_index=10.0)
    assert ipr.j == 10.0 and ipr.j_source == "user"


def test_black_oil_annulus_example_solves(examples_dir):
    from wellsim.core.solver import solve

    r = solve(load_case(examples_dir / "black_oil_annulus_kill.yaml"))
    assert r.flowing and r.nodal.operating.stable
    # COMPUTED regression pins at the nodal rate tolerance (1e-3; a searched result)
    assert r.oil_rate == pytest.approx(35359.70151968979, rel=1e-3)
    assert r.pwf == pytest.approx(3375.588191630652, rel=1e-3)
    # COMPUTED: gas and water follow the oil exactly
    wc = 0.1
    assert r.water_rate == pytest.approx(r.oil_rate * wc / (1.0 - wc), rel=1e-12)
    assert r.gas_rate > r.oil_rate * 600.0 / 1000.0  # plus the gas the water carries
    assert r.exit.choked
    assert any("heat of solution" in w for w in r.warnings)
    assert any("tight emulsion" in w for w in r.warnings)


# --- M4-4 shoe and formation strength --------------------------------------------------------

def test_formation_strength_exactly_one(kill_case):
    d = kill_case.model_dump()
    d["well"]["formation_strength"] = {"lot_emw": 14.5, "fracture_pressure": 6000.0}
    with pytest.raises(ValueError, match="exactly one"):
        Case.model_validate(d)
    d["well"]["formation_strength"] = {}
    with pytest.raises(ValueError, match="exactly one"):
        Case.model_validate(d)


def test_shoe_and_fracture_pressure(kill_case):
    w = kill_case.well
    assert w.shoe_md == 8500.0  # the bottom of the deepest casing section
    # COMPUTED: 14.696 + 14.5 ppg x 7.480519480 lbm/ft3/ppg x 8500 ft / 144
    assert w.fracture_pressure_at_shoe() == pytest.approx(14.696 + 14.5 * 7.480519480 * 8500.0 / 144.0, rel=1e-12)
    d = kill_case.model_dump()
    d["well"]["formation_strength"] = {"fracture_pressure": 6000.0}
    assert Case.model_validate(d).well.fracture_pressure_at_shoe() == 6000.0


@pytest.mark.slow
def test_black_oil_kill_example(kill_case):
    """M4-4 proving run: the ks-2 search on an oil well. The always-on proving check inside
    min_kill_rate raises unless the residual minimum is >= 0 at q_k and < 0 one tolerance
    below, so reaching the asserts IS the bracket proof. About 3 minutes."""
    from wellsim.core.solver import solve

    r = solve(kill_case)
    k = r.kill
    q = k["q_k_min"]["q_k_min_bpm"]
    lo, hi = k["q_k_min"]["bracket_bpm"]
    assert hi == q and lo >= q * (1.0 - 0.01)
    assert q == pytest.approx(7.700571654515753, rel=0.01)  # COMPUTED, pinned at the search tolerance
    assert k["static_hold"]["ok"]
    shoe = k["shoe"]
    assert shoe["md_shoe_ft"] == 8500.0 and shoe["ok"]
    # COMPUTED: the static kill column at the shoe on the exact basis
    assert shoe["p_static_kill_column_psia"] == pytest.approx(14.7 + 12.5 * 7.480519480 * 8500.0 / 144.0, rel=1e-12)
    assert shoe["p_dynamic_psia"] < shoe["p_fracture_psia"]


def test_shoe_report_omitted_without_strength(kill_case):
    from wellsim.core.kill import KillFluid, shoe_report

    d = kill_case.model_dump()
    d["well"]["formation_strength"] = None
    c = Case.model_validate(d)
    warns: list[str] = []
    assert shoe_report(c, None, None, KillFluid.from_schema(c.dynamic_kill), 9000.0, None, {}, warns) is None
    assert any("formation_strength not given" in w for w in warns)


# --- M4-5 -----------------------------------------------------------------------------------

def test_pvt_sensitivity_verdict_logic(kill_case):
    """The verdict and the 80-column report, on a stub solver so this stays fast. The
    full run is test_pvt_sensitivity_full (slow)."""
    from types import SimpleNamespace

    from wellsim.core import pvt_sensitivity as ps

    def fake(case):
        vb = case.options.correlations.rs_pb == "vasquez_beggs"
        p = 3400.0 if vb else 3600.0
        return SimpleNamespace(flowing=True, oil_rate=1e4, gas_rate=6e3, water_rate=2e3, pwf=1800.0,
                               elapsed_s=0.0, kill={"q_k_min": {"q_k_min_bpm": 8.0},
                                                    "shoe": {"p_dynamic_psia": p, "p_fracture_psia": 6400.0,
                                                             "dynamic_margin_psi": 6400.0 - p}})

    rep = ps.run(kill_case, solver=fake)
    v = rep["verdict"]
    # COMPUTED: 200 psi apart against the smaller margin 2,800 psi = 7.1%, under 25%
    assert v["evaluable"] and not v["flag"] and v["ratio"] == pytest.approx(200.0 / 2800.0, rel=1e-12)
    assert "NOT that the model is right" in v["text"]
    assert [r["label"] for r in rep["rows"]] == ["base", "correlation", "emulsion"]
    assert rep["rows"][1]["rs_pb"] == "standing" and rep["rows"][2]["emulsion"] == "none"
    assert all(len(line) <= 80 for line in ps.format_report(rep).splitlines())


@pytest.mark.slow
def test_pvt_sensitivity_full(kill_case):
    from wellsim.core import pvt_sensitivity as ps

    rep = ps.run(kill_case)
    assert rep["verdict"]["evaluable"]
    assert all(r["flowing"] for r in rep["rows"])
    assert all(len(line) <= 80 for line in ps.format_report(rep).splitlines())


def test_every_black_oil_result_says_it_is_unvalidated(examples_dir):
    """G3 has not run and the PVT hand checks are open, so a black-oil result must lead
    with that, and a gas result must not carry it. COMPUTED: behaviour check."""
    from wellsim.core.solver import solve
    from wellsim.core.solver_black_oil import BLACK_OIL_UNVALIDATED

    oil = solve(load_case(examples_dir / "black_oil_annulus_kill.yaml"))
    gas = solve(load_case(examples_dir / "dry_gas_vertical.yaml"))
    assert oil.warnings[0] == BLACK_OIL_UNVALIDATED
    assert "G3 not run" in BLACK_OIL_UNVALIDATED
    assert BLACK_OIL_UNVALIDATED not in gas.warnings
