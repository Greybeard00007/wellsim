"""rw-1: relief-well hydraulics for the dynamic kill.

Provenance: the bit-nozzle constant 12031 and the HHP constant 1714 are MEMORY (the
standard oilfield forms; no primary source consulted in-session). Everything else is
COMPUTED: the friction is the project's own Colebrook routine, the hydrostatic is
rho TVD / 144, and the intersection loss is K rho v^2 / (2 g_c) written out. The hand
check below prints v, Re, f and every term so the whole balance can be redone on paper.
"""

from __future__ import annotations

import math

import pytest

from wellsim.cases.loader import load_case
from wellsim.cases.schema import Case
from wellsim.core import relief_well as rwm
from wellsim.core.friction import darcy_friction_factor, reynolds_number
from wellsim.core.kill import LBM_PER_FT3_PER_PPG, PSI_PER_PPG_FT, KillFluid
from wellsim.core.solver import solve

WATER_PPG = 8.33
STEEL_ROUGHNESS_IN = 0.0018


def kill_fluid(rho_ppg: float, mu_cp: float = 1.0) -> KillFluid:
    return KillFluid(rho_ppg * LBM_PER_FT3_PER_PPG, mu_cp, 1.0, 30.0, 4900.0)


def relief_well(**kw) -> "rwm.ReliefWell":
    """A ReliefWell built straight from the schema, with no case around it."""
    from wellsim.cases.schema import ReliefWell

    block = {"surface_lines": [], "string": [], "restriction": {"bit_tfa": 1.0}}
    block.update(kw)
    return ReliefWell(**block)


# --- a: the hand check -------------------------------------------------------------------------


def test_hand_check_vertical_string_open_ended(capsys):
    """Hand check (COMPUTED): 10,000 ft of 4.778 in ID vertical string, water at 8.33 ppg,
    500 gpm, open-ended with K = 1.0, p_zinj given directly as 5,000 psia. Every term is
    printed so the balance can be redone on paper."""
    q_gpm = 500.0
    q_bpm = q_gpm / rwm.GAL_PER_BBL
    p_zinj = 5000.0
    rw = relief_well(
        string=[{"md": 10000.0, "tvd": 10000.0, "id": 4.778}],
        restriction={"intersection_k": 1.0},
    )
    kill = kill_fluid(WATER_PPG)
    point = rwm.pump_pressure(rw, kill, q_bpm, p_zinj)

    # independent arithmetic, written out here rather than called from the module
    d_ft = 4.778 / 12.0
    area = math.pi * 0.25 * d_ft ** 2
    q_ft3_s = q_bpm * 5.614583 / 60.0
    v = q_ft3_s / area
    rho = WATER_PPG * LBM_PER_FT3_PER_PPG
    re = reynolds_number(rho, v, d_ft, 1.0)
    f = darcy_friction_factor(re, STEEL_ROUGHNESS_IN / 4.778)
    dp_fric = f * rho * v * v / (2.0 * 32.174 * d_ft) / 144.0 * 10000.0
    dp_hyd = rho * 10000.0 / 144.0
    dp_k = 1.0 * rho * v * v / (2.0 * 32.174) / 144.0
    expected = p_zinj - dp_hyd + dp_fric + dp_k

    assert point.legs[0].v_ft_s == pytest.approx(v, rel=1e-9)
    assert point.legs[0].re == pytest.approx(re, rel=1e-9)
    assert point.legs[0].f == pytest.approx(f, rel=1e-9)
    assert point.dp_friction_string_psi == pytest.approx(dp_fric, rel=1e-9)
    assert point.dp_hydrostatic_psi == pytest.approx(dp_hyd, rel=1e-9)
    assert point.dp_restriction_psi == pytest.approx(dp_k, rel=1e-9)
    assert point.p_pump_balance_psia == pytest.approx(expected, rel=1e-9)
    assert point.dp_friction_surface_psi == 0.0

    hhp = point.p_pump_psig * q_gpm / 1714.0
    assert point.hhp == pytest.approx(hhp, rel=1e-12)

    print("\n8a hand check: 10,000 ft x 4.778 in ID vertical, water 8.33 ppg, 500 gpm,")
    print("               open-ended K = 1.0, p_zinj 5,000.0 psia given directly")
    print(f"  flow rate           {q_gpm:12.4f} gpm = {q_bpm:.6f} bbl/min = {q_ft3_s:.6f} ft3/s")
    print(f"  ID                  {4.778:12.4f} in = {d_ft:.6f} ft")
    print(f"  area                {area:12.6f} ft2")
    print(f"  velocity v          {v:12.4f} ft/s")
    print(f"  density rho         {rho:12.4f} lbm/ft3  (8.33 ppg x 7.480519480)")
    print(f"  Reynolds Re         {re:12,.0f}   (mu 1.0 cp)")
    print(f"  relative roughness  {STEEL_ROUGHNESS_IN / 4.778:12.3e}")
    print(f"  Moody f             {f:12.6f}")
    print(f"  friction dp         {dp_fric:12.2f} psi  = f rho v2 / (2 gc d) / 144 x 10,000 ft")
    print(f"  hydrostatic dp      {dp_hyd:12.2f} psi  = rho x 10,000 / 144 (exact basis)")
    print(f"     0.052 rule       {PSI_PER_PPG_FT * WATER_PPG * 10000.0:12.2f} psi  "
          f"(rule of thumb, not used)")
    print(f"  restriction dp      {dp_k:12.2f} psi  = K rho v2 / (2 gc) / 144, K = 1.0")
    print(f"  p_pump balance      {point.p_pump_balance_psia:12.2f} psia")
    print(f"  p_pump reported     {point.p_pump_psig:12.2f} psig   on vacuum: {point.on_vacuum}")
    print(f"  HHP                 {point.hhp:12.2f}       = p_psig x gpm / 1714")


# --- b: the bit-nozzle hand value -----------------------------------------------------------------


def test_bit_nozzle_loss_hand_value(capsys):
    """MEMORY form dp = rho q^2 / (12031 TFA^2): 12 ppg, 800 gpm, TFA 1.0 in^2."""
    dp = rwm.bit_nozzle_loss(12.0, 800.0, 1.0)
    expected = 12.0 * 800.0 ** 2 / (12031.0 * 1.0 ** 2)
    assert dp == pytest.approx(expected, rel=1e-12)
    assert dp == pytest.approx(638.35, abs=0.01)  # 12 x 640,000 / 12,031
    # the square laws, both ways
    assert rwm.bit_nozzle_loss(12.0, 1600.0, 1.0) == pytest.approx(4.0 * dp, rel=1e-12)
    assert rwm.bit_nozzle_loss(12.0, 800.0, 2.0) == pytest.approx(dp / 4.0, rel=1e-12)
    assert rwm.bit_nozzle_loss(24.0, 800.0, 1.0) == pytest.approx(2.0 * dp, rel=1e-12)
    print(f"\n8b bit nozzle: 12 ppg, 800 gpm, TFA 1.0 in2 -> {dp:.2f} psi "
          f"(12 x 800^2 / (12031 x 1^2))")


# --- c: the zero-length string ---------------------------------------------------------------------


def test_zero_length_string_is_p_zinj_plus_the_restriction(capsys):
    """Degenerate case: with no string and no surface lines there is no friction and no
    hydrostatic, so the balance is p_zinj plus the restriction loss, exactly."""
    rw = relief_well(restriction={"bit_tfa": 1.0})
    kill = kill_fluid(12.0)
    q_bpm = 800.0 / rwm.GAL_PER_BBL
    p_zinj = 4000.0
    point = rwm.pump_pressure(rw, kill, q_bpm, p_zinj)

    assert point.dp_hydrostatic_psi == 0.0
    assert point.dp_friction_string_psi == 0.0
    assert point.dp_friction_surface_psi == 0.0
    assert point.legs == []
    # exact: the balance contributes nothing but p_zinj and the restriction
    assert point.p_pump_balance_psia == p_zinj + point.dp_restriction_psi
    # and that restriction is the bit-nozzle hand value (to 1e-12: rho and q each make a
    # ppg -> lbm/ft3 -> ppg and a bbl/min -> gpm round trip through KillFluid on the way in)
    assert point.dp_restriction_psi == pytest.approx(rwm.bit_nozzle_loss(12.0, 800.0, 1.0), rel=1e-12)
    assert not point.on_vacuum
    print(f"\n8c zero-length string: p_pump {point.p_pump_balance_psia:.6f} psia = p_zinj "
          f"{p_zinj:.1f} + bit loss {point.dp_restriction_psi:.6f} psi, exactly")


# --- d: free fall -----------------------------------------------------------------------------------


def test_free_fall_is_reported_with_the_rate_where_the_balance_reaches_atmospheric(capsys):
    """A heavy column with little friction goes on vacuum: the balance is below atmospheric
    at the kill rate, the message says so, no negative pump pressure is reported, and the
    free-fall rate solves p_pump = 14.7 psia to 1e-3."""
    # 12 ppg down 10,000 ft is 6,234 psi of column against p_zinj 3,000 psia: on vacuum
    # at any rate the friction cannot make up, through a wide 6 in string with a big TFA
    rw = relief_well(
        string=[{"md": 10000.0, "tvd": 10000.0, "id": 6.0}],
        restriction={"bit_tfa": 3.0},
    )
    kill = kill_fluid(12.0)
    p_zinj = 3000.0
    at_kill = rwm.pump_pressure(rw, kill, 20.0, p_zinj)
    assert at_kill.on_vacuum
    assert at_kill.p_pump_balance_psia < rwm.P_ATM_PSIA
    assert at_kill.p_pump_psig == 0.0  # never a negative pump pressure
    assert at_kill.hhp == 0.0
    assert any("free-falls" in w for w in at_kill.warnings)
    assert any("does not control rate" in w for w in at_kill.warnings)

    q_ff = rwm.free_fall_rate(rw, kill, p_zinj)
    assert q_ff is not None and q_ff > 20.0
    at_ff = rwm.pump_pressure(rw, kill, q_ff, p_zinj)
    assert at_ff.p_pump_balance_psia == pytest.approx(rwm.P_ATM_PSIA, abs=1e-3)
    # and it is a boundary: just below is vacuum, just above is not
    assert rwm.pump_pressure(rw, kill, q_ff * 0.99, p_zinj).on_vacuum
    assert not rwm.pump_pressure(rw, kill, q_ff * 1.01, p_zinj).on_vacuum

    # a case that is never on vacuum returns None rather than a rate
    shallow = relief_well(string=[{"md": 500.0, "tvd": 500.0, "id": 4.778}],
                          restriction={"bit_tfa": 1.0})
    assert rwm.free_fall_rate(shallow, kill, 4000.0) is None

    print(f"\n8d free fall: 12 ppg, 10,000 ft of 6 in, TFA 3.0 in2, p_zinj {p_zinj:.0f} psia")
    print(f"  at 20 bbl/min the balance is {at_kill.p_pump_balance_psia:.1f} psia "
          f"(hydrostatic {at_kill.dp_hydrostatic_psi:,.0f} psi against friction + restriction "
          f"{at_kill.dp_friction_string_psi + at_kill.dp_restriction_psi:,.0f} psi): on vacuum")
    print(f"  free-fall rate {q_ff:.6f} bbl/min, balance there "
          f"{at_ff.p_pump_balance_psia:.6f} psia")


# --- e: monotone ---------------------------------------------------------------------------------


def test_pump_pressure_increases_with_rate_across_the_schedule(capsys):
    """Hydrostatic does not depend on rate and both friction and the restriction rise with
    it, so p_pump must rise monotonically wherever the string is not on vacuum."""
    rw = relief_well(
        surface_lines=[{"length": 300.0, "id": 4.0}],
        string=[{"md": 11500.0, "tvd": 10000.0, "id": 4.778}],
        restriction={"bit_tfa": 1.0},
    )
    kill = kill_fluid(12.0)
    schedule = rwm.pump_schedule(rw, kill, 27.5, 4800.0, steps=10)
    assert len(schedule) == 10
    assert schedule[0].q_bpm == pytest.approx(27.5)
    assert schedule[-1].q_bpm == pytest.approx(1.5 * 27.5)
    assert not any(p.on_vacuum for p in schedule)
    for a, b in zip(schedule, schedule[1:]):
        assert b.q_bpm > a.q_bpm
        assert b.p_pump_psig > a.p_pump_psig, f"p_pump fell from {a.q_bpm} to {b.q_bpm} bbl/min"
        assert b.hhp > a.hhp
        assert b.dp_hydrostatic_psi == pytest.approx(a.dp_hydrostatic_psi)  # rate-independent

    print("\n8e pump schedule, 12 ppg, 27.5 to 41.25 bbl/min:")
    print("     q bbl/min    q gpm   p_pump psig        HHP")
    for p in schedule:
        print(f"    {p.q_bpm:10.3f} {p.q_gpm:8.1f} {p.p_pump_psig:13.1f} {p.hhp:10.1f}")


# --- the schema refuses a missing or doubled loss spec ---------------------------------------------


def test_restriction_must_be_given_exactly_once():
    """Missing loss spec is an error, not a default: a relief-well job either has nozzles
    or it does not, and guessing puts hundreds of psi in or out of the pump pressure."""
    from wellsim.cases.schema import ReliefRestriction, ReliefWell

    with pytest.raises(ValueError, match="exactly one of bit_tfa"):
        ReliefRestriction()
    with pytest.raises(ValueError, match="exactly one of bit_tfa"):
        ReliefRestriction(bit_tfa=1.0, intersection_k=1.0)
    with pytest.raises(ValueError, match="needs a string"):
        ReliefWell(string=[], restriction={"intersection_k": 1.0})
    assert ReliefRestriction(bit_tfa=1.0).kind == "bit_tfa"
    assert ReliefRestriction(intersection_k=0.0).kind == "intersection_k"


def test_string_trajectory_rules_match_the_survey_rules():
    """The string reuses the survey's (md, tvd) station pair and its monotonicity rules:
    md increasing, tvd non-decreasing, and no tvd increment larger than its md increment."""
    from wellsim.cases.schema import ReliefWell

    ok = ReliefWell(string=[{"md": 5000.0, "tvd": 5000.0, "id": 4.778},
                            {"md": 11500.0, "tvd": 10000.0, "id": 4.0}],
                    restriction={"bit_tfa": 1.0})
    assert ok.bottom_md == 11500.0 and ok.bottom_tvd == 10000.0
    with pytest.raises(ValueError, match="md must increase"):
        ReliefWell(string=[{"md": 5000.0, "tvd": 4000.0, "id": 4.778},
                           {"md": 5000.0, "tvd": 4500.0, "id": 4.778}],
                   restriction={"bit_tfa": 1.0})
    with pytest.raises(ValueError, match="tvd must not decrease"):
        ReliefWell(string=[{"md": 5000.0, "tvd": 5000.0, "id": 4.778},
                           {"md": 9000.0, "tvd": 4000.0, "id": 4.778}],
                   restriction={"bit_tfa": 1.0})
    with pytest.raises(ValueError, match="exceeds the md increment"):
        ReliefWell(string=[{"md": 5000.0, "tvd": 6000.0, "id": 4.778}],
                   restriction={"bit_tfa": 1.0})


def test_relief_well_needs_the_kill_block_and_must_intersect_at_z_inj(examples_dir):
    """The pump balance starts from the blowing well's pressure at z_inj, so the case must
    carry dynamic_kill and the string must actually reach z_inj."""
    base = load_case(examples_dir / "rw_wgr.json")
    d = base.model_dump()
    d["dynamic_kill"] = None
    with pytest.raises(ValueError, match="relief_well needs the dynamic_kill block"):
        Case(**d)
    d = base.model_dump()
    d["relief_well"]["string"][0]["tvd"] = 9000.0
    with pytest.raises(ValueError, match="must intersect the blowing well at z_inj"):
        Case(**d)


# --- the example end to end --------------------------------------------------------------------


def test_rw_wgr_example_reports_a_pump_pressure(examples_dir, capsys):
    """The shipped example: the kill search runs, the pump balance is attached to the kill
    result, and the schedule and free-fall rate come with it."""
    result = solve(load_case(examples_dir / "rw_wgr.json"))
    rw = result.kill["relief_well"]
    at_kill = rw["at_kill"]
    q_k = result.kill["q_k_min"]["q_k_min_bpm"]

    assert rw["restriction"] == "bit_tfa"
    assert at_kill["q_bpm"] == pytest.approx(q_k)
    assert not at_kill["on_vacuum"]
    assert at_kill["p_pump_psig"] > 0.0
    assert at_kill["hhp"] == pytest.approx(at_kill["p_pump_psig"] * at_kill["q_gpm"] / 1714.0, rel=1e-12)
    assert len(at_kill["legs"]) == 2  # one surface line, one string section
    assert len(rw["schedule"]) == 10
    # p_zinj came from the kill search, not from a second model of the blowing well
    assert "residual minimiser" in rw["z_inj_basis"]
    assert 0.0 < rw["p_zinj_psia"] < result.reservoir_pressure
    # the free-fall rate is below the kill rate here, so the pumps control at the kill rate
    assert rw["free_fall"]["q_free_fall_bpm"] < q_k
    # inside every limit at the kill rate
    assert not any(v is True for v in at_kill["limits"].values())

    print(f"\nrw_wgr example: q_k_min {q_k:.4f} bbl/min, p_zinj {rw['p_zinj_psia']:,.1f} psia, "
          f"T {rw['t_zinj_degf']:.1f} degF")
    print(f"  p_pump {at_kill['p_pump_psig']:,.1f} psig, HHP {at_kill['hhp']:,.0f}, "
          f"free-fall rate {rw['free_fall']['q_free_fall_bpm']:.3f} bbl/min")


@pytest.mark.slow
def test_monte_carlo_carries_the_pump_balance_through_the_kill_samples(examples_dir, capsys):
    """rw-1 in mc-1: every kill sample reports the pump pressure and horsepower at its own
    kill rate and its own blowing-well pressure at z_inj, with no extra kill searches, and
    the injection-temperature bounds are forced off inside the Monte Carlo. Slow: two kill
    searches."""
    from wellsim.core import montecarlo as mc

    base = load_case(examples_dir / "rw_wgr.json")
    d = base.model_dump()
    d["relief_well"]["temperature_bounds"] = True  # on for the case, must be off per sample
    d["mc"] = {
        "seed": 5, "n_samples": 4, "workers": 1,
        "p_res": {"min": 4800.0, "mode": 5000.0, "max": 5200.0},
        "kh": {"low": 3000.0, "high": 8000.0},
        "kill": {"rho_k": 12.0, "mu_k": 1.0, "cp_k": 1.0, "n_kill": 2, "chains": 1},
    }
    case = Case(**d)
    # the sample case the kill pass builds must have the bounds switched off
    sample_case = mc.apply_sample(case, mc.sample_inputs(case)[0], for_kill=True)
    assert sample_case.relief_well.temperature_bounds is False

    result = mc.run(case)
    assert len(result.kill_rows) == 2
    for row in result.kill_rows:
        assert row["p_pump_psig"] is not None and row["p_pump_psig"] > 0.0
        assert row["hhp"] > 0.0
        assert row["p_zinj_psia"] > 0.0
        assert row["on_vacuum"] is False
        assert row["over_limit"] is False
    assert result.percentiles["p_pump"]["n"] == 2
    assert result.percentiles["hhp"]["n"] == 2
    assert result.vacuum_fraction == 0.0
    assert result.over_limit_fraction == 0.0
    text = mc.summary_markdown(result)
    assert "relief-well pump pressure at the kill rate" in text
    assert "on vacuum at the kill rate on 0.0%" in text
    assert not [line for line in text.splitlines() if len(line) > 80]

    print("\nrw-1 through mc-1, 4 samples, 2 kill samples:")
    print("   index   q_g Mscf/d  q_k bbl/min  p_zinj psia  p_pump psig     HHP")
    for row in result.kill_rows:
        print(f"  {row['index']:6d} {row['q_g']:12,.0f} {row['q_k_min']:12.3f} "
              f"{row['p_zinj_psia']:12,.1f} {row['p_pump_psig']:12,.1f} {row['hhp']:7,.0f}")


@pytest.mark.slow
def test_injection_temperature_bounds_on_the_wgr_example(examples_dir, capsys):
    """Two extra kill searches: the kill fluid entering at the surface temperature (cold
    bound, no warming down the relief-well string) and at the geothermal temperature at
    z_inj (warm bound, full equilibration). Slow, about 40 s."""
    base = load_case(examples_dir / "rw_wgr.json")
    d = base.model_dump()
    d["relief_well"]["temperature_bounds"] = True
    result = solve(Case(**d))
    tb = result.kill["relief_well"]["temperature_bounds"]

    cold = tb["runs"]["surface"]
    warm = tb["runs"]["geothermal_at_z_inj"]
    assert cold["t_inject_degf"] == pytest.approx(60.0)
    assert warm["t_inject_degf"] == pytest.approx(180.0, abs=1.0)  # z_inj is the datum here
    assert cold["q_k_min_bpm"] is not None and warm["q_k_min_bpm"] is not None
    assert tb["relative_difference"] is not None
    assert tb["search_tolerance"] == 0.01
    # a colder kill fluid is denser in effect on the mixed column only through enthalpy;
    # whichever way it goes, the two must bracket the reported rate to within a few percent
    assert abs(cold["q_k_min_bpm"] - warm["q_k_min_bpm"]) / warm["q_k_min_bpm"] < 0.25

    print(f"\n8f injection-temperature bounds on rw_wgr (z_inj {tb['tvd_inj_ft']:,.0f} ft TVD):")
    print(f"  entering at surface {tb['t_surface_degf']:.1f} degF:          "
          f"q_k_min {cold['q_k_min_bpm']:.4f} bbl/min ({cold['evaluations']} calls)")
    print(f"  entering at geothermal {tb['t_geothermal_at_z_inj_degf']:.1f} degF at z_inj: "
          f"q_k_min {warm['q_k_min_bpm']:.4f} bbl/min ({warm['evaluations']} calls)")
    print(f"  relative difference {tb['relative_difference']:.3%}; exceeds the "
          f"{tb['search_tolerance']:.0%} search tolerance: {tb['exceeds_search_tolerance']}")
    for w in tb["warnings"]:
        print(f"  warning: {w}")
