"""Q7: managed pressure drilling (surface back pressure). Every expected value is COMPUTED: a hand
calculation from the hydrostatic definition (EMW psi = 0.052 ppg ft, core/units.py), an
identity between the MPD result and the D3 steady profile it is built on, or a proven search bracket.
No published MPD worked example with reproducible inputs was found (see PROVENANCE.md, Q7)."""

from pathlib import Path

import pytest

from wellsim.cases.loader import load_case
from wellsim.core.hydraulics import gel as G
from wellsim.core.hydraulics import mpd, surge

EX = Path(__file__).resolve().parents[1] / "cases" / "examples"
K = 0.052  # psi/ft per ppg, core/units.py (audit S1)


@pytest.fixture(scope="module")
def case():
    return load_case(EX / "drilling_mpd.yaml")


@pytest.fixture(scope="module")
def res(case):
    return mpd.analysis(case.well, case.drilling)


def _with(case, **mpd_update):
    dr = case.drilling
    return dr.model_copy(update={"mpd": dr.mpd.model_copy(update=mpd_update)})


def test_static_sbp_by_hand(res):
    """Vertical, constant mud, no friction at rest: SBP = (target - mud) K TVD. COMPUTED (hand)."""
    bot = res["rows"][0]
    assert bot["sbp_static"] == pytest.approx((12.75 - 11.8) * K * 12000.0, rel=1e-6)  # COMPUTED: 592.2 psi
    # pore 12.5 + swab margin 0.2 at TD; fracture 14.0 - surge margin 0.3 at the shoe governs the top
    assert bot["static_lo"] == pytest.approx((12.7 - 11.8) * K * 12000.0, abs=2e-3)  # COMPUTED: 561.0 psi
    assert bot["static_hi"] == pytest.approx((13.7 - 11.8) * K * 9000.0, abs=2e-3)  # COMPUTED: 888.3 psi
    for r in res["rows"]:  # no friction at rest: the static SBP does not depend on the bit depth
        assert r["sbp_static"] == pytest.approx(bot["sbp_static"], rel=1e-9)  # COMPUTED


def test_bounds_are_proven_brackets(case, res):
    """The window bounds sit on the safe side of the 0.001 psi tolerance. COMPUTED (bracket)."""
    ctx = mpd.Context(case.well, case.drilling)
    bot = res["rows"][0]
    td = case.well.total_depth_md
    assert ctx.ev(td, bot["static_lo"])["swab"] >= 0.0  # COMPUTED
    assert ctx.ev(td, bot["static_lo"] - 2 * mpd.SBP_TOL)["swab"] < 0.0  # COMPUTED
    assert ctx.ev(td, bot["static_hi"])["surge"] >= 0.0  # COMPUTED
    assert ctx.ev(td, bot["static_hi"] + 2 * mpd.SBP_TOL)["surge"] < 0.0  # COMPUTED


def test_connection_replaces_the_annulus_friction(case, res):
    """Pumps off minus pumps on = the annulus friction above the control point (TD, below the bit on
    bottom: all of it), from the D3 profile directly; every ramp step holds the target. COMPUTED (identity)."""
    dr, well = case.drilling, case.well
    td = well.total_depth_md
    geom = surge.build_geometry(well, dr, td)
    q = dr.mpd.pump_rate / surge.GPM_PER_FT3S
    afp = surge.profile(well, dr, surge.mud_model(dr.mud), geom, 0.0, q, [td]).friction_psi
    bot = res["rows"][0]
    assert bot["afp_ctrl_psi"] == pytest.approx(afp, rel=1e-6)  # COMPUTED: 318.1 psi
    for s in res["connection"]:
        assert s["bhp_emw"] == pytest.approx(12.75, rel=1e-6)  # COMPUTED
    sbps = [s["sbp"] for s in res["connection"]]
    assert sbps == sorted(sbps)  # COMPUTED (trend): SBP rises as the pumps come down


def test_stripping_sbp_adds_the_swab(case, res):
    """With the choke compensating, the stripping SBP is the static SBP plus the swab at the control point
    at the planned peak speed (constant mud: the swab does not depend on SBP). COMPUTED (identity)."""
    dr, well = case.drilling, case.well
    hb = surge.mud_model(dr.mud)
    v = dr.mpd.strip_speed / 60.0 * dr.trip.peak_factor
    for r in res["rows"]:
        geom = surge.build_geometry(well, dr, r["bit_md"])
        swab = surge.profile(well, dr, hb, geom, v, 0.0, [well.total_depth_md]).friction_psi
        assert r["sbp_strip"] - r["sbp_static"] == pytest.approx(-swab, rel=1e-6)  # COMPUTED


def test_max_stripping_speed_is_bracketed(case, res):
    """The compensated speed passes and 0.5% faster fails. COMPUTED (bracket, the search's own tolerance)."""
    dr, well = case.drilling, case.well
    ctx = mpd.Context(well, dr)
    p_t = res["p_target_psia"]
    pf = dr.trip.peak_factor

    def ok(bit, v):
        s = max(mpd._hold(ctx, bit, p_t, v)[0], 0.0)
        e = ctx.ev(bit, s, v)
        return e["swab"] >= 0 and e["surge"] >= 0 and s <= dr.mpd.rcd_dynamic_rating

    for r in res["rows"]:
        v = r["v_cbhp_ft_min"] / 60.0 * pf
        assert ok(r["bit_md"], v)  # COMPUTED
        assert not ok(r["bit_md"], v * (1.0 + 1.01 * mpd.V_REL_TOL))  # COMPUTED


def test_fixed_choke_cannot_strip_a_yield_stress_mud(case, res):
    """With the choke held at the static SBP the 31 psi pore margin is less than the yield-stress swab, which
    is finite as the speed goes to zero: no stripping speed passes. COMPUTED (limit of the D2 engine)."""
    ctx = mpd.Context(case.well, case.drilling)
    bot = res["rows"][0]
    td = case.well.total_depth_md
    assert ctx.ev(td, bot["sbp_static"])["swab"] == pytest.approx(
        (12.75 - 12.7) * K * 12000.0, rel=1e-6)  # COMPUTED: 31.2 psi at rest
    assert ctx.ev(td, bot["sbp_static"], 1e-4)["swab"] < 0.0  # COMPUTED
    assert all(r["v_fixed_ft_min"] == 0.0 for r in res["rows"])  # COMPUTED
    assert any("yield stress" in f["text"] for f in res["flags"])  # COMPUTED


def test_gel_start_backs_off_the_sbp(case, res):
    """SBP at pump start = static SBP - gel x annulus coefficient (whole annulus above the bit on bottom).
    COMPUTED (identity with Q5)."""
    g = res["gel_start"]
    dr = case.drilling
    tau = G.gel_curve(dr.mud).at(dr.gel.slips_time)
    coef = G.coefficients(case.well, dr, case.well.total_depth_md).annulus
    assert g["gel_ctrl_psi"] == pytest.approx(tau * coef, rel=1e-9)  # COMPUTED: 145.4 psi
    assert g["sbp_start"] == pytest.approx(res["rows"][0]["sbp_static"] - tau * coef, rel=1e-9)  # COMPUTED
    assert g["ok"]  # COMPUTED


def test_cap_by_hand(case, res):
    """Heavy cap, vertical well: pressure = K (rho_cap - rho_mud) dTVD; the minimum over the pull equals the
    requirement; volumes by hand from the casing and drillpipe areas; mass balance of the base mud. COMPUTED."""
    import math

    c = res["cap"]
    assert c["ok"] and c["recommended"] == "base"  # COMPUTED
    kd = K * (15.0 - 11.8)
    for fill in ("cap", "base"):
        f = c["fills"][fill]
        assert f["dp_in"] == pytest.approx(kd * f["h_in_md"], rel=1e-9)  # COMPUTED (hand)
        assert f["dp_min"] == pytest.approx(c["dp_req"], abs=kd * 0.011)  # COMPUTED (search, 0.01 ft)
    # cap fill: dp_in is the minimum and equals the requirement, 561.0 / (K 3.2) = 3,375 ft
    assert c["fills"]["cap"]["h_in_md"] == pytest.approx(c["dp_req"] / kd, abs=0.011)  # COMPUTED (hand)
    # annulus volume by hand: casing 8.681 in, 5 in DP with 6.625 in tool joints 1.5 ft in 31 ft
    f = c["fills"]["base"]
    tj = 1.5 / 31.0
    a_ann = math.pi / 4 * (8.681 ** 2 - (1 - tj) * 5.0 ** 2 - tj * 6.625 ** 2) / 144.0
    assert f["annulus_bbl"] == pytest.approx(a_ann * f["h_in_md"] / mpd.BBL_FT3, rel=1e-9)  # COMPUTED (hand)
    a_bore = math.pi / 4 * 4.276 ** 2 / 144.0
    assert f["volume_bbl"] == pytest.approx((a_ann + a_bore) * f["h_in_md"] / mpd.BBL_FT3, rel=1e-9)  # COMPUTED
    # pipe out with base fill: the slug spreads into the casing, its height scales by the area ratio
    a_hole = math.pi / 4 * 8.681 ** 2 / 144.0
    assert f["bottom_out_md"] - f["top_out_md"] == pytest.approx(f["h_in_md"] * a_ann / a_hole, rel=1e-9)  # COMPUTED


def test_cap_fails_in_a_narrow_window(case):
    """The original narrow window (fracture 13.6 ppg at the shoe) allows 701 psi over the column, less than
    the 1.5x swing between pipe in and pipe out on either fill: no cap works, and it is flagged. COMPUTED."""
    dr = case.drilling
    win = [w.model_copy(update={"frac_emw": f}) for w, f in zip(dr.window, (13.6, 13.7, 13.8))]
    dr2 = dr.model_copy(update={"window": win})
    a = mpd.analysis(case.well, dr2)
    assert a["rows"][-1]["static_hi"] == pytest.approx((13.3 - 11.8) * K * 9000.0, abs=2e-3)  # COMPUTED: 701.3
    assert not a["cap"]["ok"]  # COMPUTED
    assert any(f["level"] == "error" and "heavy cap" in f["text"] for f in a["flags"])  # COMPUTED


def test_mud_weight_range(case, res):
    """Heaviest MPD mud: drilling SBP at the choke minimum; lightest: the stricter RCD rating reached
    (connection on the static rating, drilling on the dynamic). COMPUTED (search, 1e-4 ppg)."""
    dr, well = case.drilling, case.well
    q = dr.mpd.pump_rate / surge.GPM_PER_FT3S
    td = well.total_depth_md
    p_t = res["p_target_psia"]
    mr = res["mud_range"]

    def ctx(rho):
        return mpd.Context(well, dr.model_copy(update={"mud": dr.mud.model_copy(update={"density": rho})}))

    assert mpd._hold(ctx(mr["heaviest"]), td, p_t, 0.0, q)[0] == pytest.approx(50.0, abs=0.1)  # COMPUTED
    s_off = mpd._hold(ctx(mr["lightest"]), td, p_t)[0]
    s_on = mpd._hold(ctx(mr["lightest"]), td, p_t, 0.0, q)[0]
    assert max(s_off - 2000.0, s_on - 1000.0) == pytest.approx(0.0, abs=0.1)  # COMPUTED
    assert mr["lightest"] < 11.8 < mr["heaviest"]  # COMPUTED


def test_rcd_static_rating_flagged(case):
    """A 500 psi RCD static rating is below the 592 psi connection SBP. COMPUTED."""
    a = mpd.analysis(case.well, _with(case, rcd_static_rating=500.0, rcd_dynamic_rating=400.0))
    assert any("RCD static rating" in f["text"] for f in a["flags"])  # COMPUTED
    assert not a["connection"][-1]["ok"]  # COMPUTED


def test_float_is_required(case):
    dr = case.drilling
    dr2 = dr.model_copy(update={"bit": dr.bit.model_copy(update={"float_valve": False})})
    with pytest.raises(ValueError, match="float"):
        mpd.analysis(case.well, dr2)


def test_heavy_mud_below_choke_minimum_flagged(case):
    """A 12.4 ppg mud circulating at 450 gpm is above the 12.75 ppg target with under 50 psi of SBP. COMPUTED."""
    dr = case.drilling
    dr2 = dr.model_copy(update={"mud": dr.mud.model_copy(update={"density": 12.4})})
    a = mpd.analysis(case.well, dr2)
    assert a["rows"][0]["sbp_circ"] < 50.0  # COMPUTED
    assert any("choke minimum" in f["text"] for f in a["flags"])  # COMPUTED


def test_sheet_renders(case, res):
    from wellsim.reports.document import to_docx, to_pdf
    from wellsim.reports.procedures import mpd_sheet

    doc = mpd_sheet(case, res)
    assert to_pdf(doc)[:4] == b"%PDF"
    assert to_docx(doc)[:2] == b"PK"


def test_compressible_mud_holds_the_target():
    """Q2 downhole density (drilling_hpht): the SBP compresses the column, so the control point gains MORE than
    the SBP (slope above 1), and the held SBP puts it on the target. COMPUTED (search and trend)."""
    from wellsim.cases.schema import MPDSettings

    case = load_case(EX / "drilling_hpht.yaml")
    dr = case.drilling.model_copy(update={"mpd": MPDSettings(pump_rate=400.0, target_emw=15.8)})
    well = case.well
    td = well.total_depth_md
    ctx = mpd.Context(well, dr)
    p_t = mpd.P_ATM + K * 15.8 * ctx.control_tvd
    s, ok = mpd._hold(ctx, td, p_t)
    assert ok  # COMPUTED
    assert ctx.ev(td, s)["p_ctrl"] == pytest.approx(p_t, rel=1e-6)  # COMPUTED (search)
    assert ctx.ev(td, s)["p_ctrl"] >= p_t  # COMPUTED (safe side)
    slope = (ctx.ev(td, s + 10.0)["p_ctrl"] - ctx.ev(td, s - 10.0)["p_ctrl"]) / 20.0
    # linearised column: d(dp)/dz = (d rho / d p) / 144 dp, so the SBP reaches depth amplified by
    # exp(integral of (d rho/d p)/144 dz), integrated here independently of the RK4 grid
    import math

    from wellsim.core.hydraulics.mud_pvt import mud_state

    ms = mud_state(ctx.at(s), well)
    n, h = 4000, ctx.control_tvd / 4000
    acc = 0.0
    for i in range(n + 1):
        z = i * h
        p, t = ms.static_pressure(z, mpd.P_ATM + s), ms.temperature(z)
        drdp = (ms.density(p + 1.0, t) - ms.density(p - 1.0, t)) / 2.0
        acc += (0.5 if i in (0, n) else 1.0) * drdp / 144.0 * h
    assert slope > 1.0  # COMPUTED (trend): compressible column
    assert slope == pytest.approx(math.exp(acc), rel=1e-4)  # COMPUTED (independent quadrature)
