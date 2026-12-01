"""D4: helical (rotating) annular flow, cuttings slip and transport, and the backreaming analysis.

Anchors: the Newtonian helical problem decouples EXACTLY (rotation cannot change the axial
gradient of a linear fluid), the no-rotation limit is the exact laminar solution, and a small
cutting in a Newtonian mud settles at the Stokes velocity. COMPUTED throughout; the drag
correlation and the transport-ratio flag are MEMORY (docs/PROVENANCE.md).
"""

from __future__ import annotations

import io
import math
import zipfile

import numpy as np
import pytest

from wellsim.cases.loader import load_case
from wellsim.core.hydraulics import backream, cuttings, helical, laminar as L
from wellsim.core.hydraulics.rheology import HerschelBulkley, fit_api

FANN = {600: 62, 300: 40, 200: 32, 100: 23, 6: 8, 3: 7}
H = (8.5 - 5.0) / 24
W = math.pi * (8.5 + 5.0) / 24
Q = 0.6 / W


def _w(rpm):
    return rpm * 2 * math.pi / 60 * (5.0 / 24)


@pytest.fixture
def trip_case(examples_dir):
    return load_case(examples_dir / "drilling_trip.yaml")


def test_newtonian_rotation_decouples_exactly():
    hb = HerschelBulkley.newtonian(30.0)
    g0 = L.slot_gradient(hb, Q, 0.5, H)
    for rpm in (40, 120, 200):
        assert helical.slot_gradient_helical(hb, Q, 0.5, _w(rpm), H)["g"] == pytest.approx(g0, rel=1e-8)


def test_no_rotation_is_the_exact_laminar_solution():
    hb = fit_api(FANN)
    r = helical.slot_gradient_helical(hb, Q, 0.5, 0.0, H)
    assert r["g"] == L.slot_gradient(hb, Q, 0.5, H)


def test_rotation_lowers_concentric_friction_for_shear_thinning_mud():
    hb = HerschelBulkley.bingham(20.0, 15.0)
    gs = [helical.slot_gradient_helical(hb, Q, 0.5, _w(rpm), H)["g"] for rpm in (0, 30, 60, 120, 200)]
    assert all(b < a for a, b in zip(gs, gs[1:]))  # COMPUTED: monotone decrease with rpm


def test_helical_quadrature_against_a_fine_grid():
    hb = HerschelBulkley.bingham(20.0, 15.0)
    w = _w(120)
    r = helical.slot_gradient_helical(hb, Q, 0.5, w, H)
    n = 100000
    y = (np.arange(n) + 0.5) * H / n
    wq = np.full(n, H / n)
    t0, T = 0.0, r["t_tangential"]
    for _ in range(100):
        res, J = helical._residuals(hb, H, y, wq, t0, T, r["g"])
        f = res[:2] - np.array([-0.5, -w])
        if np.max(np.abs(f)) < 1e-13:
            break
        d = np.linalg.solve(J[:2, :2], -f)
        t0, T = t0 + d[0], T + d[1]
    res, _ = helical._residuals(hb, H, y, wq, t0, T, r["g"])
    assert res[2] == pytest.approx(Q, rel=1e-6)  # COMPUTED: 400-point Gauss agrees with 1e5 midpoints


def test_slip_velocity_stokes_limit():
    mu_cp = 200.0
    hb = HerschelBulkley.newtonian(mu_cp)
    rho_m, rho_c, d_in = 62.4, 162.0, 0.02
    s = cuttings.slip_velocity(hb, rho_m, rho_c, d_in)
    mu = mu_cp * 2.0885434e-5 * 32.174  # lbm/(ft s)
    d = d_in / 12
    stokes = 32.174 * d * d * (rho_c - rho_m) / (18 * mu)
    assert s.re_p < 0.01
    # Schiller-Naumann reduces to Stokes as Re -> 0; the residual is the 0.15 Re^0.687 term
    assert s.v_slip == pytest.approx(stokes / (1 + 0.15 * s.re_p ** 0.687), rel=1e-6)


def test_suspension_number():
    hb = HerschelBulkley.bingham(10.0, 20.0)
    y = cuttings.suspension_number(hb, 80.0, 162.0, 0.25)
    assert y == pytest.approx((20.0 / 100) / ((0.25 / 12) * (162.0 - 80.0)), rel=1e-12)


def test_backream_example(trip_case):
    a = backream.analyse(trip_case.well, trip_case.drilling)
    rows = a["rows"]
    assert rows[0]["bit_md"] == 12000.0 and rows[-1]["bit_md"] == 9000.0
    for r in rows:
        assert r["static"]["emw_td"] == pytest.approx(12.5, rel=1e-12)  # COMPUTED: the mud column
        assert r["pump_out"]["emw_td"] > r["static"]["emw_td"]  # pumping adds annular friction
        assert r["backream_held"]["emw_td"] >= r["backream"]["emw_td"]  # pulling swabs some of it back
        sens = [r["cuttings_sensitivity"][c]["emw_td"] for c in (0.01, 0.03, 0.05)]
        assert sens[0] < sens[1] < sens[2]
        assert r["ok_swab"] and r["ok_frac"]
    # COMPUTED regression pin (evaluation, 1e-6): EMW at TD with the pipe held, bit on bottom
    assert rows[0]["backream_held"]["emw_td"] == pytest.approx(13.20, abs=0.01)
    assert any("CONCENTRIC" in w for w in a["warnings"])


def test_backream_procedure_renders(trip_case):
    from wellsim.reports.document import to_docx, to_pdf
    from wellsim.reports.procedures import backream_procedure

    doc = backream_procedure(trip_case, backream.analyse(trip_case.well, trip_case.drilling))
    assert to_pdf(doc)[:5] == b"%PDF-"
    body = zipfile.ZipFile(io.BytesIO(to_docx(doc))).read("word/document.xml").decode()
    assert "Downhole conditions" in body and "450 gpm" in body
