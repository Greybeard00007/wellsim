"""D4b: eccentric annulus by the narrow-gap strip solution.

Anchors (COMPUTED): e = 0 is the concentric exact solution; for a Newtonian fluid the gradient
ratio is 1/(1 + 1.5 e^2) from the integral of h^3 around the circumference, with the pipe still
or moving (the moving-wall term integrates h, which eccentricity does not change); the
vectorised strip solver equals the scalar slot solver strip by strip.
"""

from __future__ import annotations

import numpy as np
import pytest

from wellsim.cases.loader import load_case
from wellsim.cases.schema import Case
from wellsim.core.hydraulics import eccentric as E, laminar as L, surge
from wellsim.core.hydraulics.rheology import HerschelBulkley, fit_api

FANN = {600: 62, 300: 40, 200: 32, 100: 23, 6: 8, 3: 7}


@pytest.mark.parametrize("vp", [0.0, -1.0, 1.0])
@pytest.mark.parametrize("e", [0.3, 0.6, 0.9])
def test_newtonian_narrow_gap_ratio(e, vp):
    hb = HerschelBulkley.newtonian(30.0)
    g0 = E.eccentric_gradient(hb, 0.6, vp, 8.5, 5.0, 0.0)
    assert E.eccentric_gradient(hb, 0.6, vp, 8.5, 5.0, e) / g0 == pytest.approx(1.0 / (1.0 + 1.5 * e * e), rel=1e-7)


def test_zero_eccentricity_is_concentric():
    hb = fit_api(FANN)
    w = np.pi * (8.5 + 5.0) / 24
    assert E.eccentric_gradient(hb, 0.6, 0.5, 8.5, 5.0, 0.0) == L.slot_gradient(hb, 0.6 / w, 0.5, (8.5 - 5.0) / 24)


def test_vectorised_strips_match_scalar_slot():
    hb = fit_api(FANN)
    hs = np.array([0.02, 0.07, 0.15])
    for g in (0.8, -2.0, 6.0):
        vec = E.slot_flow_vec(hb, g, 0.4, hs)
        for h, q in zip(hs, vec):
            assert q == pytest.approx(L.slot_flow(hb, g, 0.4, h), rel=1e-9, abs=1e-14)


def test_yield_stress_narrow_side_dead_zone():
    hb = HerschelBulkley.bingham(20.0, 20.0)
    g = 3.0  # lbf/ft3: below 2 tau_y / h on the narrow side, above it on the wide side
    hbar = (8.5 - 5.0) / 24
    narrow, wide = hbar * (1 - 0.9), hbar * (1 + 0.9)
    q = E.slot_flow_vec(hb, g, 0.0, np.array([narrow, wide]))
    assert abs(q[0]) < 1e-30 and q[1] > 1e-6  # COMPUTED (q[0] is -7.6e-48, bisection round-off): |G| h / 2 < tau_y on the narrow side: nothing moves


def test_eccentricity_reduces_friction_for_yield_stress_mud_less_than_newtonian():
    hb = fit_api(FANN)
    g0 = E.eccentric_gradient(hb, 0.6, 0.0, 8.5, 5.0, 0.0)
    r = E.eccentric_gradient(hb, 0.6, 0.0, 8.5, 5.0, 0.9) / g0
    assert 1.0 / (1.0 + 1.5 * 0.81) < r < 1.0  # COMPUTED: yield stress resists the redistribution


def test_eccentric_string_swabs_less(examples_dir):
    c = load_case(examples_dir / "drilling_trip.yaml")
    hb = surge.mud_model(c.drilling.mud)
    fr = []
    for e in (0.0, 0.5, 0.9):
        d = c.model_dump()
        d["drilling"]["eccentricity"] = e
        cc = Case.model_validate(d)
        geom = surge.build_geometry(cc.well, cc.drilling, 12000.0)
        fr.append(surge.profile(cc.well, cc.drilling, hb, geom, 1.0, 0.0, [12000.0]).friction_psi)
    assert fr[0] < fr[1] < fr[2] < 0.0  # swab (negative) shrinks as the pipe moves off centre


def test_concentric_default_is_warned(examples_dir):
    c = load_case(examples_dir / "drilling_trip.yaml")
    assert any("CONCENTRIC" in w for w in surge.eccentricity_notes(c.drilling))
