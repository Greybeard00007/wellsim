"""Eccentric annulus (D4b): the exact laminar slot solution applied strip by strip around the
circumference, all strips at one axial gradient.

With the pipe offset by e (R_o - R_i) from the hole axis, the local gap at angle phi is

    h(phi) = h_bar (1 + e cos phi),    h_bar = R_o - R_i,    0 <= e < 1,

and each strip of width R_m d phi (R_m the mean radius) carries the slot flow of
``laminar.slot_flow`` at the common gradient G with the pipe wall moving at V_p:

    Q = 2 int_0^pi q(G, V_p, h(phi)) R_m d phi.

Azimuthal flow between strips is neglected: the narrow-gap treatment of the eccentric annulus
(as in Iyoho and Azar 1981, MEMORY attribution). It is derived, not fitted, and it shows the
narrow-side dead zone of a yield-stress mud (strips where |G| h(phi) / 2 < tau_y carry nothing
but the pipe-dragged film), which is where cuttings settle and gels persist.

Checks (COMPUTED): e = 0 is the concentric solution exactly; for a Newtonian fluid with the
pipe at rest the gradient ratio is 1 / (1 + 1.5 e^2), the narrow-gap result from the integral
of h^3 (0.4 when the pipe lies on the wall).

Gauss-Legendre in phi on [0, pi]; the tau_0 root of every strip is bisected in one vectorised
pass. Laminar only: in turbulent flow the concentric value is kept and the result says so.
"""

from __future__ import annotations

import math

import numpy as np

from wellsim.core.hydraulics import laminar as L
from wellsim.core.hydraulics.rheology import HerschelBulkley
from wellsim.core.numerics import brent

__all__ = ["slot_flow_vec", "eccentric_q", "eccentric_gradient", "N_PHI"]

N_PHI = 48
_PX, _PW = np.polynomial.legendre.leggauss(N_PHI)
_PHI = 0.5 * math.pi * (_PX + 1.0)
_PHW = 0.5 * math.pi * _PW


def _F(t, ty, m, kk):
    s = np.abs(t) - ty
    return np.where(s > 0.0, np.maximum(s, 0.0) ** m / (m * kk), 0.0)


def _H(t, ty, m, kk):
    s = np.abs(t) - ty
    return np.where(s > 0.0, np.sign(t) * np.maximum(s, 0.0) ** (m + 1.0) / (m * (m + 1.0) * kk), 0.0)


def slot_flow_vec(hb: HerschelBulkley, g: float, vp: float, h: np.ndarray) -> np.ndarray:
    """``laminar.slot_flow`` for an array of gaps at one gradient (ft2/s per unit width)."""
    h = np.asarray(h, dtype=float)
    if abs(g) < L.G_SMALL:
        return 0.5 * vp * h
    ty, n, k = hb.tau_y_psf, hb.n, hb.k_psf
    m = 1.0 + 1.0 / n
    kk = k ** (1.0 / n)

    def uh(t0):
        return vp + (_F(t0, ty, m, kk) - _F(t0 - g * h, ty, m, kk)) / g

    span = np.maximum(np.abs(g) * h + ty, 1e-9)
    lo, hi = -span.copy(), span.copy()
    for _ in range(200):
        bad_lo, bad_hi = uh(lo) > 0.0, uh(hi) < 0.0
        if not (bad_lo.any() or bad_hi.any()):
            break
        lo = np.where(bad_lo, 2.0 * lo, lo)
        hi = np.where(bad_hi, 2.0 * hi, hi)
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        neg = uh(mid) < 0.0
        lo = np.where(neg, mid, lo)
        hi = np.where(neg, hi, mid)
    t0 = 0.5 * (lo + hi)
    return vp * h + _F(t0, ty, m, kk) * h / g - (_H(t0, ty, m, kk) - _H(t0 - g * h, ty, m, kk)) / (g * g)


def eccentric_q(hb: HerschelBulkley, g: float, vp: float, d_outer_in: float, d_inner_in: float, e: float) -> float:
    """Total annulus flow (ft3/s) at gradient ``g`` (lbf/ft3)."""
    ro, ri = d_outer_in / 24.0, d_inner_in / 24.0
    hbar = ro - ri
    rm = 0.5 * (ro + ri)
    h = hbar * (1.0 + e * np.cos(_PHI))
    return float(2.0 * rm * (_PHW @ slot_flow_vec(hb, g, vp, h)))


def eccentric_gradient(hb: HerschelBulkley, q: float, vp: float, d_outer_in: float, d_inner_in: float,
                       e: float) -> float:
    """G (lbf/ft3) carrying ``q`` ft3/s up the eccentric annulus, pipe at ``vp`` ft/s."""
    if not (0.0 <= e < 1.0):
        raise ValueError(f"eccentricity must be in [0, 1), got {e}")
    ro, ri = d_outer_in / 24.0, d_inner_in / 24.0
    w = math.pi * (ro + ri)
    g_c = L.slot_gradient(hb, q / w, vp, ro - ri)  # concentric: the start and the e = 0 answer
    if e == 0.0:
        return g_c
    if q == 0.5 * vp * (ro - ri) * w and (hb.tau_y == 0.0 or vp == 0.0):
        return 0.0

    def f(gg):
        return eccentric_q(hb, gg, vp, d_outer_in, d_inner_in, e) - q

    # eccentricity lowers the gradient for a given flow: the root lies between 0 and the concentric value
    a, b = 0.0, g_c if g_c != 0.0 else 1e-6
    fa, fb = f(a), f(b)
    k = 0
    while fa * fb > 0.0 and k < 60:
        b *= 2.0
        a = -b if g_c < 0.0 and k > 3 else a
        fa, fb = f(a), f(b)
        k += 1
    if fa * fb > 0.0:
        raise ValueError("eccentric annulus: no gradient carries this flow")
    return brent(f, a, b, fa=fa, fb=fb, xtol=1e-12 * max(abs(g_c), 1e-9), rtol=1e-9)
