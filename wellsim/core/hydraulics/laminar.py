"""Exact laminar Herschel-Bulkley flow (D2), solved from the momentum balance.

SLOT (the annulus, unrolled): gap h, width W = pi (D_o + D_i) / 2, y = 0 on the INNER wall
(the pipe, moving axially at V_p), y = h on the outer wall (casing or hole, at rest). x is up
the well. With G the frictional driving gradient, G = -(dp/dx + rho g sin(theta)) in lbf/ft3,
the steady momentum balance gives a shear stress linear across the gap,

    tau(y) = tau_0 - G y,

and the Herschel-Bulkley law du/dy = f(tau) = sign(tau) ((|tau| - tau_y)_+ / K)^(1/n)
integrates in closed form. With F' = f and H' = F,

    F(tau) = ((|tau| - tau_y)_+)^(1 + 1/n) / ((1 + 1/n) K^(1/n))                 (even in tau)
    H(tau) = sign(tau) ((|tau| - tau_y)_+)^(2 + 1/n) / ((1 + 1/n)(2 + 1/n) K^(1/n))

    u(y) = V_p + [F(tau_0) - F(tau_0 - G y)] / G
    q    = integral of u dy = V_p h + F(tau_0) h / G - [H(tau_0) - H(tau_0 - G h)] / G^2

tau_0 is fixed by the no-slip condition u(h) = 0; the function is monotone in tau_0 so the
root is unique. The plug, the clinging of mud to the moving pipe and the dead zones all
come out of this one expression: nothing is fitted. COMPUTED (derivation); the Newtonian
limit q = V_p h / 2 + G h^3 / (12 mu) is checked in the tests.

PIPE (the bore), wall moving at V_p: in the pipe's own frame the flow is the stationary-wall
problem with Q_rel = Q - V_p pi R^2 (Galilean, exact for steady incompressible flow), and
tau = G r / 2 gives the Rabinowitsch integral in closed form,

    Q_rel = (pi R^3 / tau_w^3) int_{tau_y}^{tau_w} tau^2 ((tau - tau_y)/K)^(1/n) d tau,  tau_w = G R / 2.

Units: lengths ft, velocities ft/s, stresses lbf/ft2, G lbf/ft3 (psi/ft x 144).
"""

from __future__ import annotations

import math

from wellsim.core.hydraulics.rheology import HerschelBulkley
from wellsim.core.numerics import brent

__all__ = ["slot_flow", "slot_gradient", "pipe_flow", "pipe_gradient", "G_SMALL"]

G_SMALL = 1e-12  # lbf/ft3: below this the linear-shear limit is used


class _HB:
    __slots__ = ("ty", "k", "n", "a", "m", "kk")

    def __init__(self, hb: HerschelBulkley):
        self.ty, self.k, self.n = hb.tau_y_psf, hb.k_psf, hb.n
        self.a = 1.0 / self.n
        self.m = 1.0 + self.a
        self.kk = self.k ** self.a

    def f(self, tau):
        s = abs(tau) - self.ty
        if s <= 0.0:
            return 0.0
        return math.copysign(s ** self.a / self.kk, tau)

    def F(self, tau):
        s = abs(tau) - self.ty
        return 0.0 if s <= 0.0 else s ** self.m / (self.m * self.kk)

    def H(self, tau):
        s = abs(tau) - self.ty
        if s <= 0.0:
            return 0.0
        return math.copysign(s ** (self.m + 1.0) / (self.m * (self.m + 1.0) * self.kk), tau)


def _tau0_slot(p: _HB, g: float, vp: float, h: float) -> float:
    def u_h(t0):
        return vp + (p.F(t0) - p.F(t0 - g * h)) / g

    span = max(abs(g) * h, p.ty, 1e-9)
    lo, hi = -span, span
    flo, fhi = u_h(lo), u_h(hi)
    k = 0
    while flo > 0.0 and k < 200:
        lo *= 2.0
        flo = u_h(lo)
        k += 1
    while fhi < 0.0 and k < 400:
        hi *= 2.0
        fhi = u_h(hi)
        k += 1
    if flo * fhi > 0.0:
        raise ValueError("slot flow: no wall stress satisfies no-slip (inputs out of range)")
    return brent(u_h, lo, hi, fa=flo, fb=fhi, xtol=1e-14, rtol=1e-12)


def slot_flow(hb: HerschelBulkley, g: float, vp: float, h: float) -> float:
    """Flow per unit width, ft2/s, at frictional gradient ``g`` (lbf/ft3) with the y = 0 wall
    moving at ``vp`` (ft/s) and the y = h wall at rest."""
    p = _HB(hb)
    if abs(g) < G_SMALL:
        return 0.5 * vp * h  # shear uniform across the gap: linear (Couette) profile
    t0 = _tau0_slot(p, g, vp, h)
    return vp * h + p.F(t0) * h / g - (p.H(t0) - p.H(t0 - g * h)) / (g * g)


def _bracket_root(fun, target: float, scale: float):
    lo, hi = -scale, scale
    flo, fhi = fun(lo) - target, fun(hi) - target
    k = 0
    while flo > 0.0 and k < 200:
        lo *= 2.0
        flo = fun(lo) - target
        k += 1
    while fhi < 0.0 and k < 400:
        hi *= 2.0
        fhi = fun(hi) - target
        k += 1
    if flo * fhi > 0.0:
        raise ValueError("no frictional gradient gives this flow rate")
    return lo, hi, flo, fhi


def slot_gradient(hb: HerschelBulkley, q_per_width: float, vp: float, h: float) -> float:
    """The frictional gradient G (lbf/ft3) that carries ``q_per_width`` (ft2/s) through the
    slot with the inner wall at ``vp``. q is strictly increasing in G, so the root is unique;
    with a yield stress there is a range of G with no shear, and the root lands on its edge."""
    q0 = 0.5 * vp * h
    if q_per_width == q0 and (hb.tau_y == 0.0 or vp == 0.0):
        # nothing moves relative to anything (or a Newtonian Couette profile): no friction. With a
        # yield stress and the fluid at rest every |G| <= 2 tau_y / h also gives zero flow; a
        # fluid at rest transmits no friction, so the answer is 0, not the edge of that band
        return 0.0
    scale = max(12.0 * hb.k_psf * max(abs(q_per_width), abs(vp) * h, 1e-9) / h ** 3, 2.0 * hb.tau_y_psf / h, 1e-6)
    lo, hi, flo, fhi = _bracket_root(lambda gg: slot_flow(hb, gg, vp, h), q_per_width, scale)
    return brent(lambda gg: slot_flow(hb, gg, vp, h) - q_per_width, lo, hi, fa=flo, fb=fhi,
                 xtol=1e-12 * scale, rtol=1e-10)


def pipe_flow(hb: HerschelBulkley, g: float, r: float) -> float:
    """Flow (ft3/s) relative to the pipe wall in a pipe of radius ``r`` (ft) at gradient ``g``."""
    p = _HB(hb)
    tw = abs(g) * r / 2.0
    s = tw - p.ty
    if s <= 0.0:
        return 0.0
    a = p.a
    ty = p.ty
    integral = (s ** (a + 3.0) / (a + 3.0) + 2.0 * ty * s ** (a + 2.0) / (a + 2.0)
                + ty * ty * s ** (a + 1.0) / (a + 1.0)) / p.kk
    return math.copysign(math.pi * r ** 3 / tw ** 3 * integral, g)


def pipe_gradient(hb: HerschelBulkley, q_rel: float, r: float) -> float:
    """G (lbf/ft3) for a flow ``q_rel`` (ft3/s) relative to the wall. A yield-stress fluid
    needs |G| > 2 tau_y / r before anything moves; the root lands just above that."""
    if q_rel == 0.0:
        return 0.0
    scale = max(8.0 * hb.k_psf * abs(q_rel) / (math.pi * r ** 4), 2.0 * hb.tau_y_psf / r, 1e-6)
    lo, hi, flo, fhi = _bracket_root(lambda gg: pipe_flow(hb, gg, r), q_rel, scale)
    return brent(lambda gg: pipe_flow(hb, gg, r) - q_rel, lo, hi, fa=flo, fb=fhi, xtol=1e-12 * scale, rtol=1e-10)


def slot_wall_stress(hb: HerschelBulkley, g: float, vp: float, h: float) -> float:
    """Q6: shear stress on the MOVING wall (y = 0, the pipe), lbf/ft2, + pushes the pipe UP, at frictional
    gradient ``g`` with the pipe at ``vp``. tau(y) = tau_0 - G y, so this is tau_0 from the no-slip root.
    At G -> 0 (Couette) the stress is uniform and f(tau_0) = -vp / h fixes it."""
    p = _HB(hb)
    if abs(g) < G_SMALL:
        if vp == 0.0:
            return 0.0
        return -math.copysign(p.ty + p.k * (abs(vp) / h) ** p.n, vp)
    return _tau0_slot(p, g, vp, h)
