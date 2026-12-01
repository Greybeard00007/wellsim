"""Helical (axial + rotational) laminar Herschel-Bulkley flow in the slot annulus (D4).

The pipe both moves axially (V_p) and rotates (surface speed W = omega R_i); the outer wall is
at rest. In the slot representation the axial stress is linear across the gap and the
tangential stress is uniform (no tangential pressure gradient):

    tau_x(y) = tau_0 - G y,      tau_t(y) = T,      |tau| = sqrt(tau_x^2 + T^2)

A generalised-Newtonian Herschel-Bulkley fluid shears in the direction of the stress with the
rate set by the stress magnitude, gamma = ((|tau| - tau_y)_+ / K)^(1/n), so

    du/dy = gamma tau_x / |tau|,      dw/dy = gamma T / |tau|.

The unknowns tau_0, T and G satisfy three integral conditions:

    int du/dy dy = -V_p      (no slip axially)
    int dw/dy dy = -W        (no slip tangentially)
    -int y du/dy dy = q      (the axial flow per unit width; u(h) = 0 integrates by parts)

solved by damped Newton with the analytic Jacobian on Gauss-Legendre quadrature, continued
in W from the non-rotating exact solution. COMPUTED: the Newtonian limit decouples exactly
(rotation leaves the axial gradient unchanged), and W = 0 reproduces ``laminar.slot_gradient``.

What this does and does not say. In a CONCENTRIC annulus a shear-thinning or yield-stress mud
loses axial friction when the pipe turns: the rotational shear lowers the viscosity the axial
flow sees and, once |T| exceeds tau_y, removes the plug. Field ECD usually RISES with rotation
because of eccentricity, pipe whirl and cuttings re-entrainment, none of which is in this
model. The concentric result is reported as such and never as the field answer.
"""

from __future__ import annotations

import math

import numpy as np

from wellsim.core.hydraulics import laminar as L
from wellsim.core.hydraulics.rheology import HerschelBulkley

__all__ = ["slot_gradient_helical", "N_QUAD"]

N_QUAD = 400
_X, _WQ = np.polynomial.legendre.leggauss(N_QUAD)


def _residuals(hb: HerschelBulkley, h: float, y: np.ndarray, wq: np.ndarray, t0: float, T: float, G: float):
    ty, k, n = hb.tau_y_psf, hb.k_psf, hb.n
    tx = t0 - G * y
    s = np.sqrt(tx * tx + T * T)
    ex = np.maximum(s - ty, 0.0)
    gam = (ex / k) ** (1.0 / n)
    with np.errstate(divide="ignore", invalid="ignore"):
        g = np.where(s > 0.0, gam / s, 0.0)
        dgam = np.where(ex > 0.0, (1.0 / (n * k)) * (ex / k) ** (1.0 / n - 1.0), 0.0)
        dg = np.where(s > 0.0, (dgam * s - gam) / (s * s), 0.0)  # d(gamma/s)/ds
        ds_dtx = np.where(s > 0.0, tx / s, 0.0)
        ds_dT = np.where(s > 0.0, T / s, 0.0)
    up = g * tx
    wp = g * T
    # partial derivatives of the integrands
    dup_dtx = g + tx * dg * ds_dtx
    dup_dT = tx * dg * ds_dT
    dwp_dtx = T * dg * ds_dtx
    dwp_dT = g + T * dg * ds_dT
    r = np.array([wq @ up, wq @ wp, -(wq @ (y * up))])
    # tau_x = t0 - G y: d/dt0 = 1, d/dG = -y
    J = np.array([
        [wq @ dup_dtx, wq @ dup_dT, -(wq @ (y * dup_dtx))],
        [wq @ dwp_dtx, wq @ dwp_dT, -(wq @ (y * dwp_dtx))],
        [-(wq @ (y * dup_dtx)), -(wq @ (y * dup_dT)), wq @ (y * y * dup_dtx)],
    ])
    return r, J


def slot_gradient_helical(hb: HerschelBulkley, q_per_width: float, vp: float, w_surface: float, h: float) -> dict:
    """Axial frictional gradient G (lbf/ft3) for ``q_per_width`` (ft2/s) in the slot with the inner
    wall moving axially at ``vp`` and tangentially at ``w_surface`` (ft/s). Returns G, the
    non-rotating G, the tangential stress T (lbf/ft2) and whether the plug is gone (|T| > tau_y)."""
    g0 = L.slot_gradient(hb, q_per_width, vp, h)
    if w_surface == 0.0:
        return {"g": g0, "g_no_rotation": g0, "t_tangential": 0.0, "plug_broken": False, "steps": 0}
    y = 0.5 * h * (_X + 1.0)
    wq = 0.5 * h * _WQ
    # start: the non-rotating solution, its wall stress, and a tangential stress from the apparent viscosity
    p = L._HB(hb)
    t00 = L._tau0_slot(p, g0, vp, h) if abs(g0) >= L.G_SMALL else 0.0
    shear_ref = max(abs(vp) / h, abs(q_per_width) / h ** 2, abs(w_surface) / h, 1e-6)
    mu_a = hb.stress(shear_ref) / 100.0 / shear_ref
    x = np.array([t00, -mu_a * 0.0, g0])
    target = np.array([-vp, -w_surface, q_per_width])
    steps_total = 0
    n_cont = 8
    for i in range(1, n_cont + 1):
        target[1] = -w_surface * i / n_cont
        if i == 1:
            x[1] = target[1] * mu_a / h * h  # T ~ mu_a * dw/dy
            x[1] = -mu_a * w_surface / n_cont / h
        for _ in range(60):
            r, J = _residuals(hb, h, y, wq, x[0], x[1], x[2])
            f = r - target
            scale = np.array([abs(vp) + abs(w_surface) + 1e-9, abs(w_surface) + 1e-9,
                              abs(q_per_width) + abs(vp) * h + 1e-12])
            if np.all(np.abs(f) <= 1e-10 * scale):
                break
            try:
                dx = np.linalg.solve(J, -f)
            except np.linalg.LinAlgError:
                dx = -f * 1e-3
            lam = 1.0
            fn0 = np.linalg.norm(f / scale)
            for _ in range(30):
                xn = x + lam * dx
                rn, _ = _residuals(hb, h, y, wq, xn[0], xn[1], xn[2])
                if np.linalg.norm((rn - target) / scale) < fn0:
                    break
                lam *= 0.5
            x = xn
            steps_total += 1
        else:
            raise ValueError("helical slot flow did not converge")
    return {"g": float(x[2]), "g_no_rotation": g0, "t_tangential": float(x[1]),
            "plug_broken": abs(x[1]) > hb.tau_y_psf, "steps": steps_total}
