"""Q6: the drillstring as an elastic rod, coupled to the transient surge model (Q3).

Axial motion (COMPUTED from Newton and Hooke; x measured DOWN the string, w the pipe velocity + UP,
F the dynamic tension + in tension, both measured from the static state):

    m dw/dt = -dF/dx + f          dF/dt = -EA dw/dx

m is the mass per foot of steel PLUS the mud in the bore (closed end: the float carries the bore mud
with the pipe), EA the steel stiffness; the wave speed is c = sqrt(EA / m) and the impedance Z = m c.
Along dx/dt = +c, F + Z w is carried unchanged; along dx/dt = -c, F - Z w. The string is cut into
cells of equal wave TRAVEL TIME, so every cell is crossed in one sub-step and its impedance is simply
its mass / dt; component changes inside a cell are averaged by mass (a local timing error of one
sub-step). The total travel time is made a whole number of sub-steps by scaling every wave speed by
the same factor (reported; under 2.5% by construction).

External loads are lumped at the nodes, each node carrying half of each neighbouring cell:
- mud drag on the pipe wall, from the exact laminar slot solution's wall stress at the local flow and
  pipe speed (scaled by turbulent over laminar G; concentric even when the annulus friction is eccentric);
- the dynamic annulus pressure on every shoulder (change of pipe OD) and on the closed bit;
- Coulomb wall friction, capacity mu N per foot with the soft-string contact force
  N = |T kappa + w_b g_perp| (T the static buoyed tension of the hanging string, kappa the curvature
  vector of the survey, g_perp the part of gravity normal to the pipe). A node whose net load cannot
  overcome its capacity sticks (w = 0); otherwise friction opposes its motion.

A node has no mass, so with loads P (up) its velocity follows from the two characteristics:
w = (C+ - C- + P) / (Z_above + Z_below). Top: the block velocity (derrick and drill line rigid). Bit:
C+ only, with the pressure on the closed end.

Not modelled (stated on the result): torsion, lateral vibration, derrick / drill-line stretch, the
friction already mobilised in the static state (the string starts with none), Poisson coupling.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from wellsim.core.constants import G_C

N_MIN_CELLS = 100  # at least this many travel-time cells: 40 left the time-step check at 0.67% against 0.5%, 100 gives 0.42%


def _a(d_in: float) -> float:
    return math.pi * (d_in / 12.0) ** 2 / 4.0


def tangent(well, md: float) -> np.ndarray:
    """Unit tangent (north, east, down) at ``md``: the minimum-curvature arc for an inc/azi survey,
    the TVD slope in one vertical plane for an MD/TVD survey, vertical without a survey."""
    sv = well.survey
    if sv is None:
        return np.array([0.0, 0.0, 1.0])
    from wellsim.cases.schema import _unit

    if sv[0].inc is not None:
        for a, b in zip(sv, sv[1:]):
            if md <= b.md:
                ta, tb = _unit(a.inc, a.azi or 0.0), _unit(b.inc, b.azi or 0.0)
                c = float(np.clip(ta @ tb, -1.0, 1.0))
                beta = math.acos(c)
                if beta < 1e-9:
                    return ta
                th = beta * min(max((md - a.md) / (b.md - a.md), 0.0), 1.0)
                nvec = (tb - c * ta) / math.sin(beta)
                return math.cos(th) * ta + math.sin(th) * nvec
        return _unit(sv[-1].inc, sv[-1].azi or 0.0)
    inc = math.radians(well.inclination_at(md))
    return np.array([math.sin(inc), 0.0, math.cos(inc)])


@dataclass
class PipeGrid:
    md: np.ndarray  # node MDs, surface (0) to the bit
    Z: np.ndarray  # cell impedances, lbf / (ft/s)
    dt_s: float  # sub-step, s
    substeps: int  # sub-steps per fluid step
    adjust: float  # common wave-speed scaling - 1
    c_nominal: float  # travel-time average wave speed (bit depth / travel time), ft/s
    travel_time: float  # s, surface to bit
    span_lo: np.ndarray  # MD extent each node carries (half cells)
    span_hi: np.ndarray
    cap: np.ndarray  # Coulomb capacity per node, lbf
    shoulders: list  # (node index, junction MD, A_above - A_below ft2): up force = p' dA
    a_end: float  # ft2, closed-end area at the bit
    ea_mean: float  # lbf, length-weighted EA (for the stretch check)
    friction_total: float  # lbf, sum of the capacities


def build(well, drilling, geom, dt: float, rho_mud: float) -> PipeGrid:
    sd = drilling.string_dynamics
    E = sd.youngs_modulus * 144.0  # lbf/ft2
    rho_s = sd.steel_density
    segs = []  # (top, bottom, m slug/ft, EA lbf, c ft/s, w_b lbf/ft, a_od ft2)
    for iv in geom.intervals:
        a_s = (1.0 - iv.tj_frac) * (_a(iv.od) - _a(iv.id)) + iv.tj_frac * (_a(iv.tj_od) - _a(iv.id))
        m = (rho_s * a_s + rho_mud * _a(iv.id)) / G_C
        ea = E * a_s
        segs.append((iv.top, iv.bottom, m, ea, math.sqrt(ea / m), (rho_s - rho_mud) * a_s, _a(iv.od)))
    bit = geom.bit_md
    T = sum((b - a) / c for a, b, _, _, c, _, _ in segs)
    sub = max(1, math.ceil(N_MIN_CELLS * dt / T))
    dt_s = dt / sub
    n = max(1, round(T / dt_s))
    k = T / (n * dt_s)  # every speed times k: the travel time becomes n sub-steps exactly
    # travel time (scaled) at each segment boundary, then node MDs at equal travel-time spacing
    tb = np.concatenate([[0.0], np.cumsum([(b - a) / (c * k) for a, b, _, _, c, _, _ in segs])])
    xb = np.array([segs[0][0]] + [s[1] for s in segs])
    md = np.interp(np.arange(n + 1) * dt_s, tb, xb)
    md[-1] = bit
    # cell mass by integrating m over the cell
    mcum_x = xb
    mcum = np.concatenate([[0.0], np.cumsum([s[2] * (s[1] - s[0]) for s in segs])])
    cell_mass = np.diff(np.interp(md, mcum_x, mcum))
    Z = cell_mass / dt_s
    span_lo = np.concatenate([[md[0]], 0.5 * (md[:-1] + md[1:])])
    span_hi = np.concatenate([0.5 * (md[:-1] + md[1:]), [md[-1]]])
    # Coulomb capacity: soft-string contact force with the static buoyed tension, on a fine grid
    xs = np.linspace(0.0, bit, max(int(bit / 10.0), 50) + 1)

    def seg_at(x):
        for s in segs:
            if s[0] - 1e-9 <= x <= s[1] + 1e-9:
                return s
        return segs[-1]

    t_vec = np.array([tangent(well, x) for x in xs])
    wb = np.array([seg_at(x)[5] for x in xs])
    # static effective tension from the bit up: T(x) = int_x^bit w_b cos(inc) ds
    ax = wb * t_vec[:, 2]
    tens = np.concatenate([np.cumsum((0.5 * (ax[1:] + ax[:-1]) * np.diff(xs))[::-1])[::-1], [0.0]])
    kappa = np.gradient(t_vec, xs, axis=0)
    g = np.array([0.0, 0.0, 1.0])
    g_perp = g[None, :] - t_vec[:, 2:3] * t_vec
    N = np.linalg.norm(tens[:, None] * kappa + wb[:, None] * g_perp, axis=1)
    shoe = well.shoe_md or 0.0
    mu = np.where(xs <= shoe, sd.friction_cased, sd.friction_open)
    fc = mu * N
    fcum = np.concatenate([[0.0], np.cumsum(0.5 * (fc[1:] + fc[:-1]) * np.diff(xs))])
    cap = np.interp(span_hi, xs, fcum) - np.interp(span_lo, xs, fcum)
    cap[0] = 0.0  # the top node is driven by the block
    shoulders = []
    for s1, s2 in zip(segs, segs[1:]):
        d_a = s1[6] - s2[6]
        if abs(d_a) > 1e-12:
            shoulders.append((int(np.argmin(np.abs(md - s1[1]))), s1[1], d_a))
    ea_mean = sum(s[3] * (s[1] - s[0]) for s in segs) / max(bit - segs[0][0], 1e-9)
    return PipeGrid(md, Z, dt_s, sub, k - 1.0, bit / (T / k) if T > 0 else 0.0, n * dt_s, span_lo, span_hi, cap,
                    shoulders, segs[-1][6], ea_mean, float(cap.sum()))


class PipeState:
    """Velocities and tensions at the nodes; F_up is the tension just above a node, F_dn just below."""

    def __init__(self, g: PipeGrid):
        n = len(g.md)
        self.g = g
        self.w = np.zeros(n)
        self.f_up = np.zeros(n)
        self.f_dn = np.zeros(n)
        self.stuck = np.zeros(n, dtype=bool)

    def step(self, w_top: float, p_load: np.ndarray, a_add: np.ndarray | None = None,
             b_add: np.ndarray | None = None) -> None:
        """One sub-step with the block at ``w_top`` and node loads ``p_load`` (lbf, + up, without the
        wall friction, which is applied here), plus velocity-dependent loads a_add + b_add w solved
        implicitly (the annulus pressure on shoulders and the bit; b_add <= 0, a dashpot)."""
        n1 = len(self.w)
        a_add = np.zeros(n1) if a_add is None else a_add
        b_add = np.zeros(n1) if b_add is None else b_add
        g, w, fu, fd = self.g, self.w, self.f_up, self.f_dn
        Z = g.Z
        cp = fd[:-1] + Z * w[:-1]  # arriving at nodes 1..n from above
        cm = fu[1:] - Z * w[1:]  # arriving at nodes 0..n-1 from below
        nw = np.empty_like(w)
        nfu = np.empty_like(fu)
        nfd = np.empty_like(fd)
        # top node: the block
        nw[0] = w_top
        nfd[0] = cm[0] + Z[0] * w_top
        nfu[0] = nfd[0]
        # interior nodes
        s = cp[:-1] - cm[1:] + p_load[1:-1] + a_add[1:-1]
        zs = Z[:-1] + Z[1:] - b_add[1:-1]
        cap = g.cap[1:-1]
        stick = np.abs(s) <= cap
        pf = np.where(stick, -s, -np.sign(s) * cap)
        wi = (s + pf) / zs
        nw[1:-1] = np.where(stick, 0.0, wi)
        nfu[1:-1] = cp[:-1] - Z[:-1] * nw[1:-1]
        nfd[1:-1] = nfu[1:-1] + p_load[1:-1] + a_add[1:-1] + b_add[1:-1] * nw[1:-1] + pf
        # bit
        sb = cp[-1] + p_load[-1] + a_add[-1]
        capb = g.cap[-1]
        if abs(sb) <= capb:
            nw[-1], pfb = 0.0, -sb
        else:
            pfb = -math.copysign(capb, sb)
            nw[-1] = (sb + pfb) / (Z[-1] - b_add[-1])
        nfu[-1] = cp[-1] - Z[-1] * nw[-1]
        nfd[-1] = 0.0
        self.stuck[1:-1] = stick
        self.stuck[-1] = abs(sb) <= capb
        self.w, self.f_up, self.f_dn = nw, nfu, nfd
