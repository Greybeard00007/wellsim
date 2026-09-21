"""Marching integrator for the wellbore pressure profile (spec 4.3).

The gradient correlations give dp/dx = F(x, p) / (1 - Ma^2) with x measured depth.
Near a choked exit Ma -> 1 and dp/dx is singular, so the march is not done in x but
in a parameter s with

    dx/ds = +/- (1 - Ma^2)        dp/ds = +/- F(x, p)

(sign + marching downward, - marching upward). Both right-hand sides are bounded, the
sonic point becomes an ordinary point where x stalls while p keeps rising, and away
from it dx/ds ~ 1 so an s-step is a depth step. Steps are taken with the embedded
Bogacki-Shampine 3(2) pair with first-same-as-last, so an accepted step costs three
gradient evaluations. Step size is controlled on the pressure error (spec: 0.1 psi
per segment, ``p_tol``) and on depth error (``x_tol``), capped at ``max_step`` ft and at
the distance to the next conduit boundary, so geometry changes are always landed on
exactly. Adaptive refinement where the gradient changes fast follows from the error
control.

Marching upward from a bottomhole pressure, reaching Ma = 1 before the exit means the
flow would choke inside the pipe: the march stops and reports it. Marching downward
from a choked exit starts exactly at Ma = 1 and is regular.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Callable

import numpy as np

from wellsim.core.exit import K_RATIO_DEFAULT
from wellsim.core.vlp.correlations import single_phase_gas

if TYPE_CHECKING:
    from wellsim.core.geometry import FlowSegment
    from wellsim.core.pvt.base import PVTModel
    from wellsim.core.temperature import LinearTemperature

__all__ = ["MarchResult", "march", "ChokedInside"]


class _BelowFloor(Exception):
    pass


class ChokedInside(Exception):
    def __init__(self, md: float, p: float):
        self.md, self.p = md, p
        super().__init__(f"flow reaches Mach 1 inside the conduit at md {md:.1f} ft, p {p:.1f} psia")


@dataclass
class MarchResult:
    md: np.ndarray
    p: np.ndarray
    t: np.ndarray
    rho: np.ndarray
    v: np.ndarray
    mach: np.ndarray
    re: np.ndarray
    f: np.ndarray
    conduit: list[str]
    p_end: float
    md_end: float
    ok: bool
    message: str = ""
    steps: int = 0
    evaluations: int = 0
    correlation: str = single_phase_gas.NAME
    choked_md: float | None = None
    rejected: int = 0

    def as_dict(self) -> dict:
        return {
            "correlation": self.correlation,
            "md": self.md.tolist(), "p": self.p.tolist(), "t": self.t.tolist(), "rho": self.rho.tolist(),
            "v": self.v.tolist(), "mach": self.mach.tolist(), "re": self.re.tolist(), "f": self.f.tolist(),
            "conduit": list(self.conduit), "p_end": self.p_end, "md_end": self.md_end, "ok": self.ok,
            "message": self.message, "steps": self.steps, "evaluations": self.evaluations,
        }


@dataclass
class _Trace:
    md: list = field(default_factory=list)
    p: list = field(default_factory=list)
    t: list = field(default_factory=list)
    rho: list = field(default_factory=list)
    v: list = field(default_factory=list)
    mach: list = field(default_factory=list)
    re: list = field(default_factory=list)
    f: list = field(default_factory=list)
    conduit: list = field(default_factory=list)

    def add(self, x: float, g, conduit: str) -> None:
        self.md.append(x)
        self.p.append(g.p)
        self.t.append(g.t)
        self.rho.append(g.rho)
        self.v.append(g.v)
        self.mach.append(g.mach)
        self.re.append(g.re)
        self.f.append(g.f)
        self.conduit.append(conduit)


def march(
    pvt: "PVTModel",
    segments: list["FlowSegment"],
    temperature: "LinearTemperature",
    w: float,
    p_start: float,
    md_start: float,
    md_end: float,
    *,
    max_step: float = 100.0,
    p_tol: float = 0.1,
    x_tol: float = 0.05,
    min_step: float = 1e-4,
    k_ratio: float = K_RATIO_DEFAULT,
    p_floor: float = 1.0,
    correlation: str = single_phase_gas.NAME,
) -> MarchResult:
    """Integrate the pressure from ``md_start`` to ``md_end`` for mass rate ``w`` (lbm/s).

    ``segments`` must cover the interval. Returns the profile (one row per accepted
    step) and ``p_end``. ``ok`` is False if the flow chokes inside (marching upward) or
    the pressure falls below ``p_floor``; ``message`` says why.
    """
    if correlation != single_phase_gas.NAME:
        raise NotImplementedError(f"VLP correlation {correlation!r} lands in M3")
    if md_end == md_start:
        raise ValueError("md_start and md_end are equal")
    down = md_end > md_start
    sign = 1.0 if down else -1.0
    lo, hi = min(md_start, md_end), max(md_start, md_end)
    path = [s for s in segments if s.bottom_md > lo + 1e-9 and s.top_md < hi - 1e-9]
    if not path:
        raise ValueError("no segments cover the march interval")
    if not down:
        path = path[::-1]

    trace = _Trace()
    n_eval = 0
    n_steps = 0
    n_rej = 0
    x, p = float(md_start), float(p_start)
    h = max_step

    def rhs(seg, xx, pp):
        nonlocal n_eval
        if pp < p_floor:
            raise _BelowFloor
        n_eval += 1
        g = single_phase_gas.gas_gradient(pvt, pp, temperature.at(xx), w, seg, k_ratio)
        if g.mach >= 1.0 and not down:
            raise ChokedInside(xx, pp)
        ek = min(g.ek, 1.0)
        return sign * (1.0 - ek), sign * (g.grav + g.fric), g

    def finish(ok, msg, choked_md=None):
        return MarchResult(
            md=np.array(trace.md), p=np.array(trace.p), t=np.array(trace.t), rho=np.array(trace.rho),
            v=np.array(trace.v), mach=np.array(trace.mach), re=np.array(trace.re), f=np.array(trace.f),
            conduit=trace.conduit, p_end=p, md_end=x, ok=ok, message=msg, steps=n_steps,
            evaluations=n_eval, correlation=correlation, choked_md=choked_md, rejected=n_rej,
        )

    try:
        for seg in path:
            x_target = min(seg.bottom_md, hi) if down else max(seg.top_md, lo)
            k1 = rhs(seg, x, p)
            if not trace.md:
                trace.add(x, k1[2], seg.conduit)
            while True:
                remaining = abs(x_target - x)
                if remaining <= 1e-7:
                    break
                h = min(h, max_step, remaining)
                while True:
                    try:
                        k2 = rhs(seg, x + 0.5 * h * k1[0], p + 0.5 * h * k1[1])
                        k3 = rhs(seg, x + 0.75 * h * k2[0], p + 0.75 * h * k2[1])
                        x3 = x + h * (2.0 / 9.0 * k1[0] + 1.0 / 3.0 * k2[0] + 4.0 / 9.0 * k3[0])
                        p3 = p + h * (2.0 / 9.0 * k1[1] + 1.0 / 3.0 * k2[1] + 4.0 / 9.0 * k3[1])
                        if p3 < p_floor:
                            raise _BelowFloor
                        k4 = rhs(seg, x3, p3)
                    except _BelowFloor:
                        if h <= min_step:
                            return finish(False, f"pressure fell below {p_floor} psia near md {x:.1f} ft")
                        n_rej += 1
                        h = max(min_step, 0.25 * h)
                        continue
                    x2 = x + h * (7.0 / 24.0 * k1[0] + 0.25 * k2[0] + 1.0 / 3.0 * k3[0] + 0.125 * k4[0])
                    p2 = p + h * (7.0 / 24.0 * k1[1] + 0.25 * k2[1] + 1.0 / 3.0 * k3[1] + 0.125 * k4[1])
                    err = max(abs(p3 - p2) / p_tol, abs(x3 - x2) / x_tol)
                    if err <= 1.0 or h <= min_step:
                        break
                    n_rej += 1
                    h = max(min_step, h * max(0.2, 0.9 * err ** (-1.0 / 3.0)))
                # accept
                if down and x3 > x_target:
                    x3 = x_target  # round-off guard; dx/ds <= 1 makes overshoot impossible otherwise
                if not down and x3 < x_target:
                    x3 = x_target
                x, p = x3, p3
                k1 = k4
                n_steps += 1
                trace.add(x, k1[2], seg.conduit)
                if err > 0.0:
                    h = h * min(4.0, max(0.2, 0.9 * err ** (-1.0 / 3.0)))
                else:
                    h = h * 4.0
    except ChokedInside as e:
        return finish(False, str(e), choked_md=e.md)
    return finish(True, "")


def pressure_at(result: MarchResult, md: float) -> float:
    """Interpolate the profile pressure at a measured depth."""
    order = np.argsort(result.md)
    return float(np.interp(md, result.md[order], result.p[order]))
