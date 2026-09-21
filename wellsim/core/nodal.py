"""Operating point: where inflow pwf(q) meets outflow pwf(q) (spec 4.6).

A scan over a log-spaced rate grid finds every sign change of

    g(q) = pwf_ipr(q) - pwf_vlp(q)

then Brent's method refines each one. An intersection is stable when g goes from
positive to negative with increasing rate (a small rate increase is choked back by
the outflow). Left-hand intersections (negative to positive) are unstable and are
reported, not silently chosen. If g < 0 everywhere the outflow needs more pressure
than the reservoir can give at any rate: the well does not flow.

Either curve may return None where it cannot be evaluated (rate above AOF, march
failure); those scan points are skipped.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Callable

from wellsim.core.numerics import brent

__all__ = ["Intersection", "NodalResult", "find_operating_point"]

Curve = Callable[[float], "float | None"]


@dataclass(frozen=True)
class Intersection:
    q: float
    pwf: float
    stable: bool

    def as_dict(self) -> dict:
        return {"q": self.q, "pwf": self.pwf, "stable": self.stable}


@dataclass
class NodalResult:
    q_scan: list[float]
    pwf_ipr: list[float | None]
    pwf_vlp: list[float | None]
    intersections: list[Intersection]
    operating: Intersection | None
    status: str  # "ok", "no_flow", "no_intersection", "unstable_only"
    warnings: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {
            "q_scan": self.q_scan, "pwf_ipr": self.pwf_ipr, "pwf_vlp": self.pwf_vlp,
            "intersections": [i.as_dict() for i in self.intersections],
            "operating": self.operating.as_dict() if self.operating else None,
            "status": self.status, "warnings": list(self.warnings),
        }


def find_operating_point(
    pwf_ipr: Curve,
    pwf_vlp: Curve,
    q_min: float,
    q_max: float,
    *,
    n_scan: int = 16,
    rate_tol: float = 1e-3,
    pressure_tol: float = 0.5,
) -> NodalResult:
    """Dual convergence at each intersection: the rate bracket is within ``rate_tol``
    (relative) AND the IPR-minus-VLP pressure residual is within ``pressure_tol`` (psi)."""
    if not (0.0 < q_min < q_max):
        raise ValueError("need 0 < q_min < q_max")
    n_scan = max(4, int(n_scan))
    ratio = (q_max / q_min) ** (1.0 / (n_scan - 1))
    q_scan = [q_min * ratio**i for i in range(n_scan)]
    q_scan[-1] = q_max
    ipr_vals: list[float | None] = []
    vlp_vals: list[float | None] = []
    warnings: list[str] = []
    cache: dict[float, float | None] = {}

    def g(q: float) -> float | None:
        if q in cache:
            return cache[q]
        a = pwf_ipr(q)
        b = pwf_vlp(q)
        val = None if (a is None or b is None) else a - b
        cache[q] = val
        return val

    for q in q_scan:
        a = pwf_ipr(q)
        b = pwf_vlp(q)
        ipr_vals.append(a)
        vlp_vals.append(b)
        cache[q] = None if (a is None or b is None) else a - b

    valid = [(q, cache[q]) for q in q_scan if cache[q] is not None]
    n_invalid = n_scan - len(valid)
    if n_invalid:
        warnings.append(f"{n_invalid} of {n_scan} scan rates could not be evaluated on one of the curves")
    if len(valid) < 2:
        return NodalResult(q_scan, ipr_vals, vlp_vals, [], None, "no_intersection", warnings +
                           ["fewer than two valid scan points"])

    intersections: list[Intersection] = []
    for (qa, ga), (qb, gb) in zip(valid, valid[1:]):
        if ga == 0.0:
            intersections.append(Intersection(qa, pwf_ipr(qa), gb < 0.0))
            continue
        if ga * gb > 0.0:
            continue

        def gg(q: float) -> float:
            v = g(q)
            if v is None:
                raise RuntimeError(f"curve not evaluable at q = {q}")
            return v

        try:
            q_root = brent(gg, qa, qb, fa=ga, fb=gb, xtol=1e-9 * q_max, rtol=rate_tol, ftol=pressure_tol)
        except RuntimeError as e:
            warnings.append(str(e))
            continue
        pwf = pwf_ipr(q_root)
        if pwf is None:
            continue
        intersections.append(Intersection(q_root, pwf, stable=ga > 0.0 > gb))

    if not intersections:
        if all(gv < 0.0 for _, gv in valid):
            status = "no_flow"
            warnings.append("outflow pressure exceeds inflow pressure at every scanned rate: the well does not flow")
        else:
            status = "no_intersection"
            warnings.append("no intersection found on the scanned rate range")
        return NodalResult(q_scan, ipr_vals, vlp_vals, [], None, status, warnings)

    stable = [i for i in intersections if i.stable]
    if len(intersections) > 1:
        warnings.append(
            f"{len(intersections)} intersections found; {len(stable)} stable, "
            f"{len(intersections) - len(stable)} unstable (left-hand)"
        )
    if stable:
        op = max(stable, key=lambda i: i.q)
        status = "ok"
    else:
        op = max(intersections, key=lambda i: i.q)
        status = "unstable_only"
        warnings.append("only unstable intersections found; reported operating point is not a steady state")
    return NodalResult(q_scan, ipr_vals, vlp_vals, intersections, op, status, warnings)
