"""Kick tolerance (Q4): the largest gas kick the open hole can take.

Definition (the industry single-bubble method, written out here from first principles; COMPUTED):
a gas influx of mass m is taken at the bit with the formation ``intensity`` ppg EMW above the static
mud column there,

    p_bh = p_static_mud(TVD_bit) + 0.052 KI TVD_bit,

the well is shut in, and the gas is circulated out holding the bottomhole pressure at p_bh (the
driller's method, first circulation: the mud below the gas is the original mud). Kick tolerance is
the largest m, reported as the pit gain (the bubble volume at shut-in, bbl), for which the pressure
at EVERY open-hole point stays at or below its fracture pressure less the safety margin, at shut-in
and at every position of the gas on its way up.

Model:

- One continuous gas bubble filling the annulus (single bubble: the conservative idealisation, the
  gas concentrated in the shortest column possible would be less severe; a dispersed influx gives
  LOWER pressures above it). Its mass is conserved (no further influx, no gas dissolving in the mud).
- Real gas: rho_g = p M / (z R T) with the Dranchuk-Abou-Kassem z of the influx gravity (dry_gas.py),
  at the static (geothermal) temperature of its depth.
- Annulus capacity per foot from the bit-on-bottom geometry (surge.build_geometry: hole or caliper
  minus the string, tool joints averaged by length), so the gas is long beside the BHA and short
  beside the drillpipe; the hydrostatic of a column is its TVD extent, so gas in a horizontal
  section costs no hydrostatic at all.
- Mud: the downhole density of Q2 (constant, compositional or lab table), dp/dTVD = rho(p, T) x 0.052/7.4805 (the 0.052 basis, core/units.py),
  at the pressure the column actually sees (elevated beside and above the gas).
- Annular friction while circulating is NOT added: with the choke holding the bottomhole pressure,
  friction between the bit and a point lowers the pressure at that point, so leaving it out
  overstates every open-hole pressure (conservative), stated on the result.
- Pressure at an open-hole point z for the bubble between MD s_t (top) and s_b (bottom):
  below the gas, p_bh less the mud from the bit up to z; inside it, the gas column; above it, the gas
  top pressure less the mud from the top up to z.
- The worst position for a point is with the gas top AT the point (more gas below it, as expanded as it
  can be there), or, where the annulus widens or the hole turns horizontal, a position in between. The
  search therefore takes every position with the gas top at a check point or at an annulus boundary
  (solved exactly, Brent on the bottom MD), the gas bottom at every annulus boundary, and a uniform
  sweep of N_SWEEP bottom positions; the maximum over all of them is checked against the limit.
- The fracture limit is the pore/fracture window's fracture EMW at each check point, with the
  shoe taking the LOT/FIT of well.formation_strength when given (measured beats the window).

The mass search keeps a proven bracket (CLAUDE.md): the reported pit gain passes, and a kick
REL_TOL larger fails. Tolerance relative to the answer.
"""

from __future__ import annotations

import bisect
import math
from dataclasses import dataclass, field
from typing import Any
from collections.abc import Callable

from wellsim.core.hydraulics import surge
from wellsim.core.hydraulics.mud_pvt import mud_state
from wellsim.core.numerics import brent
from wellsim.core.pvt.dry_gas import DryGasPVT
from wellsim.core.constants import MUD_PSI_FT_PER_LBM_FT3, PSI_PER_PPG_FT
from wellsim.core.constants import FT3_PER_BBL

__all__ = ["KickModel", "kick_tolerance", "tolerance_vs_intensity", "tolerance_vs_depth", "REL_TOL", "N_SWEEP"]

REL_TOL = 0.002  # on the kick mass, relative to the answer
N_SWEEP = 40  # uniform bubble-bottom positions between the bit and the shallowest check point
DS_MAX = 250.0  # ft MD per gas integration step (midpoint rule; the gas gradient is nearly constant)
MUD_STEP = 250.0  # ft TVD per RK4 step for a pressure-dependent mud
DEFAULT_GRADIENT = 1.5 / 100.0  # degF/ft, used only without drilling.temperature (MEMORY typical, warned)
DEFAULT_SURFACE_T = 70.0


@dataclass
class _Seg:
    top: float
    bottom: float
    area: float  # ft2 of annulus


@dataclass
class _Point:
    md: float
    tvd: float
    p_allow: float  # psia
    label: str
    primary: bool  # gets an exact "gas top here" position


@dataclass
class Bubble:
    s_b: float  # MD of the gas bottom
    s_t: float  # MD of the gas top
    p_b: float
    p_t: float
    volume_ft3: float
    nodes: list[tuple[float, float]] = field(default_factory=list)  # (md, p) from the top down

    def p_at(self, md: float) -> float:
        mds = [n[0] for n in self.nodes]
        i = bisect.bisect_left(mds, md)
        if i <= 0:
            return self.nodes[0][1]
        if i >= len(self.nodes):
            return self.nodes[-1][1]
        (a, pa), (b, pb) = self.nodes[i - 1], self.nodes[i]
        return pa + (pb - pa) * (md - a) / (b - a)


class KickModel:
    """Everything fixed for one bit depth and one kick intensity."""

    def __init__(self, well, drilling, bit_md: float | None = None, intensity: float | None = None):
        self.well, self.drilling = well, drilling
        k = drilling.kick
        self.warnings: list[str] = []
        self.bit_md = float(bit_md if bit_md is not None else well.total_depth_md)
        self.intensity = float(k.intensity if intensity is None else intensity)
        self.gas = DryGasPVT(k.gas_sg)
        self.ms = mud_state(drilling, well)
        self.p_surf = drilling.trip.surface_pressure
        geom = surge.build_geometry(well, drilling, self.bit_md)
        self.warnings += geom.warnings
        self.segs = []
        for iv in geom.intervals:
            a_hole = math.pi / 4.0 * (iv.d_hole / 12.0) ** 2
            a_pipe = math.pi / 4.0 * ((1.0 - iv.tj_frac) * (iv.od / 12.0) ** 2 + iv.tj_frac * (iv.tj_od / 12.0) ** 2)
            self.segs.append(_Seg(iv.top, iv.bottom, a_hole - a_pipe))
        self._seg_bottoms = [s.bottom for s in self.segs]
        self.tvd_bit = well.md_to_tvd(self.bit_md)
        self._tvd_cache: dict[float, float] = {}
        if drilling.temperature is None:
            self.warnings.append(f"no drilling.temperature: the gas is taken at {DEFAULT_SURFACE_T:g} degF at surface "
                                 f"plus {DEFAULT_GRADIENT * 100:g} degF/100 ft TVD (typical gradient, MEMORY)")
        self.p_static_bh = self.ms.static_pressure(self.tvd_bit, self.p_surf)
        self.p_bh = self.p_static_bh + self.intensity * PSI_PER_PPG_FT * self.tvd_bit
        self.points = self._points()

    # --- profile pieces --------------------------------------------------------------------------
    def tvd(self, md: float) -> float:
        v = self._tvd_cache.get(md)
        if v is None:
            v = self._tvd_cache[md] = self.well.md_to_tvd(md)
        return v

    def temperature(self, tvd: float) -> float:
        if self.drilling.temperature is None:
            return DEFAULT_SURFACE_T + DEFAULT_GRADIENT * tvd
        return self.ms.temperature(tvd)

    def mud(self, p0: float, z0: float, z1: float) -> float:
        """psia at TVD z1 in a static mud column that has p0 at TVD z0 (either direction)."""
        if self.ms.mode == "constant":
            return p0 + self.ms.rho_ref * (z1 - z0) * MUD_PSI_FT_PER_LBM_FT3
        n = max(1, math.ceil(abs(z1 - z0) / MUD_STEP))
        h = (z1 - z0) / n
        p, z = p0, z0

        def f(zz, pp):
            return self.ms.density(pp, self.temperature(zz)) * MUD_PSI_FT_PER_LBM_FT3

        for _ in range(n):
            k1 = f(z, p)
            k2 = f(z + h / 2, p + h * k1 / 2)
            k3 = f(z + h / 2, p + h * k2 / 2)
            k4 = f(z + h, p + h * k3)
            p += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
            z += h
        return p

    def rho_g(self, p: float, tvd: float) -> float:
        return self.gas.gas_density(p, self.temperature(tvd))

    def _seg_at(self, md: float) -> _Seg:
        """The annulus segment just BELOW-or-at md going up (top < md <= bottom)."""
        i = bisect.bisect_left(self._seg_bottoms, md)
        i = min(i, len(self.segs) - 1)
        s = self.segs[i]
        if md <= s.top and i > 0:
            s = self.segs[i - 1]
        return s

    def _points(self) -> list[_Point]:
        well, dr = self.well, self.drilling
        shoe = well.shoe_md or 0.0
        margin = dr.kick.safety_margin
        pts = [md for md in surge.check_points(well, dr) if md <= self.bit_md + 1e-6]
        pts = sorted(set(pts) | {self.bit_md, shoe} if shoe < self.bit_md else set(pts) | {self.bit_md})
        primary = set(pts)
        # a secondary grid every 250 ft of open hole between the check points
        grid = []
        lo = shoe
        while lo + 250.0 < self.bit_md:
            lo += 250.0
            grid.append(lo)
        out = []
        frac_shoe = well.fracture_pressure_at_shoe()
        w: list[str] = []
        for md in sorted(primary | set(grid)):
            t = self.tvd(md)
            _, frac = surge._window(dr, t, w)
            p_frac = 14.696 + frac * PSI_PER_PPG_FT * t
            label = f"{md:,.0f} ft MD"
            if abs(md - shoe) < 1e-6 and frac_shoe is not None:
                p_frac = frac_shoe
                label = f"shoe {md:,.0f} ft MD (LOT/FIT)"
            elif abs(md - shoe) < 1e-6:
                label = f"shoe {md:,.0f} ft MD"
            out.append(_Point(md, t, p_frac - margin * PSI_PER_PPG_FT * t, label, md in primary))
        for m in w:
            if m not in self.warnings:
                self.warnings.append(m)
        if dr.kick.surface_rating is not None:
            out.insert(0, _Point(0.0, 0.0, self.p_surf + dr.kick.surface_rating,
                                 f"surface (rated {dr.kick.surface_rating:,.0f} psi)", True))
        return out

    # --- the gas bubble --------------------------------------------------------------------------
    def p_below(self, s_b: float) -> float:
        """Pressure at MD s_b with only mud between it and the bit (the mud below the gas)."""
        return self.mud(self.p_bh, self.tvd_bit, self.tvd(s_b))

    def bubble(self, s_b: float, m: float) -> Bubble | None:
        """Gas of mass m (lbm) with its bottom at MD s_b. None when it would reach surface."""
        p = self.p_below(s_b)
        s = s_b
        mass = vol = 0.0
        nodes = [(s, p)]
        while True:
            if s <= 1e-9:
                return None
            seg = self._seg_at(s)
            s_next = max(seg.top, s - DS_MAX, 0.0)
            z1 = self.tvd(s)
            z2 = self.tvd(s_next)
            zm = self.tvd(0.5 * (s + s_next))
            pm = p - self.rho_g(p, z1) * (z1 - zm) / 144.0
            rm = self.rho_g(pm, zm)
            dm = seg.area * rm * (s - s_next)
            if mass + dm >= m:
                ds = (m - mass) / (seg.area * rm)
                for _ in range(2):  # re-centre the midpoint on the partial step
                    s_end = s - ds
                    zm = self.tvd(0.5 * (s + s_end))
                    pm = p - self.rho_g(p, z1) * (z1 - zm) / 144.0
                    rm = self.rho_g(pm, zm)
                    ds = (m - mass) / (seg.area * rm)
                s_end = s - ds
                p_end = p - rm * (z1 - self.tvd(s_end)) / 144.0
                vol += seg.area * ds
                nodes.append((s_end, p_end))
                nodes.reverse()
                return Bubble(s_b, s_end, nodes[-1][1], p_end, vol, nodes)
            mass += dm
            vol += seg.area * (s - s_next)
            p = p - rm * (z1 - z2) / 144.0
            s = s_next
            nodes.append((s, p))

    def pressures(self, b: Bubble | None) -> list[float]:
        """Pressure at every check point for the bubble b (None: no gas)."""
        out = []
        for pt in self.points:
            if b is None or pt.md >= b.s_b:
                out.append(self.mud(self.p_bh, self.tvd_bit, pt.tvd))
            elif pt.md > b.s_t:
                out.append(b.p_at(pt.md))
            else:
                out.append(self.mud(b.p_t, self.tvd(b.s_t), pt.tvd))
        return out

    # --- positions -------------------------------------------------------------------------------
    def _top_at(self, target: float, m: float) -> Bubble | None:
        """The bubble whose top is at MD ``target`` (Brent on its bottom MD)."""
        b_bit = self.bubble(self.bit_md, m)
        if b_bit is None or b_bit.s_t <= target:
            return None  # already above the target at shut-in

        def g(sb):
            b = self.bubble(sb, m)
            return (b.s_t if b is not None else -1e9) - target

        lo = target  # a bubble with its bottom at the target has its top above it
        sb = brent(g, lo, self.bit_md, xtol=0.01, rtol=1e-12, maxiter=60)
        return self.bubble(sb, m)

    def positions(self, m: float, shut_in_only: bool = False) -> list[tuple[str, Bubble]]:
        b0 = self.bubble(self.bit_md, m)
        if b0 is None:
            return [("reaches surface", None)]  # type: ignore[list-item]
        out = [("shut in", b0)]
        if shut_in_only:
            return out
        top_open = min(p.md for p in self.points if p.md > 0.0)
        targets = [p.md for p in self.points if p.primary] + [s.top for s in self.segs if top_open < s.top < self.bit_md]
        for t in sorted(set(targets)):
            b = self._top_at(t, m)
            if b is not None:
                out.append(("gas at surface" if t == 0.0 else f"gas top at {t:,.0f} ft MD", b))
        bottoms = {s.top for s in self.segs if top_open < s.top < self.bit_md}
        bottoms |= {self.bit_md - (self.bit_md - top_open) * i / N_SWEEP for i in range(1, N_SWEEP)}
        for sb in sorted(bottoms):
            b = self.bubble(sb, m)
            if b is not None:
                out.append((f"gas bottom at {sb:,.0f} ft MD", b))
        return out

    def check(self, m: float, shut_in_only: bool = False) -> dict[str, Any]:
        """Worst excess (psi over the limit) over every position and point for kick mass m."""
        worst = {"excess": -math.inf}
        for name, b in self.positions(m, shut_in_only):
            if b is None:
                return {"excess": math.inf, "position": name, "point": None, "bubble": None}
            for pt, p in zip(self.points, self.pressures(b)):
                ex = p - pt.p_allow
                if ex > worst["excess"]:
                    worst = {"excess": ex, "position": name, "point": pt.label, "point_md": pt.md, "p": p,
                             "p_allow": pt.p_allow, "bubble": b}
        return worst

    # --- the search ------------------------------------------------------------------------------
    def max_mass(self, shut_in_only: bool = False) -> dict[str, Any]:
        zero = max(p - pt.p_allow for pt, p in zip(self.points, self.pressures(None)))
        if zero > 0.0:
            return {"mass": 0.0, "mass_fail": 0.0, "zero_fails": True, "evaluations": 0}
        # first guess: 10 bbl at bottom conditions, doubled until it fails
        m_hi = 10.0 * FT3_PER_BBL * self.rho_g(self.p_bh, self.tvd_bit)
        m_lo, n = 0.0, 0
        while True:
            n += 1
            if self.check(m_hi, shut_in_only)["excess"] > 0.0:
                break
            m_lo, m_hi = m_hi, 2.0 * m_hi
            if n > 40:
                raise RuntimeError("kick tolerance search did not find a failing kick")
        while m_hi - m_lo > REL_TOL * max(m_lo, 1e-9) and n < 200:
            n += 1
            mid = 0.5 * (m_lo + m_hi) if m_lo > 0 else m_hi / 4.0
            if self.check(mid, shut_in_only)["excess"] > 0.0:
                m_hi = mid
            else:
                m_lo = mid
        return {"mass": m_lo, "mass_fail": m_hi, "zero_fails": False, "evaluations": n}

    def max_intensity(self) -> float:
        """Largest kick intensity (ppg) at which a vanishing kick still keeps every point inside its
        limit: the shut-in pressure of the mud column alone (bisection to 1e-4 ppg)."""
        def ok(ki):
            p_bh = self.p_static_bh + ki * PSI_PER_PPG_FT * self.tvd_bit
            return all(self.mud(p_bh, self.tvd_bit, pt.tvd) <= pt.p_allow for pt in self.points)

        if not ok(0.0):
            return 0.0
        lo, hi = 0.0, 1.0
        while ok(hi):
            lo, hi = hi, hi * 2.0
            if hi > 64:
                return math.inf
        while hi - lo > 1e-4:
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if ok(mid) else (lo, mid)
        return lo


def _common_warnings(drilling) -> list[str]:
    k = drilling.kick
    w = []
    for name, unit in (("intensity", "ppg"), ("gas_sg", ""), ("safety_margin", "ppg")):
        if name not in k.model_fields_set:
            w.append(f"kick.{name} defaulted to {getattr(k, name):g}{(' ' + unit) if unit else ''}")
    if k.surface_rating is None:
        w.append("kick.surface_rating not given: the surface (BOP, wellhead, choke) pressure is not checked")
    pvt = drilling.mud.pvt
    if pvt is not None and pvt.mode == "compositional" and pvt.oil_fraction > 0.0:
        w.append("oil-based mud: gas dissolves in the base oil and stays dissolved until near surface; the free-gas "
                 "single bubble here overstates the shut-in pit gain response and is not a model of an OBM kick")
    w.append("single gas bubble, mass conserved, no gas dissolving in the mud; annular friction while circulating "
             "left out (overstates the open-hole pressures: conservative); gas at the static formation temperature")
    return w


def kick_tolerance(well, drilling, bit_md: float | None = None, intensity: float | None = None,
                   *, shut_in: bool = True) -> dict[str, Any]:
    """Kick tolerance at one bit depth: the largest pit gain (bbl at shut-in) the open hole can take.
    ``shut_in`` also reports the shut-in-only limit (the gas never moved), for the governing case."""
    km = KickModel(well, drilling, bit_md, intensity)
    warns = km.warnings + _common_warnings(drilling)
    res = km.max_mass()
    base = {"bit_md": km.bit_md, "bit_tvd": km.tvd_bit, "intensity_ppg": km.intensity, "p_bh_psia": km.p_bh,
            "p_static_bh_psia": km.p_static_bh, "sidpp_psi": km.p_bh - km.p_static_bh,
            "max_intensity_ppg": km.max_intensity(), "warnings": warns, "gas_sg": drilling.kick.gas_sg,
            "points": [{"md": p.md, "tvd": p.tvd, "p_allow_psia": p.p_allow, "label": p.label} for p in km.points]}
    shoe = well.shoe_md
    if shoe is not None and shoe < km.bit_md:
        pt = next(p for p in km.points if abs(p.md - shoe) < 1e-6)
        base["maasp_psi"] = pt.p_allow - km.mud(km.p_surf, 0.0, pt.tvd)
    if res["zero_fails"]:
        return {**base, "volume_bbl": 0.0, "mass_lbm": 0.0, "governing": "the shut-in mud column alone",
                "phase": "shut in", "zero_fails": True, "sicp_psi": None}
    m = res["mass"]
    # no open-hole (or surface) limit before the shut-in gas column reaches surface: the bracket's failing
    # side is the annulus filling up, not a pressure limit
    unlimited = km.check(res["mass_fail"])["position"] == "reaches surface"
    b0 = km.bubble(km.bit_md, m)
    bf = km.bubble(km.bit_md, res["mass_fail"])
    w = km.check(m)
    sicp = km.mud(b0.p_t, km.tvd(b0.s_t), 0.0) - km.p_surf
    out = {**base, "volume_bbl": b0.volume_ft3 / FT3_PER_BBL,
           "volume_fail_bbl": (bf.volume_ft3 / FT3_PER_BBL) if bf is not None else math.inf,
           "mass_lbm": m, "scf": m / lbm_per_scf(drilling.kick.gas_sg), "zero_fails": False,
           "gas_height_ft": b0.s_b - b0.s_t, "gas_top_md_shut_in": b0.s_t, "sicp_psi": sicp,
           "governing": w["point"], "governing_md": w.get("point_md"), "phase": w["position"],
           "excess_psi": w["excess"], "evaluations": res["evaluations"], "unlimited": unlimited}
    if unlimited:
        out["governing"] = "none: the gas fills the annulus to surface first"
        warns.append(f"no open-hole limit is reached even with the annulus full of gas to surface "
                     f"({out['volume_bbl']:,.0f} bbl at shut-in): the gas column keeps every open-hole point below "
                     "fracture. The limit is then the surface equipment"
                     + ("" if drilling.kick.surface_rating is not None else
                        " (set kick.surface_rating to check it)"))
    if shut_in:
        r2 = km.max_mass(shut_in_only=True)
        b2 = km.bubble(km.bit_md, r2["mass"]) if r2["mass"] > 0 else None
        out["shut_in_volume_bbl"] = (b2.volume_ft3 / FT3_PER_BBL) if b2 is not None else 0.0
        out["circulation_governs"] = r2["mass"] > m * (1.0 + REL_TOL)
    return out


def lbm_per_scf(gas_sg: float) -> float:
    """lbm per scf of a gas of this gravity (ideal at 14.696 psia and 60 degF)."""
    return 14.696 * 28.9647 * gas_sg / (10.7316 * 519.67)


def tolerance_vs_intensity(well, drilling, intensities: list[float],
                           progress: Callable[[int, int], None] | None = None) -> list[dict[str, Any]]:
    out = []
    for i, ki in enumerate(intensities):
        r = kick_tolerance(well, drilling, intensity=ki, shut_in=False)
        out.append({"intensity_ppg": ki, "volume_bbl": r["volume_bbl"], "governing": r["governing"],
                    "phase": r["phase"], "unlimited": r.get("unlimited", False)})
        if progress:
            progress(i + 1, len(intensities))
    return out


def tolerance_vs_depth(well, drilling, depths: list[float],
                       progress: Callable[[int, int], None] | None = None) -> list[dict[str, Any]]:
    """Kick tolerance as the section is drilled: the bit (and the bottom of the hole) at each depth."""
    out = []
    for i, d in enumerate(depths):
        r = kick_tolerance(well, drilling, bit_md=d, shut_in=False)
        out.append({"bit_md": d, "bit_tvd": r["bit_tvd"], "volume_bbl": r["volume_bbl"], "governing": r["governing"],
                    "phase": r["phase"], "max_intensity_ppg": r["max_intensity_ppg"],
                    "unlimited": r.get("unlimited", False)})
        if progress:
            progress(i + 1, len(depths))
    return out
