"""rw-1: relief-well hydraulics for the dynamic kill. One relief well.

The balance
    At a kill rate q the pumps must supply

        p_pump = p_zinj - hydrostatic(string, rho_k) + friction(string)
                 + friction(surface lines) + restriction loss

    p_zinj is the blowing well's own pressure at z_inj at the kill condition, taken from
    ``kill.z_inj_state`` (one outflow evaluation at the converged rate and the residual
    minimiser), never recomputed from a separate model of the blowing well. Everything
    else is single-phase Newtonian kill fluid through the existing Colebrook routine.

    Hydrostatic uses the exact rho_k TVD / 144, the same basis as the Blount-Soeiinah
    column in ``kill._column_pressure``, not the 0.052 rule of thumb that
    ``kill.static_hold`` uses; the two differ by 0.1% and the hand-check test prints both
    so there is no ambiguity about which one a hand calculation should match. Surface
    lines are horizontal: they carry friction and no hydrostatic.

Restriction
    Exactly one, no default (``schema.ReliefRestriction``):
    - bit nozzles, dp = rho q^2 / (12031 TFA^2), rho ppg, q gpm, TFA in^2 (MEMORY);
    - an open-ended string into the blowing wellbore, dp = K rho v^2 / (2 g_c) at the
      string ID (COMPUTED form; K is the user's).

Free fall
    p_pump rises monotonically with q (hydrostatic does not depend on rate, friction and
    the restriction both do), so there is one rate at which the balance reaches
    atmospheric. Below it the string is on vacuum: the kill fluid free-falls and the
    surface pressure does not control the rate; the pumps are filling the string, not
    pushing it. A negative pump pressure is never reported as a number to size a pump
    against: the balance value is kept as a diagnostic and the reported pump pressure is
    zero gauge with that sentence attached.

Injection temperature
    ``relief_well.temperature_bounds`` re-runs the kill search twice, with the kill fluid
    entering at the surface temperature and at the geothermal temperature at z_inj
    (``KillFluid.t_inject``), and reports both kill rates and the difference. The two
    bracket the real injection temperature, which needs wellbore heat transfer along the
    relief-well string to pin down (Hasan-Kabir, docs/TODO-M4.md).

Deferred: two or more relief wells (shared manifold, split rate, sequential
intersection); the kill search injects one mass rate at one z_inj. Mud rheology: the kill
fluid is Newtonian here as everywhere else in the kill path.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

from wellsim.core.exit import G_C
from wellsim.core.friction import darcy_friction_factor, reynolds_number
from wellsim.core.kill import LBM_PER_FT3_PER_PPG, PSI_PER_PPG_FT, KillFluid
from wellsim.core.numerics import brent

if TYPE_CHECKING:
    from wellsim.cases.schema import Case, ReliefWell

__all__ = [
    "Leg", "PumpPoint", "bit_nozzle_loss", "intersection_loss", "pump_pressure",
    "free_fall_rate", "pump_schedule", "relief_well_analysis",
    "GAL_PER_BBL", "BIT_LOSS_CONSTANT", "HHP_CONSTANT", "DEFAULT_SURFACE_T_DEGF",
]

GAL_PER_BBL = 42.0
_FT3_PER_BBL = 5.614583
BIT_LOSS_CONSTANT = 12031.0  # dp = rho q^2 / (12031 TFA^2), rho ppg, q gpm, TFA in^2 (MEMORY)
HHP_CONSTANT = 1714.0  # HHP = p psi x q gpm / 1714
DEFAULT_SURFACE_T_DEGF = 60.0
P_ATM_PSIA = 14.7  # the pump side discharges to atmosphere; the free-fall threshold


def _area_ft2(d_in: float) -> float:
    return math.pi * 0.25 * (d_in / 12.0) ** 2


@dataclass
class Leg:
    """One friction leg of the injection path, for the report and the hand check."""
    name: str
    length_ft: float
    tvd_ft: float  # vertical drop over the leg; 0 for surface lines
    id_in: float
    v_ft_s: float
    re: float
    f: float
    dp_friction_psi: float
    dp_hydrostatic_psi: float

    def as_dict(self) -> dict[str, Any]:
        return {"name": self.name, "length_ft": self.length_ft, "tvd_ft": self.tvd_ft,
                "id_in": self.id_in, "v_ft_s": self.v_ft_s, "re": self.re, "f": self.f,
                "dp_friction_psi": self.dp_friction_psi, "dp_hydrostatic_psi": self.dp_hydrostatic_psi}


@dataclass
class PumpPoint:
    """The pump balance at one rate."""
    q_bpm: float
    q_gpm: float
    p_zinj_psia: float
    dp_hydrostatic_psi: float  # what the column gives back, positive
    dp_friction_string_psi: float
    dp_friction_surface_psi: float
    dp_restriction_psi: float
    restriction_kind: str
    p_pump_balance_psia: float  # the raw balance, which may be below atmospheric
    p_pump_psig: float  # reported: zero on vacuum, never negative
    hhp: float
    on_vacuum: bool
    legs: list[Leg] = field(default_factory=list)
    limits: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)

    @property
    def p_pump_psia(self) -> float:
        return self.p_pump_psig + P_ATM_PSIA

    @property
    def over_any_limit(self) -> bool:
        return any(v is True for v in self.limits.values())

    def as_dict(self) -> dict[str, Any]:
        return {
            "q_bpm": self.q_bpm, "q_gpm": self.q_gpm, "p_zinj_psia": self.p_zinj_psia,
            "dp_hydrostatic_psi": self.dp_hydrostatic_psi,
            "dp_friction_string_psi": self.dp_friction_string_psi,
            "dp_friction_surface_psi": self.dp_friction_surface_psi,
            "dp_restriction_psi": self.dp_restriction_psi, "restriction_kind": self.restriction_kind,
            "p_pump_balance_psia": self.p_pump_balance_psia, "p_pump_psig": self.p_pump_psig,
            "p_pump_psia": self.p_pump_psia, "hhp": self.hhp, "on_vacuum": self.on_vacuum,
            "legs": [leg.as_dict() for leg in self.legs], "limits": dict(self.limits),
            "warnings": list(self.warnings),
        }


# --- the two restriction forms --------------------------------------------------------------------


def bit_nozzle_loss(rho_ppg: float, q_gpm: float, tfa_in2: float) -> float:
    """Bit-nozzle pressure drop, psi: dp = rho q^2 / (12031 TFA^2).

    rho ppg, q gpm, TFA in^2. MEMORY: the standard oilfield form (the constant absorbs a
    nozzle discharge coefficient near 0.95); no primary source consulted in-session.
    """
    return rho_ppg * q_gpm * q_gpm / (BIT_LOSS_CONSTANT * tfa_in2 * tfa_in2)


def intersection_loss(k: float, rho_lbm_ft3: float, v_ft_s: float) -> float:
    """Loss at an open-ended string discharging into the blowing wellbore, psi:
    dp = K rho v^2 / (2 g_c) / 144, with v at the string ID. COMPUTED form; K is the
    user's number."""
    return k * rho_lbm_ft3 * v_ft_s * v_ft_s / (2.0 * G_C) / 144.0


# --- the balance ------------------------------------------------------------------------------------


def _legs(rw: "ReliefWell", kill: KillFluid, q_bpm: float) -> tuple[list[Leg], float, float, float]:
    """(legs, string friction psi, surface friction psi, hydrostatic psi)."""
    q_ft3_s = q_bpm * _FT3_PER_BBL / 60.0
    legs: list[Leg] = []
    fric_string = fric_surface = hydrostatic = 0.0
    for i, line in enumerate(rw.surface_lines):
        d_ft = line.id / 12.0
        area = _area_ft2(line.id)
        v = q_ft3_s / area
        re = reynolds_number(kill.rho, v, d_ft, kill.mu) if v > 0.0 else 0.0
        f = darcy_friction_factor(re, line.roughness / line.id) if re > 0.0 else 0.0
        dp = f * kill.rho * v * v / (2.0 * G_C * d_ft) / 144.0 * line.length
        fric_surface += dp
        legs.append(Leg(f"surface line {i + 1}", line.length, 0.0, line.id, v, re, f, dp, 0.0))
    prev_md = prev_tvd = 0.0
    for i, sec in enumerate(rw.string):
        length = sec.md - prev_md
        drop = sec.tvd - prev_tvd
        d_ft = sec.id / 12.0
        area = _area_ft2(sec.id)
        v = q_ft3_s / area
        re = reynolds_number(kill.rho, v, d_ft, kill.mu) if v > 0.0 else 0.0
        f = darcy_friction_factor(re, sec.roughness / sec.id) if re > 0.0 else 0.0
        dp = f * kill.rho * v * v / (2.0 * G_C * d_ft) / 144.0 * length
        dp_hyd = kill.rho * drop / 144.0
        fric_string += dp
        hydrostatic += dp_hyd
        legs.append(Leg(f"string {i + 1}", length, drop, sec.id, v, re, f, dp, dp_hyd))
        prev_md, prev_tvd = sec.md, sec.tvd
    return legs, fric_string, fric_surface, hydrostatic


def pump_pressure(rw: "ReliefWell", kill: KillFluid, q_bpm: float, p_zinj: float) -> PumpPoint:
    """The pump balance at ``q_bpm`` bbl/min with the blowing well at ``p_zinj`` psia at
    z_inj. Pure: nothing here touches the blowing-well model."""
    q_gpm = q_bpm * GAL_PER_BBL
    legs, fric_string, fric_surface, hydrostatic = _legs(rw, kill, q_bpm)
    r = rw.restriction
    if r.bit_tfa is not None:
        dp_restriction = bit_nozzle_loss(kill.rho_ppg, q_gpm, r.bit_tfa)
    else:
        d_in = rw.string[-1].id
        v = (q_bpm * _FT3_PER_BBL / 60.0) / _area_ft2(d_in)
        dp_restriction = intersection_loss(r.intersection_k, kill.rho, v)
    balance = p_zinj - hydrostatic + fric_string + fric_surface + dp_restriction
    on_vacuum = balance < P_ATM_PSIA
    p_psig = 0.0 if on_vacuum else balance - P_ATM_PSIA
    hhp = p_psig * q_gpm / HHP_CONSTANT
    warnings: list[str] = []
    if on_vacuum:
        warnings.append(
            f"string on vacuum: kill fluid free-falls; surface pressure does not control rate "
            f"(the balance at {q_bpm:.3f} bbl/min is {balance:.1f} psia, below atmospheric "
            f"{P_ATM_PSIA:g} psia, because the {hydrostatic:,.0f} psi kill column outruns the "
            f"{fric_string + fric_surface + dp_restriction:,.0f} psi of friction and restriction)"
        )
    limits: dict[str, Any] = {}
    if rw.pumps.max_pressure is not None:
        limits["over_pump_pressure"] = p_psig > rw.pumps.max_pressure
        limits["pump_pressure_limit_psi"] = rw.pumps.max_pressure
    if rw.pumps.total_hhp is not None:
        limits["over_hhp"] = hhp > rw.pumps.total_hhp
        limits["hhp_limit"] = rw.pumps.total_hhp
    if rw.ratings.surface_iron is not None:
        limits["over_surface_iron"] = p_psig > rw.ratings.surface_iron
        limits["surface_iron_psi"] = rw.ratings.surface_iron
    if rw.ratings.string_burst is not None:
        limits["over_string_burst"] = p_psig > rw.ratings.string_burst
        limits["string_burst_psi"] = rw.ratings.string_burst
    return PumpPoint(
        q_bpm=q_bpm, q_gpm=q_gpm, p_zinj_psia=p_zinj, dp_hydrostatic_psi=hydrostatic,
        dp_friction_string_psi=fric_string, dp_friction_surface_psi=fric_surface,
        dp_restriction_psi=dp_restriction, restriction_kind=r.kind,
        p_pump_balance_psia=balance, p_pump_psig=p_psig, hhp=hhp, on_vacuum=on_vacuum,
        legs=legs, limits=limits, warnings=warnings,
    )


def free_fall_rate(rw: "ReliefWell", kill: KillFluid, p_zinj: float, *,
                   q_hi: float = 1000.0, xtol: float = 1e-6) -> float | None:
    """The rate at which the balance reaches atmospheric: below it the string is on
    vacuum, above it the pumps control. None when the string is never on vacuum (the
    balance is already at or above atmospheric at zero rate), and None when no rate up to
    ``q_hi`` bbl/min gets there.

    p_pump rises monotonically with q, so Brent on p_pump(q) - 14.7 has one root.
    """
    def f(q: float) -> float:
        return pump_pressure(rw, kill, q, p_zinj).p_pump_balance_psia - P_ATM_PSIA

    f0 = f(0.0)
    if f0 >= 0.0:
        return None  # never on vacuum: the column alone does not reach atmospheric
    a, fa = 0.0, f0
    b = 1.0
    fb = f(b)
    while fb < 0.0:
        a, fa = b, fb
        b *= 2.0
        if b > q_hi:
            return None
        fb = f(b)
    return brent(f, a, b, fa=fa, fb=fb, xtol=xtol, rtol=0.0)


def pump_schedule(rw: "ReliefWell", kill: KillFluid, q_k_min: float, p_zinj: float,
                  *, steps: int = 10, top_factor: float = 1.5) -> list[PumpPoint]:
    """p_pump and HHP from q_k_min to ``top_factor`` q_k_min in ``steps`` rows.

    p_zinj is held at its kill-condition value across the schedule: above q_k_min the well
    is already dead and the blowing-well state that set p_zinj no longer applies, so the
    rows above the first are the hydraulics of pumping into a dead well at that pressure,
    not a re-solved kill. The report says so.
    """
    if steps < 2:
        raise ValueError("pump_schedule needs at least two steps")
    lo, hi = q_k_min, top_factor * q_k_min
    return [pump_pressure(rw, kill, lo + (hi - lo) * i / (steps - 1), p_zinj) for i in range(steps)]


# --- the analysis attached to a kill result ------------------------------------------------------


def relief_well_analysis(case: "Case", kill: KillFluid, q_k_min: float | None,
                         z_inj_state: dict[str, Any] | None) -> dict[str, Any]:
    """Pump pressure, HHP, free-fall check and the pump schedule at the kill condition."""
    rw = case.relief_well
    warnings: list[str] = []
    notes: list[str] = []
    out: dict[str, Any] = {
        "rho_k_ppg": kill.rho_ppg,
        "restriction": rw.restriction.kind,
        "surface_line_count": len(rw.surface_lines),
        "string_sections": len(rw.string),
        "string_bottom_md_ft": rw.bottom_md,
        "string_bottom_tvd_ft": rw.bottom_tvd,
        "warnings": warnings,
        "notes": notes,
    }
    if q_k_min is None or z_inj_state is None:
        warnings.append(
            "no kill rate or no evaluable state at z_inj: the pump balance needs the blowing well's "
            "pressure at z_inj at the kill condition, so no pump pressure is reported"
        )
        return out
    p_zinj = z_inj_state["p_psia"]
    at_kill = pump_pressure(rw, kill, q_k_min, p_zinj)
    out["p_zinj_psia"] = p_zinj
    out["t_zinj_degf"] = z_inj_state["t_degf"]
    out["z_inj_basis"] = z_inj_state["basis"]
    out["at_kill"] = at_kill.as_dict()
    warnings.extend(at_kill.warnings)
    q_ff = free_fall_rate(rw, kill, p_zinj)
    out["free_fall"] = {"on_vacuum_at_kill_rate": at_kill.on_vacuum, "q_free_fall_bpm": q_ff}
    if q_ff is not None:
        notes.append(
            f"free-fall rate {q_ff:.4f} bbl/min: the balance reaches atmospheric there, so below it the "
            f"string is on vacuum and above it the pumps control"
        )
    elif at_kill.on_vacuum:
        warnings.append("on vacuum at the kill rate and no rate up to 1,000 bbl/min brings the balance "
                        "back to atmospheric")
    else:
        notes.append("never on vacuum: the balance is at or above atmospheric even at zero rate")
    out["schedule"] = [p.as_dict() for p in
                       pump_schedule(rw, kill, q_k_min, p_zinj, steps=rw.schedule_steps)]
    notes.append(
        f"pump schedule from {q_k_min:.3f} to {1.5 * q_k_min:.3f} bbl/min in {rw.schedule_steps} rows at a "
        f"fixed p_zinj {p_zinj:,.1f} psia: above the kill rate the well is already dead, so the rows are the "
        "hydraulics of pumping into a well held at that pressure, not a re-solved kill"
    )
    for name, flag in (("pump pressure", "over_pump_pressure"), ("hydraulic horsepower", "over_hhp"),
                       ("surface iron rating", "over_surface_iron"), ("string burst rating", "over_string_burst")):
        if at_kill.limits.get(flag):
            warnings.append(f"{name} exceeded at the kill rate")
    over_rows = [i for i, p in enumerate(out["schedule"]) if any(v is True for v in p["limits"].values())]
    if over_rows and not at_kill.over_any_limit:
        warnings.append(
            f"the kill rate is inside every limit but {len(over_rows)} of {len(out['schedule'])} schedule "
            f"rows are not: the first breach is at {out['schedule'][over_rows[0]]['q_bpm']:.3f} bbl/min"
        )
    if rw.ratings.string_burst is not None:
        notes.append(
            "string burst is checked against the surface pressure only: the deepest joint's differential "
            "needs the external pressure profile on the relief well, which is not modelled"
        )
    if not rw.surface_lines:
        notes.append("no surface lines given: the pumps are taken to be at the wellhead")
    hyd_thumb = PSI_PER_PPG_FT * kill.rho_ppg * rw.bottom_tvd
    notes.append(
        f"hydrostatic {at_kill.dp_hydrostatic_psi:,.1f} psi on the exact rho TVD / 144 basis (the "
        f"Blount-Soeiinah column's basis); the 0.052 rule of thumb gives {hyd_thumb:,.1f} psi, "
        f"{abs(hyd_thumb - at_kill.dp_hydrostatic_psi) / at_kill.dp_hydrostatic_psi:.2%} different"
        if at_kill.dp_hydrostatic_psi > 0.0 else
        "zero-length string: no hydrostatic and no friction, so the balance is p_zinj plus the restriction loss"
    )
    return out
