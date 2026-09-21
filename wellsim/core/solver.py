"""``solve(case) -> Result``: the pure end-to-end blowout-rate calculation (spec 1, 5).

No global state, no UI, nothing mutated on the case. M2 scope: dry gas only. Black
oil raises NotImplementedError until M4.

Pipeline
    PVT (make_pvt) -> temperature profile -> flow-path segments -> gas IPR
    -> outflow curve pwf_vlp(q) = [exit state for q] then march down to the inflow node
    -> nodal scan + Brent -> operating point -> final profile
Every RangeWarning raised anywhere inside is collected onto the result.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Any

import wellsim
from wellsim.cases.loader import case_to_dict
from wellsim.cases.schema import Case
from wellsim.core.exit import ExitState, exit_state, gas_mass_rate
from wellsim.core.geometry import FlowSegment, exit_area, flow_path_segments
from wellsim.core.ipr.gas import GasIPR
from wellsim.core.nodal import NodalResult, find_operating_point
from wellsim.core.pvt import collect_range_warnings, make_pvt
from wellsim.core.temperature import make_temperature
from wellsim.core.vlp.correlations import single_phase_gas
from wellsim.core.vlp.march import MarchResult, march

__all__ = ["Result", "solve"]


@dataclass
class Result:
    case_name: str
    inputs: dict[str, Any]
    code_version: str
    fluid_type: str
    correlations: dict[str, Any]
    gas_rate: float  # Mscf/d at standard conditions
    oil_rate: float  # stb/d
    water_rate: float  # stb/d
    pwf: float | None  # psia
    reservoir_pressure: float
    drawdown: float | None
    flowing: bool
    exit: ExitState | None
    profile: MarchResult | None
    choke_md: list[float]  # depths of choked internal restrictions (empty if none); exit choke is in `exit`
    nodal: NodalResult
    ipr: dict[str, Any]
    warnings: list[str] = field(default_factory=list)
    range_warnings: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)  # informational, not assumptions
    elapsed_s: float = 0.0

    def as_dict(self) -> dict[str, Any]:
        return {
            "case_name": self.case_name,
            "inputs": self.inputs,
            "code_version": self.code_version,
            "fluid_type": self.fluid_type,
            "correlations": self.correlations,
            "gas_rate_mscfd": self.gas_rate,
            "oil_rate_stbd": self.oil_rate,
            "water_rate_stbd": self.water_rate,
            "pwf_psia": self.pwf,
            "reservoir_pressure_psia": self.reservoir_pressure,
            "drawdown_psi": self.drawdown,
            "flowing": self.flowing,
            "exit": self.exit.as_dict() if self.exit else None,
            "profile": self.profile.as_dict() if self.profile else None,
            "choke_md": list(self.choke_md),
            "nodal": self.nodal.as_dict(),
            "ipr": self.ipr,
            "warnings": list(self.warnings),
            "range_warnings": list(self.range_warnings),
            "notes": list(self.notes),
            "elapsed_s": self.elapsed_s,
        }


def _static_warnings(case: Case) -> list[str]:
    w: list[str] = []
    r = case.reservoir
    if case.flow_path == "annulus":
        w.append("annular flow uses the hydraulic diameter (ID - OD); known weak point (spec 4.3)")
    tm = case.temperature
    t_res = r.temperature
    t_exit = tm.exit_temperature if tm.exit_temperature is not None else t_res - tm.default_exit_loss
    if tm.exit_temperature is None:
        w.append(
            f"exit temperature defaulted to reservoir temperature minus {tm.default_exit_loss:g} degF "
            f"({t_exit:.1f} degF): the warm end of the plausible range; expansion (Joule-Thomson and "
            "kinetic) cooling is not modelled, so the rate may be understated by roughly 2 to 6%"
        )
    if t_exit > t_res:
        w.append(
            f"exit temperature {t_exit:.1f} degF exceeds reservoir temperature {t_res:.1f} degF: "
            "the flowing profile is inverted; check the inputs"
        )
    if r.time_since_start is not None:
        w.append("transient IPR (time_since_start) not implemented; pseudo-steady state used")
    if case.exit.exit_id is not None:
        w.append("exit_id restriction: Mach 1 is checked at the restriction area; no contraction loss is applied")
    if case.options.correlations.vlp not in (None, [single_phase_gas.NAME]):
        w.append(f"only {single_phase_gas.NAME!r} is available in M2; requested {case.options.correlations.vlp}")
    return w


def solve(case: Case) -> Result:
    t0 = time.perf_counter()
    if case.fluid.type != "dry_gas":
        raise NotImplementedError("black-oil blowout rate lands in M4; M2 solves dry gas only")
    opts = case.options
    num = opts.numerics
    res = case.reservoir
    p_amb = case.exit.ambient_pressure
    k_ratio = case.exit.k_override  # None: ideal-gas cp0/cv0 at local temperature
    warnings = _static_warnings(case)

    with collect_range_warnings() as range_warnings:
        pvt = make_pvt(case.fluid, opts.correlations)
        temperature = make_temperature(case)
        segments: list[FlowSegment] = flow_path_segments(case.well, case.flow_path, res.depth_md)
        a_exit = exit_area(segments, case.exit.exit_id)
        t_exit = temperature.at(0.0)

        ipr = GasIPR(
            pvt=pvt, p_res=res.pressure, t_res=res.temperature, k=res.permeability, h=res.net_pay,
            r_e=res.drainage_radius, r_w=res.wellbore_radius, skin=res.skin, h_p=res.exposed_interval,
            h_1=res.exposed_top_offset, kv_kh=res.kv_kh,
            beta=res.non_darcy_beta, beta_method=opts.correlations.non_darcy_beta, porosity=res.porosity,
        )
        notes: list[str] = []
        comp = pvt.composition
        hc = ", ".join(f"{n} {y:.3f}" for n, y in comp.fractions.items() if y > 0.0)
        if k_ratio is None:
            notes.append(
                f"heat capacity ratio: ideal-gas cp0/cv0 = {pvt.k_ratio(t_exit):.4f} at the exit "
                f"({t_exit:.1f} degF) and {pvt.k_ratio(res.temperature):.4f} at reservoir temperature, from the "
                f"gravity pseudo-composition {hc} (M = {comp.molar_mass:.3f}, HC gravity {comp.hc_gravity:.3f})"
            )
        else:
            notes.append(f"heat capacity ratio: fixed k_override = {k_ratio} (ideal-gas cp0/cv0 not used)")
        if ipr.h_pd < 1.0:
            notes.append(
                f"partial penetration: Papatzacos pseudo-skin s_pp = {ipr.s_pp:.2f} for h_pD = {ipr.h_pd:.3f} "
                f"(open {ipr.h_p:.1f} of {ipr.h:.1f} ft, top offset {ipr.h_1:.1f} ft) with kv/kh = {ipr.kv_kh:g}; "
                f"mechanical skin {res.skin:g} scaled by h/h_p to {ipr.s_mech:.2f}; total skin {ipr.s_total:.2f}"
            )
            if ipr.kv_kh_defaulted:
                warnings.append(
                    "kv_kh not given for a partially penetrating well: 0.1 assumed for the Papatzacos "
                    f"pseudo-skin (s_pp = {ipr.s_pp:.2f}); supply reservoir.kv_kh to remove this assumption"
                )
            if ipr.h_pd < 0.05:
                warnings.append(
                    f"penetration ratio h_pD = {ipr.h_pd:.3f} is below 0.05: the Papatzacos pseudo-skin "
                    f"({ipr.s_pp:.1f}) and the h_p^2 non-Darcy term dominate the inflow; the correlation is "
                    "being used at the thin end of its range, check the inputs"
                )

        def pwf_vlp(q: float, keep: bool = False):
            ex = exit_state(pvt, q, p_amb, t_exit, a_exit, k_ratio)
            w = gas_mass_rate(q, pvt.gas_sg)
            m = march(
                pvt, segments, temperature, w, ex.p, 0.0, res.depth_md,
                max_step=num.vlp_max_segment, p_tol=num.vlp_pressure_tol, k_ratio=k_ratio,
            )
            if keep:
                return ex, m
            return m.p_end if m.ok else None

        q_max = ipr.rate(p_amb)
        if q_max <= 0.0:
            nodal = NodalResult([], [], [], [], None, "no_flow", ["reservoir pressure is at or below ambient"])
        else:
            nodal = find_operating_point(
                ipr.pwf, pwf_vlp, 1e-3 * q_max, q_max, n_scan=num.nodal_scan_points, rate_tol=num.rate_tol,
                pressure_tol=num.pressure_tol,
            )
        warnings.extend(nodal.warnings)

        exit_st: ExitState | None = None
        profile: MarchResult | None = None
        pwf = None
        q = 0.0
        if nodal.operating is not None:
            q = nodal.operating.q
            exit_st, profile = pwf_vlp(q, keep=True)
            pwf = profile.p_end
            mismatch = abs(pwf - nodal.operating.pwf)
            if mismatch > num.pressure_tol:
                warnings.append(
                    f"IPR and VLP pwf differ by {mismatch:.2f} psi at the operating point "
                    f"(pressure_tol {num.pressure_tol} psi)"
                )
            if exit_st.choked:
                warnings.append(
                    f"exit is choked: exit pressure {exit_st.p:.1f} psia above ambient {p_amb:.1f} psia "
                    + (
                        f"(sonic velocity uses the fixed k_override = {k_ratio})"
                        if k_ratio is not None
                        else f"(sonic velocity uses ideal-gas cp0/cv0 = {pvt.k_ratio(t_exit):.4f} at "
                        f"{t_exit:.1f} degF; the real-gas isentropic exponent is not modelled)"
                    )
                )
            for c in profile.chokes:
                warnings.append(
                    f"flow is choked at the restriction at md {c.md:.1f} ft entering {c.conduit}: "
                    f"pressure below it reset from {c.p_before:.1f} to the sonic value {c.p_after:.1f} psia "
                    f"(Mach {c.mach_before:.2f} at the continuity pressure). The restriction, not the exit, "
                    "controls the rate; pressures above it are a continuity estimate only"
                    + (" and the exit is choked as well" if exit_st.choked else "")
                )
        else:
            # report the exit state at a token rate so the result still describes the well
            exit_st = exit_state(pvt, 0.0, p_amb, t_exit, a_exit, k_ratio)

    range_strs = [str(w) for w in range_warnings]
    correlations = {
        "vlp": single_phase_gas.NAME,
        "ipr": "gas_pseudo_pressure_pss",
        "temperature": temperature.model,
        "pvt": repr(pvt),
        "gas_z": opts.correlations.gas_z,
        "non_darcy_beta": ipr.beta_source,
        "exit": "real_gas_isentropic_mach_1",
        "heat_capacity_ratio": "k_override" if k_ratio is not None else "ideal_gas_cp0_pseudo_composition",
        "cp0_composition": pvt.composition.as_dict(),
    }
    return Result(
        case_name=case.name,
        inputs=case_to_dict(case),
        code_version=wellsim.__version__,
        fluid_type=case.fluid.type,
        correlations=correlations,
        gas_rate=q,
        oil_rate=0.0,
        water_rate=0.0,
        pwf=pwf,
        reservoir_pressure=res.pressure,
        drawdown=None if pwf is None else res.pressure - pwf,
        flowing=nodal.operating is not None,
        exit=exit_st,
        profile=profile,
        choke_md=[c.md for c in profile.chokes] if profile else [],
        nodal=nodal,
        ipr=ipr.describe(),
        warnings=warnings,
        range_warnings=range_strs,
        notes=notes,
        elapsed_s=time.perf_counter() - t0,
    )
