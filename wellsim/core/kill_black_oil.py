"""Dynamic kill of a black-oil well (M4-4).

The kill search, its proving check, the Blount-Soeiinah rate, the static hold, the
relief-well hydraulics and the shoe report are the M3-4 / ks-2 / rw-1 code in ``kill.py``,
unchanged. What differs for an oil well is only the formation stream: its rate follows the
oil IPR (PI above p_b, Vogel below), the water and gas follow the oil, and the stream
splits into gas, oil and water along the well (``vlp/black_oil_stream.py``). This module
supplies that through an adapter on the IPR (``OilKillIPR``) that ``kill.py`` dispatches on.

Above z_inj the liquid is oil + water + kill fluid, each tracked: the kill fluid is a
``KillComponent`` of the stream with its own mass, density, heat capacity and enthalpy
(owner decision M4-4: "liquid on a kill = oil + water + kill fluid, each tracked"); it shares
the liquid transport viscosity by mass weighting, as M3-4 does. Below z_inj the formation
stream alone. The junction closes exactly as ``kill.outflow_with_kill`` does: one march from
a guess, a temperature-only iteration of the mixing balance at the arrival pressure, one
final march, the residual reported.
"""

from __future__ import annotations

import math
from typing import Any

from wellsim.core import kill as K
from wellsim.core.geometry import flow_path_segments
from wellsim.core.pvt.real_gas_thermo import J_FT_LBF_PER_BTU as J
from wellsim.core.solver_black_oil import build_oil_ipr, make_stream_factory
from wellsim.core.vlp import two_phase as tp
from wellsim.core.vlp.black_oil_stream import KillComponent, march_leg_bo, outflow_profile_bo

__all__ = ["OilKillIPR", "outflow_with_kill_bo", "kill_analysis_bo"]


def _kill_component(kill: K.KillFluid, w_k: float) -> KillComponent:
    return KillComponent(w_k, kill.rho, kill.mu, kill.cp, kill.sigma, kill.c)


def outflow_with_kill_bo(case, bo, stream, kill: K.KillFluid, w_k: float, md_inj: float,
                         p_inj_guess: float | None = None) -> tp.Outflow:
    """Black-oil outflow with w_k (lbm/s) of kill fluid injected at md_inj; w_k = 0 is
    exactly ``outflow_profile_bo``."""
    if w_k <= 0.0:
        return outflow_profile_bo(case, bo, stream)
    res = case.reservoir
    gas = bo.gas
    md_res = float(res.depth_md)
    tvd_res = case.well.md_to_tvd(md_res)
    tvd_inj = case.well.md_to_tvd(md_inj)
    mix = stream.with_kill(_kill_component(kill, w_k))
    w_f = stream.w_total
    w_total = mix.w_total
    h_form = stream.h_static(gas, res.pressure, res.temperature) - tvd_res / J

    def h_above_of(p, t):
        h_k = kill.h(p, t if kill.t_inject is None else kill.t_inject) - tvd_inj / J
        return (w_f * h_form + w_k * h_k) / w_total

    def leg1_march(h_above):
        return outflow_profile_bo(case, bo, mix, h_total=h_above, md_end=md_inj)

    p_inj = res.pressure if p_inj_guess is None else p_inj_guess
    t_inj = res.temperature
    leg1 = leg1_march(h_above_of(p_inj, t_inj))
    if leg1.profile is None or not leg1.profile.ok:
        leg1.w_kill = w_k
        return leg1
    p_inj, t_inj = leg1.profile.p_end, leg1.profile.t_end
    segments = flow_path_segments(case.well, case.flow_path, md_res)
    seg_inj = next((s for s in segments if s.top_md - 1e-9 <= md_inj <= s.bottom_md + 1e-9), segments[-1])
    geom_inj = tp.geometry_of(seg_inj)
    w_g_tag = mix.wc_gas
    w_l_tag = mix.wc_oil + mix.wc_water + mix.wc_kill
    h_above = h_above_of(p_inj, t_inj)
    for _ in range(50):
        t_new = tp.temperature_from_total_enthalpy_mix(gas, mix, p_inj, w_g_tag, w_l_tag, geom_inj,
                                                        h_above + tvd_inj / J, t_inj)
        h_new = h_above_of(p_inj, t_new)
        converged = abs(t_new - t_inj) < 1e-6
        t_inj, h_above = t_new, h_new
        if converged:
            break
    leg1 = leg1_march(h_above)
    if leg1.profile is None or not leg1.profile.ok:
        leg1.w_kill = w_k
        return leg1
    p_inj = leg1.profile.p_end
    leg1.junction_residual_degf = leg1.profile.t_end - t_inj
    t_inj = leg1.profile.t_end
    out = leg1
    out.w_kill = w_k
    out.md_inj = md_inj
    out.p_inj, out.t_inj = p_inj, t_inj
    if md_inj < md_res - 1e-6:
        leg2 = march_leg_bo(case, bo, stream, p_inj, t_inj, md_inj, md_res)
        out.profile = K._concat_profiles(leg1.profile, leg2)
    return out


class OilKillIPR:
    """The oil IPR plus what ``kill.py`` needs to run its search on an oil well."""

    black_oil = True

    def __init__(self, case, bo):
        self.ipr = build_oil_ipr(case, bo)
        self.stream_of, self.stream_warnings, self.rsw_in = make_stream_factory(case, bo)
        res = case.reservoir
        sp0 = self.stream_of(1.0).split(res.pressure, res.temperature)
        self.rho_l_static = sp0.rho_l
        self.p_static_liquid = case.exit.ambient_pressure + sp0.rho_l * case.well.md_to_tvd(res.depth_md) / 144.0

    def rate(self, pwf: float) -> float:
        return self.ipr.rate(pwf)

    def kill_outflow(self, case, bo, pwf: float, kill, w_k: float, md_inj: float):
        q_o = self.ipr.rate(pwf)
        if q_o <= 0.0:
            return None
        return outflow_with_kill_bo(case, bo, self.stream_of(q_o), kill, w_k, md_inj,
                                    p_inj_guess=pwf if md_inj >= case.reservoir.depth_md - 1e-6 else None)

    def kill_outflow_pwf(self, case, bo, pwf: float, kill, w_k: float, md_inj: float, counter=None,
                         outflows: dict | None = None) -> float:
        """Sandface pressure the outflow needs at this pwf's oil rate with w_k injected; the
        q -> 0+ static column of the reservoir liquid when nothing flows (as the M3 path)."""
        if self.ipr.rate(pwf) <= 0.0 and w_k <= 0.0:
            return self.p_static_liquid
        if counter is not None:
            counter[0] += 1
        if self.ipr.rate(pwf) <= 0.0:
            # only kill fluid moves: the single-phase kill column above z_inj (hydrostatic and
            # friction, the Blount-Soeiinah column) over the static reservoir liquid below it
            q_bpm = w_k / (kill.rho * K._FT3_PER_BBL / 60.0)
            p_inj, _ = K._column_pressure(case, kill, md_inj, q_bpm)
            dz = case.well.md_to_tvd(case.reservoir.depth_md) - case.well.md_to_tvd(md_inj)
            return p_inj + self.rho_l_static * dz / 144.0
        out = self.kill_outflow(case, bo, pwf, kill, w_k, md_inj)
        if outflows is not None:
            outflows[pwf] = out
        return math.inf if out is None or out.pwf is None else out.pwf

    def kill_state(self, case, bo, p_min: float, kill, q_k_bpm: float, md_inj: float, counter) -> dict | None:
        counter[0] += 1
        w_k = K.kill_mass_rate(q_k_bpm, kill.rho)
        out = self.kill_outflow(case, bo, p_min, kill, w_k, md_inj)
        if out is None or out.p_inj is None or out.profile is None or not out.profile.ok:
            return None
        q_o = self.ipr.rate(p_min)
        s = self.stream_of(q_o)
        return {
            "q_k_bpm": q_k_bpm, "pwf_psia": p_min, "md_inj_ft": md_inj,
            "tvd_inj_ft": case.well.md_to_tvd(md_inj),
            "p_psia": float(out.p_inj), "t_degf": float(out.t_inj),
            "q_o_stbd": float(q_o), "q_w_stbd": float(s.q_w), "q_g_mscfd": float(s.gas_rate_mscfd),
            "q_l_stbd": float(q_o + s.q_w),
            "basis": "residual minimiser at the converged kill rate (one outflow evaluation, not a new search)",
        }

    def describe(self) -> dict:
        return self.ipr.describe()


def kill_analysis_bo(case, bo, *, search: bool = True, q_start: float | None = None) -> dict[str, Any]:
    """``kill.kill_analysis`` on an oil well."""
    ipr = OilKillIPR(case, bo)
    out = K.kill_analysis(case, bo, ipr, search=search, q_start=q_start)
    out["fluid"] = "black_oil"
    return out
