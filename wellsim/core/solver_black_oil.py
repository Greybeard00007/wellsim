"""Black-oil nodal solve (M4-3): oil inflow from the PI/Vogel IPR, water and gas following
the oil (water cut, producing GOR), outflow from the black-oil march with mass transfer
(``vlp/black_oil_stream.py``), root of pwf - pwf_vlp in pwf space.

Every root is returned and tagged stable or unstable by the derivative test, exactly as the
gas-liquid nodal (M3-3): the highest-rate stable root is the operating point and every
unstable root is warned. The scan runs from ambient to reservoir pressure; at zero rate the
outflow is the q -> 0+ limit, the static column of the reservoir liquid (oil and water at
their in-situ densities at reservoir conditions), so a loaded well shows its rising crossing.
"""

from __future__ import annotations

import math
import time

import wellsim
from wellsim.cases.loader import case_to_dict
from wellsim.core.ipr.oil import OilIPR
from wellsim.core.nodal import NodalResult, find_operating_point_pwf
from wellsim.core.pvt.black_oil import mccain_rsw
from wellsim.core.vlp import holdup as holdup_mod
from wellsim.core.vlp.black_oil_stream import DEFAULT_C_L_FT_S, BlackOilStream, outflow_profile_bo

__all__ = ["solve_black_oil", "build_oil_ipr", "make_stream_factory"]


def build_oil_ipr(case, pvt) -> OilIPR:
    res = case.reservoir
    return OilIPR(
        pvt=pvt, p_res=res.pressure, t_res=res.temperature, k=res.permeability, h=res.net_pay,
        r_e=res.drainage_radius, r_w=res.wellbore_radius, skin=res.skin, h_p=res.exposed_interval,
        h_1=res.exposed_top_offset, kv_kh=res.kv_kh, productivity_index=res.productivity_index,
    )


def make_stream_factory(case, pvt):
    """(stream_of(q_o), warnings): the stream for an oil rate, with the case's water cut,
    producing GOR, the water's dissolved gas at reservoir conditions, and c_l."""
    res = case.reservoir
    warns: list[str] = []
    c_l = case.fluid.c_l
    if c_l is None:
        c_l = DEFAULT_C_L_FT_S
        warns.append(f"fluid.c_l not supplied; liquid speed of sound defaulted to {DEFAULT_C_L_FT_S:g} ft/s "
                     "(Wallis Mach diagnostic only)")
    rsw_in = mccain_rsw(res.pressure, res.temperature, pvt.water_salinity) if pvt.water_cut > 0.0 else 0.0
    wc = pvt.water_cut

    def stream_of(q_o: float) -> BlackOilStream:
        return BlackOilStream(pvt, q_o, q_o * wc / (1.0 - wc), pvt.gor, rsw_in, c_l, None, tuple(warns))

    return stream_of, warns, rsw_in


# Black oil is shipped before its validation gate. Every black-oil result carries this
# first, so it cannot be read as validated like the gas paths (G1, G2). Remove it only
# when gate G3 passes and the PVT hand checks in docs/PROVENANCE.md are done.
BLACK_OIL_UNVALIDATED = (
    "UNVALIDATED: black oil has not passed its validation gate (G3 not run), and the Standing and "
    "Vasquez-Beggs PVT values it depends on still need hand checks (docs/PROVENANCE.md). Treat these "
    "results as indicative only; the gas and gas-water paths are the validated ones."
)


def solve_black_oil(case, pvt, notes: list[str], warnings: list[str], t0: float):
    from wellsim.core.solver import Result

    res, num, tm = case.reservoir, case.options.numerics, case.temperature
    p_amb = case.exit.ambient_pressure
    if tm.model != "adiabatic" or case.exit.k_override is not None:
        raise NotImplementedError("the black-oil solve (M4) needs temperature.model 'adiabatic' without k_override")
    warnings.insert(0, BLACK_OIL_UNVALIDATED)
    ipr = build_oil_ipr(case, pvt)
    stream_of, s_warns, rsw_in = make_stream_factory(case, pvt)
    for w in list(pvt.assumptions) + s_warns:
        if w not in warnings:
            warnings.append(w)
    warnings.append("black-oil march: the heat of solution of the dissolved gas is neglected (dissolved gas "
                    "carries the free-gas enthalpy at the same p and T)")
    warnings.append("black-oil march: free gas has the same gravity as the solution gas (one gas_sg per case)")
    outflows: dict[float, object] = {}

    # q -> 0+ limit: the static column of the reservoir liquid
    tvd_res = case.well.md_to_tvd(res.depth_md)
    sp0 = stream_of(1.0).split(res.pressure, res.temperature)
    p_static_liquid = p_amb + sp0.rho_l * tvd_res / 144.0

    def outflow_at(pwf: float):
        q_o = ipr.rate(pwf)
        if q_o <= 0.0:
            return None
        out = outflow_profile_bo(case, pvt, stream_of(q_o))
        outflows[pwf] = out
        return out

    def pwf_vlp_of_pwf(pwf: float) -> float:
        if ipr.rate(pwf) <= 0.0:
            return p_static_liquid
        out = outflow_at(pwf)
        return math.inf if out is None or out.pwf is None else out.pwf

    j_note = "user productivity index" if ipr.j_source == "user" else "Darcy J at reservoir B_o and mu_o"
    notes.append(
        f"oil inflow: J {ipr.j:.4g} stb/d/psi ({j_note}), bubble point {ipr.pb:.0f} psia at reservoir temperature, "
        f"q_max {ipr.q_max:.0f} stb/d (straight line above p_b, Vogel below); water cut {pvt.water_cut:g}, "
        f"producing GOR {pvt.gor:g} scf/stb, water gas {rsw_in:.2f} scf/stb; non-Darcy oil flow neglected"
    )
    notes.append(
        f"black-oil PVT: Rs/Pb {pvt.rs_pb_method}, Bo {pvt.bo_method}, gas gravity {pvt.gas_sg:g} "
        f"(Vasquez-Beggs sees {pvt.gas_sg_vb:.4f}), emulsion {pvt.emulsion}"
    )
    if ipr.kv_kh_defaulted:
        warnings.append(f"kv_kh not given for a partially penetrating well: 0.1 assumed (s_pp = {ipr.s_pp:.2f})")
    if res.pressure <= p_amb:
        nodal = NodalResult([], [], [], [], None, "no_flow", ["reservoir pressure is at or below ambient"], space="pwf")
    else:
        nodal = find_operating_point_pwf(
            ipr.rate, None, p_amb, res.pressure, n_scan=num.nodal_scan_points,
            pressure_tol=num.pressure_tol, rate_tol=num.rate_tol, outflow_pwf=pwf_vlp_of_pwf, derivatives=True,
        )
    warnings.extend(w for w in nodal.warnings if w not in warnings)

    exit_st = profile = pwf = out = None
    q_o = q_w = q_g = 0.0
    temp_info: dict = {"model": "adiabatic", "sandface_jt": tm.sandface_jt}
    if nodal.operating is not None:
        pwf = nodal.operating.pwf
        q_o = nodal.operating.q
        stream = stream_of(q_o)
        q_w, q_g = stream.q_w, stream.gas_rate_mscfd
        out = outflows.get(pwf) or outflow_at(pwf)
        exit_st, profile = out.exit, out.profile
        mismatch = abs(profile.p_end - pwf)
        if mismatch > num.pressure_tol:
            warnings.append(f"IPR and VLP pwf differ by {mismatch:.2f} psi at the operating point")
        pwf = profile.p_end
        for w in out.warnings:
            if w not in warnings:
                warnings.append(w)
        for i in nodal.intersections:
            notes.append(
                f"root: q_o {i.q:.1f} stb/d, pwf {i.pwf:.1f} psia, {'stable' if i.stable else 'unstable'}"
                + (f" (d pwf_vlp/dq {i.dvlp_dq:.4g}, d pwf_ipr/dq {i.dipr_dq:.4g} psi per stb/d)"
                   if i.dvlp_dq is not None else "")
            )
        sp_sf = stream.split(pwf, profile.t_end)
        notes.append(
            f"black-oil operating point: q_o {q_o:.1f} stb/d, q_w {q_w:.1f} stb/d, q_g {q_g:.1f} Mscf/d, "
            f"pwf {pwf:.1f} psia; regime {profile.regime[-1]} (alpha_g {profile.alpha_g[-1]:.3f}) at the sandface, "
            f"{profile.regime[0]} (alpha_g {profile.alpha_g[0]:.3f}) at the exit; free gas at the sandface "
            f"{sp_sf.w_g / stream.w_total:.3f} of the mass; exit {'choked' if exit_st.choked else 'unchoked'} at "
            f"{exit_st.p:.1f} psia"
        )
        if exit_st.choked:
            warnings.append(f"exit is choked: exit pressure {exit_st.p:.1f} psia above ambient {p_amb:.1f} psia "
                            "(singular point of the flashing two-phase system)")
        for c in profile.chokes:
            warnings.append(f"flow is choked at the restriction at md {c.md:.1f} ft entering {c.conduit}: pressure "
                            f"below it reset from {c.p_before:.1f} to {c.p_after:.1f} psia")
        temp_info.update({"exit_t": exit_st.t, "exit_mach": exit_st.mach,
                          "exit_mach_wallis": getattr(exit_st, "mach_wallis", math.nan),
                          "sandface_t_march": profile.t_end, "h_total_btu_lbm": out.h_total})
    correlations = {
        "vlp": "black_oil_drift_flux",
        "holdup": holdup_mod.NAME,
        "ipr": "oil_pi_vogel",
        "temperature": "adiabatic_total_enthalpy",
        "pvt": repr(pvt),
        "rs_pb": pvt.rs_pb_method,
        "bo": pvt.bo_method,
        "oil_viscosity": "beggs_robinson (vasquez_beggs above pb)",
        "emulsion": pvt.emulsion,
        "gas_z": case.options.correlations.gas_z,
        "exit": "two_phase_singular_point with equilibrium flashing",
    }
    return Result(
        case_name=case.name,
        inputs=case_to_dict(case),
        code_version=wellsim.__version__,
        fluid_type=case.fluid.type,
        correlations=correlations,
        gas_rate=q_g,
        oil_rate=q_o,
        water_rate=q_w,
        pwf=pwf,
        reservoir_pressure=res.pressure,
        drawdown=None if pwf is None else res.pressure - pwf,
        flowing=nodal.operating is not None,
        exit=exit_st,
        profile=profile,
        choke_md=[c.md for c in profile.chokes] if profile else [],
        nodal=nodal,
        ipr=ipr.describe(),
        temperature=temp_info,
        exit_entry=(out.entry or None) if out is not None else None,
        warnings=warnings,
        range_warnings=[],
        notes=notes,
        elapsed_s=time.perf_counter() - t0,
    )
