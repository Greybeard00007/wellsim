"""Black-oil stream for the march (M4-2): gas, oil and water with mass transfer.

A ``BlackOilStream`` is the ``liq`` argument of the two-phase march (``two_phase.py``) for
a black-oil well. It carries stock-tank rates and splits them at every (p, T):

    free gas  w_g = m_scf [q_o (R_p - R_s(p, T)) + q_w (R_sw,in - R_sw(p, T))]
    oil       w_o = q_o (m_od + R_s m_scf),        Q_o = q_o B_o(p, T)
    water     w_w = q_w (m_ws + R_sw m_scf),       Q_w = q_w B_w(p, T)
    kill      w_k (optional, above an injection point), Q_k = w_k / rho_k

with m_scf the gas mass per scf (Z = 1 at standard conditions, as ``exit.gas_mass_rate``),
m_od the dead-oil mass per stb (62.368 gamma_o x 5.614583333) and m_ws the brine mass per stb.
Mass is conserved exactly: the gas leaving solution is the gas the free phase gains.

Liquid (COMPUTED, owner decisions 1 and 4): oil, water and kill fluid are ONE liquid for the
drift-flux closure with no slip between them (oil-water no-slip follows from the emulsion
default). Each keeps its own mass, density and heat capacity; only the transport viscosity
is shared. Liquid density = sum of masses / sum of in-situ volumes. Viscosity: the oil-water
emulsion curve (``black_oil.emulsion_viscosity``) on the in-situ water fraction of the
oil + water volume, then mass-weighted with the kill fluid as in M3-4. Surface tension:
volume-weighted Baker-Swerdloff oil and water values, then mass-weighted with the kill
fluid. Speed of sound (Wallis diagnostic only): the schema c_l (default 4,900 ft/s, warned).

Energy (COMPUTED): per lbm of stream, component by component with CONSTANT component mass
fractions (gas X_G, dead oil X_O, water X_W, kill X_K):

    H = X_G h_g(p, T) + X_O h_od + X_W h_w + X_K h_k + KE
    h_od = cp_o (T - T_ref) + 144 (p - p_ref) / (rho_od J), and the same for water and kill

Dissolved gas carries the free gas enthalpy at the same (p, T): the HEAT OF SOLUTION IS
NEGLECTED (design M4-2, flagged on the result). With that the enthalpy part of H does not
depend on how much gas is in solution, so its partials are analytic (the gas part from the
DAK thermo exactly as in M3-2).

Momentum and the 2x2 singular point: the slip momentum flux F = G_g v_g + G_l v_l and the
kinetic energy now change with (p, T) through the phase split as well as through rho_g, so
their partials are taken by central difference of the local split (relative step 1e-4 on p,
0.01 degF on T), with rho_g moved along its own analytic partials (no extra Z solve). The
2x2 coefficients follow from those partials exactly as in M3-2:

    a = -F_p / (144 g_c),  b = -F_T / (144 g_c),  e_p = -H_p,  e_t = H_T

so the flashing contributes to the singular point (equilibrium flashing lowers the choke
speed). The constant-rate M3 path is untouched: it never reaches this module.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

from wellsim.core.exit import G_C
from wellsim.core.pvt.base import M_AIR, P_SC, R_PSIA_FT3, RHO_WATER_SC, T_SC_R, rankine
from wellsim.core.pvt.black_oil import WATER_CP, baker_swerdloff_oil, baker_swerdloff_water, emulsion_viscosity
from wellsim.core.pvt.real_gas_thermo import J_FT_LBF_PER_BTU as J, T_REF, entropy_from_state
from wellsim.core.constants import FT3_PER_BBL as STB_FT3

__all__ = ["BlackOilStream", "STB_FT3", "gas_mass_per_scf", "DEFAULT_C_L_FT_S"]

DEFAULT_C_L_FT_S = 4900.0
_DAY = 86400.0
_REL_DP = 1e-4
_DT = 0.01


def gas_mass_per_scf(gas_sg: float) -> float:
    """lbm/scf at 14.696 psia and 60 degF, Z = 1 (the convention of ``exit.gas_mass_rate``)."""
    return P_SC * M_AIR * gas_sg / (R_PSIA_FT3 * T_SC_R)


@dataclass(frozen=True)
class KillComponent:
    """A constant-property liquid added to the stream above an injection point (M4-4)."""
    w: float  # lbm/s
    rho: float  # lbm/ft3
    mu: float  # cp
    cp: float  # Btu/(lbm degF)
    sigma: float  # dyne/cm
    c: float  # ft/s


@dataclass(frozen=True)
class LocalSplit:
    w_g: float
    w_o: float
    w_w: float
    w_k: float
    q_o: float  # ft3/s in situ
    q_w: float
    q_k: float
    rs: float
    rsw: float
    mu_o: float
    mu_w: float
    rho_l: float
    mu_l: float
    sigma: float
    c_l: float

    @property
    def w_l(self) -> float:
        return self.w_o + self.w_w + self.w_k


@dataclass
class BlackOilStream:
    """Stock-tank rates of a black-oil well and the model that splits them.

    ``pvt`` is the BlackOilPVT; the march's own ``pvt`` argument is ``pvt.gas`` (the free
    gas phase). ``q_o`` and ``q_w`` in stb/d, ``rp`` the producing GOR (scf/stb of oil),
    ``rsw_in`` the gas the water carries in (scf/stb of water), ``c_l`` the liquid speed of
    sound for the Wallis diagnostic.
    """
    pvt: object
    q_o: float
    q_w: float
    rp: float
    rsw_in: float = 0.0
    c_l: float = DEFAULT_C_L_FT_S
    kill: KillComponent | None = None
    warnings: tuple[str, ...] = ()
    variable: bool = field(default=True, init=False)

    def __post_init__(self):
        bo = self.pvt
        self.m_scf = gas_mass_per_scf(bo.gas_sg)
        self.m_od = STB_FT3 * RHO_WATER_SC * bo.oil_sg  # lbm per stb of dead oil
        self.rho_od = RHO_WATER_SC * bo.oil_sg
        self.rho_ws = bo.rho_w_sc if bo.rho_w_sc is not None else RHO_WATER_SC
        self.m_ws = STB_FT3 * self.rho_ws
        # component mass rates, lbm/s (constant along the well)
        self.wc_gas = self.m_scf * (self.q_o * self.rp + self.q_w * self.rsw_in) / _DAY
        self.wc_oil = self.q_o * self.m_od / _DAY
        self.wc_water = self.q_w * self.m_ws / _DAY
        self.wc_kill = self.kill.w if self.kill is not None else 0.0
        self.w_total = self.wc_gas + self.wc_oil + self.wc_water + self.wc_kill
        if self.w_total <= 0.0:
            raise ValueError("BlackOilStream: no flow")
        w = self.w_total
        self.x_gc, self.x_oc, self.x_wc, self.x_kc = (
            self.wc_gas / w, self.wc_oil / w, self.wc_water / w, self.wc_kill / w)
        self.cp_o = bo.oil_cp
        self.cp_w = WATER_CP

    # -- the split -------------------------------------------------------------------

    def with_kill(self, kill: KillComponent | None) -> "BlackOilStream":
        return BlackOilStream(self.pvt, self.q_o, self.q_w, self.rp, self.rsw_in, self.c_l, kill, self.warnings)

    @property
    def gas_rate_mscfd(self) -> float:
        """Total produced gas, Mscf/d: oil gas plus the gas the water carries."""
        return (self.q_o * self.rp + self.q_w * self.rsw_in) / 1000.0

    def split(self, p: float, t: float) -> LocalSplit:
        bo = self.pvt
        q_o, q_w = self.q_o, self.q_w
        if not (t > 0.0 and p > 0.0):
            # the oil and water correlations take powers of T in degF and of p; below 0 degF
            # they turn complex. A trial state of the enthalpy inversion, never a flowing one
            # for a liquid-laden stream; the callers treat ValueError as not evaluable
            raise ValueError(f"black-oil properties not evaluable at p {p:.2f} psia, T {t:.2f} degF")
        if q_o > 0.0:
            rs, b_o, mu_o = bo.oil_props(p, t)
            rs = min(rs, self.rp)
        else:
            rs, b_o, mu_o = 0.0, 0.0, 0.0
        if q_w > 0.0 and self.rsw_in > 0.0:
            from wellsim.core.pvt.black_oil import mccain_rsw

            rsw = min(mccain_rsw(p, t, bo.water_salinity), self.rsw_in)
        else:
            rsw = 0.0
        w_g = max(self.m_scf * (q_o * (self.rp - rs) + q_w * (self.rsw_in - rsw)) / _DAY, 0.0)
        w_o = q_o * (self.m_od + rs * self.m_scf) / _DAY
        w_w = q_w * (self.m_ws + rsw * self.m_scf) / _DAY
        vol_o = q_o * b_o * STB_FT3 / _DAY
        if q_w > 0.0:
            from wellsim.core.pvt.black_oil import mccain_bw, mccain_water_viscosity

            vol_w = q_w * mccain_bw(p, t) * STB_FT3 / _DAY
            mu_w = mccain_water_viscosity(p, t, bo.water_salinity)
        else:
            vol_w, mu_w = 0.0, 0.0
        vol_ow = vol_o + vol_w
        if isinstance(vol_ow, complex) or isinstance(mu_o, complex) or not vol_ow > 0.0:
            # a correlation taken far outside its range (a trial temperature of the enthalpy
            # inversion); not evaluable, and the callers treat ValueError that way
            raise ValueError(f"black-oil properties not evaluable at p {p:.2f} psia, T {t:.2f} degF")
        phi_w = vol_w / vol_ow
        if q_o > 0.0:
            mu_ow = emulsion_viscosity(mu_o, mu_w, phi_w, bo.water_cut, bo.emulsion, bo.inversion_water_cut)
            s_o = baker_swerdloff_oil(p, t, bo.oil_api)
        else:
            mu_ow, s_o = mu_w, 0.0
        s_w = baker_swerdloff_water(p, t) if q_w > 0.0 else 0.0
        sigma_ow = (1.0 - phi_w) * s_o + phi_w * s_w
        k = self.kill
        if k is not None and k.w > 0.0:
            w_ow = w_o + w_w
            x_k = k.w / (w_ow + k.w)
            mu_l = (1.0 - x_k) * mu_ow + x_k * k.mu
            sigma = (1.0 - x_k) * sigma_ow + x_k * k.sigma
            c_l = (1.0 - x_k) * self.c_l + x_k * k.c
            w_k, vol_k = k.w, k.w / k.rho
        else:
            mu_l, sigma, c_l, w_k, vol_k = mu_ow, sigma_ow, self.c_l, 0.0, 0.0
        rho_l = (w_o + w_w + w_k) / (vol_ow + vol_k)
        return LocalSplit(w_g, w_o, w_w, w_k, vol_o, vol_w, vol_k, rs, rsw, mu_o, mu_w, rho_l, mu_l, sigma, c_l)

    # -- energy ----------------------------------------------------------------------

    def _liquid_h(self, p: float, t: float) -> float:
        """Enthalpy of the liquid components per lbm of STREAM, Btu/lbm (dissolved gas excluded)."""
        dt, dp = t - T_REF, 144.0 * (p - P_SC) / J
        h = self.x_oc * (self.cp_o * dt + dp / self.rho_od) + self.x_wc * (self.cp_w * dt + dp / self.rho_ws)
        if self.kill is not None and self.x_kc > 0.0:
            h += self.x_kc * (self.kill.cp * dt + dp / self.kill.rho)
        return h

    def _liquid_h_p(self) -> float:
        h = self.x_oc * 144.0 / (self.rho_od * J) + self.x_wc * 144.0 / (self.rho_ws * J)
        if self.kill is not None:
            h += self.x_kc * 144.0 / (self.kill.rho * J)
        return h

    def _liquid_cp(self) -> float:
        cp = self.x_oc * self.cp_o + self.x_wc * self.cp_w
        if self.kill is not None:
            cp += self.x_kc * self.kill.cp
        return cp

    def h_static(self, gas_pvt, p: float, t: float) -> float:
        """Stream enthalpy without kinetic energy, Btu/lbm (the sandface datum)."""
        from wellsim.core.pvt.real_gas_thermo import enthalpy

        hg = enthalpy(gas_pvt, p, t) / gas_pvt.molar_mass if self.x_gc > 0.0 else 0.0
        return self.x_gc * hg + self._liquid_h(p, t)

    # -- the march hook ----------------------------------------------------------------

    def _kinematics(self, sp: LocalSplit, rho_g: float, mu_g: float, geom, closure):
        area = geom.area
        v_sg = sp.w_g / (rho_g * area)
        v_sl = sp.w_l / (sp.rho_l * area)
        if v_sg == 0.0 and v_sl == 0.0:
            raise ValueError("no flow")
        if sp.w_l <= 0.0:
            alpha, regime, iters = 1.0, "gas", 0
        else:
            hd = closure(v_sg, v_sl, rho_g, sp.rho_l, sp.mu_l, sp.sigma, geom.d_o, geom.d_i, geom.theta_deg)
            alpha, regime, iters = hd.alpha_g, hd.regime, hd.iterations
        v_g = v_sg / alpha if alpha > 0.0 else 0.0
        v_l = v_sl / (1.0 - alpha) if alpha < 1.0 else 0.0
        w = self.w_total
        mflux = sp.w_g * v_g + sp.w_l * v_l
        ke = (sp.w_g * v_g * v_g + sp.w_l * v_l * v_l) / (w * 2.0 * G_C * J)
        return v_sg, v_sl, alpha, regime, iters, v_g, v_l, mflux, ke

    def mixture_state(self, gas_pvt, p: float, t: float, geom, sensitivity: bool = True, closure=None):
        from wellsim.core.vlp import two_phase as tp

        closure = tp.CLOSURE if closure is None else closure
        st = gas_pvt.state(p, t, True)
        th = gas_pvt.thermo(p, t, st)
        rho_g, mu_g = st.rho_g, st.mu_g
        sp = self.split(p, t)
        v_sg, v_sl, alpha, regime, iters, v_g, v_l, mflux, ke = self._kinematics(sp, rho_g, mu_g, geom, closure)
        rho_m = alpha * rho_g + (1.0 - alpha) * sp.rho_l
        mu_m = alpha * mu_g + (1.0 - alpha) * sp.mu_l
        v_m = v_sg + v_sl
        c_g = th.c_s
        inv = alpha / (rho_g * c_g * c_g) + (1.0 - alpha) / (sp.rho_l * sp.c_l * sp.c_l)
        c_m = math.sqrt(1.0 / (rho_m * inv))
        m = gas_pvt.molar_mass
        cp_g = th.cp / m
        x_g = sp.w_g / self.w_total  # free-gas mass fraction (local)
        # enthalpy part: analytic, component-wise (heat of solution neglected)
        h_enth = self.x_gc * th.h / m + self._liquid_h(p, t)
        h_p = -self.x_gc * cp_g * th.mu_jt + self._liquid_h_p()
        h_t = self.x_gc * cp_g + self._liquid_cp()
        cp_mix = h_t
        # momentum flux and kinetic energy partials by central difference of the local split
        if sensitivity:
            dp = max(_REL_DP * p, 1e-3)

            def at(pp, tt):
                rg = rho_g + th.rho_p * (pp - p) + th.rho_t * (tt - t)
                s2 = self.split(pp, tt)
                k = self._kinematics(s2, rg, mu_g, geom, closure)
                return k[7], k[8]

            f_hi, k_hi = at(p + dp, t)
            f_lo, k_lo = at(p - dp, t)
            f_p, ke_p = (f_hi - f_lo) / (2.0 * dp), (k_hi - k_lo) / (2.0 * dp)
            f_hi, k_hi = at(p, t + _DT)
            f_lo, k_lo = at(p, t - _DT)
            f_t, ke_t = (f_hi - f_lo) / (2.0 * _DT), (k_hi - k_lo) / (2.0 * _DT)
        else:
            f_p = f_t = ke_p = ke_t = 0.0
        area = geom.area
        a = -f_p / (area * 144.0 * G_C)
        b = -f_t / (area * 144.0 * G_C)
        e_p = -(h_p + ke_p)
        e_t = h_t + ke_t
        det = ((1.0 - a) * e_t - b * e_p) / cp_mix
        mach_ode = math.sqrt(1.0 - det) if det < 1.0 else 0.0
        # entropy (contraction step): gas s per lbm plus incompressible liquids
        lnt = math.log(rankine(t) / rankine(T_REF))
        s_mix = (self.x_gc * entropy_from_state(gas_pvt, st) / m if self.x_gc > 0.0 else 0.0) + self._liquid_cp() * lnt
        return tp.MixtureState(
            p=p, t=t, st=st, th=th, rho_g=rho_g, mu_g=mu_g, v_sg=v_sg, v_sl=v_sl, v_m=v_m, alpha=alpha,
            regime=regime, rho_m=rho_m, mu_m=mu_m, v_g=v_g, v_l=v_l, c_g=c_g, c_m=c_m, mach=v_m / c_m,
            x_g=x_g, cp_g=cp_g, cp_mix=cp_mix, h_mix=h_enth, ke=ke, h_total=h_enth + ke, alpha_rho=0.0,
            k_kin=0.0, iterations=iters, m_coef=0.0, m_coef_homogeneous=0.0,
            a=a, b=b, e_p=e_p, e_t=e_t, det=det, mach_ode=mach_ode, mflux=mflux, entropy=s_mix,
        )


# --- driver: exit state, restriction entry, march (mirrors two_phase.outflow_profile) ------------

def outflow_profile_bo(case, bo_pvt, stream: BlackOilStream, *, h_total: float | None = None,
                       md_end: float | None = None):
    """Exit state and downward march for a black-oil stream. ``h_total`` overrides the
    total enthalpy at the surface datum (an injected stream above z_inj); ``md_end`` the depth
    the march stops at. Otherwise the stream enters through an isenthalpic sandface throttle
    from (p_res, T_res), as the M3 path does."""
    from wellsim.core.geometry import exit_area, flow_path_segments
    from wellsim.core.vlp import two_phase as tp
    from wellsim.core.vlp.area_change import AreaChangeNotEvaluable, crane_contraction_coefficient
    from wellsim.core.vlp.march import march

    res, num, tm = case.reservoir, case.options.numerics, case.temperature
    if tm.model != "adiabatic" or case.exit.k_override is not None:
        raise NotImplementedError("the black-oil march (M4-2) needs temperature.model 'adiabatic' without k_override")
    gas = bo_pvt.gas
    p_amb = case.exit.ambient_pressure
    segments = flow_path_segments(case.well, case.flow_path, res.depth_md)
    a_exit_geom = exit_area(segments, case.exit.exit_id)
    cd = case.exit.cd
    a_exit = cd * a_exit_geom
    restricted_exit = case.exit.exit_id is not None and a_exit < segments[0].area
    d_exit_in = case.exit.exit_id if case.exit.exit_id is not None else segments[0].d_hyd
    tvd_res = case.well.md_to_tvd(res.depth_md)
    ht = stream.h_static(gas, res.pressure, res.temperature) - tvd_res / J if h_total is None else h_total
    w_g_tag = stream.wc_gas  # > 0 when any gas exists: switches on the gas-region check
    w_l_tag = stream.wc_oil + stream.wc_water + stream.wc_kill
    out = tp.Outflow(exit=None, profile=None, two_phase=True, h_total=ht, warnings=list(stream.warnings),
                     w_gas=w_g_tag, w_liquid=w_l_tag)
    top = segments[0]
    if restricted_exit:
        geom_exit = tp.Geometry(a_exit, d_exit_in, d_exit_in, 0.0, top.sin_theta, top.rel_rough, f"exit {d_exit_in:g} in")
    else:
        geom_exit = replace(tp.geometry_of(top), area=a_exit)
    ex = tp.exit_state_mix(gas, stream, w_g_tag, w_l_tag, p_amb, geom_exit, ht, res.temperature - 40.0,
                           p_max=res.pressure)
    ex = replace(ex, cd=cd, area_geometric=a_exit_geom)
    out.exit = ex
    if ex.not_evaluable is not None:
        return out
    p0, t0 = ex.p, ex.t
    if restricted_exit:
        kc = crane_contraction_coefficient(d_exit_in, top.d_hyd) if cd == 1.0 else 0.0
        try:
            p0, t0, mach0, loss, resid = tp.contraction_mix(
                gas, stream, w_g_tag, w_l_tag, geom_exit, tp.geometry_of(top), ex.p, ex.t, ht, res.pressure, kc)
        except AreaChangeNotEvaluable as e:
            out.warnings.append(f"exit restriction entry: {e}")
            return out
        out.entry.update({"k_c": kc, "loss_psi": loss, "p_throat": ex.p, "t_throat": ex.t,
                          "p_conduit": p0, "t_conduit": t0, "mach_conduit": mach0, "residual": resid})
    model = tp.TwoPhaseModel(gas, stream, w_g_tag, w_l_tag, name="black_oil_drift_flux")
    out.profile = march(
        gas, segments, None, stream.w_total, p0, 0.0, res.depth_md if md_end is None else md_end,
        max_step=num.vlp_max_segment, p_tol=num.vlp_pressure_tol,
        adiabatic=True, t_start=t0, t_tol=num.vlp_temperature_tol, p_max=res.pressure, model=model,
    )
    if out.profile.ok and (ex.choked or out.profile.chokes):
        out.warnings.append(
            "black-oil critical flow is the singular point of the equilibrium-flashing 2x2 system (homogeneous "
            "equilibrium, flashing included); Henry-Fauske or an equivalent non-equilibrium model is not implemented"
        )
    return out


def march_leg_bo(case, bo_pvt, stream: BlackOilStream, p_start: float, t_start: float, md_start: float,
                 md_end: float):
    """A black-oil march from a known state (M4-4: the leg below an injection point)."""
    from wellsim.core.geometry import flow_path_segments
    from wellsim.core.vlp import two_phase as tp
    from wellsim.core.vlp.march import march

    res, num = case.reservoir, case.options.numerics
    segments = flow_path_segments(case.well, case.flow_path, res.depth_md)
    model = tp.TwoPhaseModel(bo_pvt.gas, stream, stream.wc_gas, stream.wc_oil + stream.wc_water + stream.wc_kill,
                             name="black_oil_drift_flux")
    return march(
        bo_pvt.gas, segments, None, stream.w_total, p_start, md_start, md_end,
        max_step=num.vlp_max_segment, p_tol=num.vlp_pressure_tol,
        adiabatic=True, t_start=t_start, t_tol=num.vlp_temperature_tol, p_max=res.pressure, model=model,
    )
