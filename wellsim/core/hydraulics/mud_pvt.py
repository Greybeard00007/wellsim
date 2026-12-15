"""Downhole mud density and rheology against pressure and temperature (Q2).

Temperature: the STATIC (geothermal) profile, linear in TVD from the surface temperature to
the bottomhole temperature: the mud after it has sat, which is the trip case. A circulating
temperature profile is not modelled and the result says so.

Density, three modes (``drilling.mud.pvt.mode``):

- ``constant``: rho = the surface mud weight everywhere (the pre-Q2 arithmetic, bit for bit).
- ``compositional``: the retort fractions of oil, water and solids at the reference state.
  Brine: rho_w,sc(salinity) / B_w(p, T) with McCain's B_w (FETCHED form, pengtools; fitted to
  260 degF and 5,000 psia, extrapolated beyond with a RangeWarning). Base oil:
  rho_o = rho_o,ref exp(c_o (p - p_ref) - alpha_o (T - T_ref)) with the user's coefficients.
  Solids incompressible, their density fixed so the mixture equals the measured mud weight at
  the reference state. Mixture density = sum of the component masses over their volumes.
- ``table``: measured HPHT densities fitted to rho = rho_ref exp(c (p - p_ref) - alpha (T - T_ref))
  by least squares in ln rho (three parameters; the fit residual is reported). The physically
  consistent form, so it extrapolates the way a liquid does rather than as a polynomial.

Rheology: Herschel-Bulkley parameters from viscometer readings at one or more temperatures.
With several, tau_y and ln K and n are interpolated linearly in temperature (held outside the
measured range, warned). With one set the rheology is held at its test temperature: that
OVERSTATES friction downhole, which is the conservative side for swab, surge and ECD alike, and
the result says so. Pressure effects on rheology are not modelled (warned for oil-based mud).

Hydrostatic pressure: dp/dz = rho(p, T(z)) g_m integrated down the TVD by RK4 on a fixed grid,
g_m = 0.052 / 7.480519480 psi/ft per lbm/ft3 (the 0.052 kill-sheet basis, core/units.py, audit
S1; the physical value is 1/144). COMPUTED; checked against the closed form for a
constant-compressibility liquid, p = p_0 - ln(1 - c rho_0 g_m z) / c.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from wellsim.core.hydraulics.rheology import HerschelBulkley, fit_api, fit_least_squares
from wellsim.core.constants import MUD_PSI_FT_PER_LBM_FT3
from wellsim.core.constants import LBM_PER_FT3_PER_PPG as LBM_FT3_PER_PPG

__all__ = ["MudState", "mud_state", "LBM_FT3_PER_PPG"]

RHO_WATER_SC = 62.368
N_GRID = 400


def _fit(readings: dict, how: str) -> HerschelBulkley:
    r = {int(k): float(v) for k, v in readings.items()}
    return fit_api(r) if how == "api" else fit_least_squares(r)


@dataclass
class MudState:
    mode: str
    rho_ref: float  # lbm/ft3 at the reference state
    p_ref: float
    t_ref: float
    t_surface: float | None
    t_bottom: float | None
    tvd_bottom: float | None
    rheo: list[tuple[float, HerschelBulkley]]  # (temperature degF, fit), sorted
    warnings: list[str] = field(default_factory=list)
    comp: dict[str, Any] | None = None
    table_fit: dict[str, float] | None = None
    _grid: tuple[np.ndarray, np.ndarray] | None = None

    @property
    def constant(self) -> bool:
        return self.mode == "constant" and len(self.rheo) == 1

    def temperature(self, tvd: float) -> float:
        if self.t_surface is None:
            return self.t_ref
        return self.t_surface + (self.t_bottom - self.t_surface) * tvd / self.tvd_bottom

    def density(self, p: float, t: float) -> float:
        if self.mode == "constant":
            return self.rho_ref
        if self.mode == "table":
            f = self.table_fit
            return f["rho_ref"] * math.exp(f["c"] * (p - self.p_ref) - f["alpha"] * (t - self.t_ref))
        c = self.comp
        from wellsim.core.pvt.black_oil import mccain_bw

        rho_w = c["rho_w_sc"] / mccain_bw(max(p, 14.696), t)
        rho_o = c["rho_o_ref"] * math.exp(c["c_o"] * (p - self.p_ref) - c["alpha_o"] * (t - self.t_ref))
        m = c["m_w"] + c["m_o"] + c["m_s"]  # masses per ft3 of mud at the reference state
        v = c["m_w"] / rho_w + c["m_o"] / rho_o + c["m_s"] / c["rho_s"]
        return m / v

    def rheology(self, t: float) -> HerschelBulkley:
        if len(self.rheo) == 1:
            return self.rheo[0][1]
        ts = [x[0] for x in self.rheo]
        if t <= ts[0]:
            return self.rheo[0][1]
        if t >= ts[-1]:
            return self.rheo[-1][1]
        for (ta, a), (tb, b) in zip(self.rheo, self.rheo[1:]):
            if ta <= t <= tb:
                w = (t - ta) / (tb - ta)
                return HerschelBulkley((1 - w) * a.tau_y + w * b.tau_y,
                                       math.exp((1 - w) * math.log(a.k) + w * math.log(b.k)),
                                       (1 - w) * a.n + w * b.n, f"interpolated {t:.0f} degF")
        return self.rheo[-1][1]

    def static_pressure(self, tvd: float, p_surface: float) -> float:
        """psia at ``tvd`` in a static column from ``p_surface``: RK4 on dp/dz = rho(p, T(z)) g_m (0.052 basis)."""
        if self.mode == "constant":
            return p_surface + self.rho_ref * tvd * MUD_PSI_FT_PER_LBM_FT3
        if self._grid is None or self._grid[2] != p_surface:
            zmax = self.tvd_bottom if self.tvd_bottom else 30000.0
            z = np.linspace(0.0, zmax * 1.05, N_GRID + 1)
            p = np.empty_like(z)
            p[0] = p_surface
            for i in range(N_GRID):
                h = z[i + 1] - z[i]
                f = lambda zz, pp: self.density(pp, self.temperature(zz)) * MUD_PSI_FT_PER_LBM_FT3  # noqa: E731
                k1 = f(z[i], p[i])
                k2 = f(z[i] + h / 2, p[i] + h * k1 / 2)
                k3 = f(z[i] + h / 2, p[i] + h * k2 / 2)
                k4 = f(z[i] + h, p[i] + h * k3)
                p[i + 1] = p[i] + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
            dp = np.array([self.density(pp, self.temperature(zz)) * MUD_PSI_FT_PER_LBM_FT3 for zz, pp in zip(z, p)])
            self._grid = (z, p, p_surface, dp)
        z, p, _, dp = self._grid
        if tvd > z[-1]:
            return float(p[-1] + self.density(p[-1], self.temperature(tvd)) * (tvd - z[-1]) * MUD_PSI_FT_PER_LBM_FT3)
        # cubic Hermite between RK4 nodes with the exact gradient rho g_m at each node, so the lookup
        # is as accurate as the integration (linear interpolation alone was 1e-7 relative)
        i = int(min(max(np.searchsorted(z, tvd) - 1, 0), len(z) - 2))
        h = z[i + 1] - z[i]
        s = (tvd - z[i]) / h
        h00, h10, h01, h11 = 2 * s**3 - 3 * s**2 + 1, s**3 - 2 * s**2 + s, -2 * s**3 + 3 * s**2, s**3 - s**2
        return float(h00 * p[i] + h10 * h * dp[i] + h01 * p[i + 1] + h11 * h * dp[i + 1])


_CACHE: dict[int, tuple[object, MudState]] = {}


def mud_state(drilling, well=None) -> MudState:
    """Build (and cache per drilling object) the mud state from the drilling block."""
    hit = _CACHE.get(id(drilling))
    if hit is not None and hit[0] is drilling:
        return hit[1]
    mud = drilling.mud
    pvt = mud.pvt
    tp = drilling.temperature
    warns: list[str] = []
    rho_ref = mud.density * LBM_FT3_PER_PPG
    t_surface = t_bottom = tvd_bottom = None
    if tp is not None:
        t_surface, t_bottom = tp.surface, tp.bottomhole
        tvd_bottom = well.md_to_tvd(well.total_depth_md) if well is not None else tp.bottomhole_tvd
        if tp.bottomhole_tvd is not None:
            tvd_bottom = tp.bottomhole_tvd
        warns.append(f"static geothermal mud temperature, {t_surface:g} degF at surface to {t_bottom:g} degF at "
                     f"{tvd_bottom:,.0f} ft TVD; a circulating temperature profile is not modelled")
    t_ref = mud.reference_temperature if mud.reference_temperature is not None else (t_surface or 70.0)
    if pvt is not None and pvt.mode != "constant" and mud.reference_temperature is None:
        warns.append(f"mud weight taken as measured at {t_ref:g} degF (mud.reference_temperature not given)")
    # rheology sets
    base_t = mud.rheology_temperature if mud.rheology_temperature is not None else t_ref
    from wellsim.core.hydraulics.surge import mud_model

    sets = [(base_t, mud_model(mud))]
    for rs in (mud.rheology_sets or []):
        sets.append((rs.temperature, _fit(rs.fann, mud.fit)))
    sets.sort(key=lambda x: x[0])
    if len(sets) == 1 and tp is not None:
        warns.append(f"rheology held at its test temperature ({base_t:g} degF): downhole the mud thins with heat, so "
                     "friction is OVERSTATED (conservative for swab, surge and ECD); add readings at other temperatures "
                     "(mud.rheology_sets) to remove this")
    elif len(sets) > 1 and tp is not None:
        lo, hi = sets[0][0], sets[-1][0]
        if t_bottom > hi or t_surface < lo:
            warns.append(f"rheology measured from {lo:g} to {hi:g} degF; temperatures outside that use the nearest set")
    st = MudState("constant", rho_ref, 14.696, t_ref, t_surface, t_bottom, tvd_bottom, sets, warns)
    if pvt is not None and pvt.mode != "constant":
        if tp is None:
            raise ValueError("mud.pvt needs drilling.temperature (surface and bottomhole temperature)")
        st.mode = pvt.mode
        if pvt.mode == "compositional":
            from wellsim.core.pvt.black_oil import water_density_sc

            fo, fw = pvt.oil_fraction, pvt.water_fraction
            fs = 1.0 - fo - fw
            rho_w_sc = water_density_sc(pvt.water_salinity)
            from wellsim.core.pvt.black_oil import mccain_bw

            rho_w_ref = rho_w_sc / mccain_bw(14.696, t_ref)
            rho_o_ref = pvt.base_oil_sg * RHO_WATER_SC * math.exp(-pvt.base_oil_expansion * (t_ref - 60.0))
            m_w, m_o = fw * rho_w_ref, fo * rho_o_ref
            rho_s = (rho_ref - m_w - m_o) / fs if fs > 0 else 0.0
            if fs > 0 and not (100.0 < rho_s < 330.0):
                raise ValueError(f"the retort and the mud weight imply a solids density of {rho_s / RHO_WATER_SC:.2f} SG: "
                                 "check the oil and water fractions and the mud weight")
            st.comp = {"rho_w_sc": rho_w_sc, "rho_o_ref": rho_o_ref, "c_o": pvt.base_oil_compressibility,
                       "alpha_o": pvt.base_oil_expansion, "m_w": m_w, "m_o": m_o, "m_s": fs * rho_s,
                       "rho_s": rho_s if fs > 0 else 1.0, "solids_sg": rho_s / RHO_WATER_SC if fs > 0 else None}
            for name in ("base_oil_sg", "base_oil_compressibility", "base_oil_expansion"):
                if fo > 0 and name not in pvt.model_fields_set:
                    warns.append(f"mud.pvt.{name} defaulted to {getattr(pvt, name):g}")
            warns.append("brine by McCain B_w (fitted to 260 degF and 5,000 psia; extrapolated beyond, see the range "
                         "warnings); base oil by constant compressibility and expansion")
        else:
            pts = [(p_.pressure, p_.temperature, p_.density * LBM_FT3_PER_PPG) for p_ in pvt.table]
            A = np.array([[1.0, p - 14.696, -(t - t_ref)] for p, t, _ in pts])
            y = np.array([math.log(r) for _, _, r in pts])
            coef, *_ = np.linalg.lstsq(A, y, rcond=None)
            fit = {"rho_ref": float(math.exp(coef[0])), "c": float(coef[1]), "alpha": float(coef[2])}
            res = [abs(fit["rho_ref"] * math.exp(fit["c"] * (p - 14.696) - fit["alpha"] * (t - t_ref)) - r) / r
                   for p, t, r in pts]
            fit["max_rel_residual"] = max(res)
            st.table_fit = fit
            warns.append(f"mud density from {len(pts)} measured points: compressibility {fit['c']:.3g} 1/psi, "
                         f"expansion {fit['alpha']:.3g} 1/degF, worst point {fit['max_rel_residual']:.2%}")
            if abs(fit["rho_ref"] - rho_ref) / rho_ref > 0.01:
                warns.append(f"the table's density at the reference state ({fit['rho_ref'] / LBM_FT3_PER_PPG:.2f} ppg) "
                             f"differs from the mud weight ({mud.density:.2f} ppg) by more than 1%")
    if len(_CACHE) > 32:
        _CACHE.clear()
    _CACHE[id(drilling)] = (drilling, st)
    return st
