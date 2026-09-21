"""Gas-phase correlations and the dry-gas PVT model (spec 4.1).

Defaults: Sutton pseudo-criticals with the Wichert-Aziz sour correction,
Dranchuk-Abou-Kassem Z, Lee-Gonzalez-Eakin viscosity. Hall-Yarborough Z is the
schema alternate. Black oil reuses these functions for its free gas.

Sources
-------
Sutton, R.P. (1985) "Compressibility Factors for High-Molecular-Weight Reservoir
    Gases", SPE 14265. gamma_g 0.57-1.68.
Wichert, E. and Aziz, K. (1972) "Calculate Z's for Sour Gases", Hydrocarbon
    Processing 51(5) 119-122. CO2 0-54.4 mol%, H2S 0-73.8 mol%, p 154-7026 psia,
    T 40-300 degF.
Dranchuk, P.M. and Abou-Kassem, J.H. (1975) "Calculation of Z Factors for Natural
    Gases Using Equations of State", JCPT 14(3) 34-36. 0.2 <= Ppr < 30 for
    1.0 < Tpr <= 3.0, and Ppr < 1.0 for 0.7 < Tpr <= 1.0.
Hall, K.R. and Yarborough, L. (1973) "A New Equation of State for Z-Factor
    Calculations", Oil & Gas J. 71(25) 82-92. 1.2 <= Tpr <= 3.0, 0.1 <= Ppr <= 24.
Lee, A.L., Gonzalez, M.H. and Eakin, B.E. (1966) "The Viscosity of Natural Gases",
    JPT 18(8) 997-1000, SPE 1340. 100-340 degF, 100-8000 psia; less accurate for
    gamma_g > 1.0 and for sour gas.
"""

from __future__ import annotations

import math
import warnings
from typing import Callable

import wellsim.core.pvt.heat_capacity as heat_capacity
from wellsim.core.pvt.base import (
    M_AIR,
    P_SC,
    R_PSIA_FT3,
    T_SC_R,
    PVTModel,
    PVTState,
    check_range,
    rankine,
)

__all__ = [
    "sutton_pseudocriticals",
    "wichert_aziz",
    "pseudocriticals",
    "z_dak",
    "z_hall_yarborough",
    "Z_METHODS",
    "gas_density",
    "gas_fvf",
    "lee_gonzalez_eakin",
    "DryGasPVT",
]


# --- pseudo-critical properties -------------------------------------------------

def sutton_pseudocriticals(gas_sg: float) -> tuple[float, float]:
    """Sutton (1985): (Tpc degR, Ppc psia) from gas specific gravity (air = 1)."""
    check_range("Sutton", "gas_sg", gas_sg, 0.57, 1.68)
    tpc = 169.2 + 349.5 * gas_sg - 74.0 * gas_sg**2
    ppc = 756.8 - 131.0 * gas_sg - 3.6 * gas_sg**2
    return tpc, ppc


def wichert_aziz(tpc: float, ppc: float, co2: float = 0.0, h2s: float = 0.0) -> tuple[float, float, float]:
    """Wichert-Aziz (1972) sour-gas correction. Returns (Tpc', Ppc', epsilon degR).

    ``co2`` and ``h2s`` are mole fractions. epsilon = 120 (A^0.9 - A^1.6) + 15 (B^0.5 - B^4),
    A = y_CO2 + y_H2S, B = y_H2S.
    """
    if co2 == 0.0 and h2s == 0.0:
        return tpc, ppc, 0.0
    check_range("Wichert-Aziz", "co2", co2, 0.0, 0.544, "mol frac")
    check_range("Wichert-Aziz", "h2s", h2s, 0.0, 0.738, "mol frac")
    a = co2 + h2s
    b = h2s
    eps = 120.0 * (a**0.9 - a**1.6) + 15.0 * (b**0.5 - b**4)
    tpc_c = tpc - eps
    ppc_c = ppc * tpc_c / (tpc + b * (1.0 - b) * eps)
    return tpc_c, ppc_c, eps


def pseudocriticals(gas_sg: float, n2: float = 0.0, co2: float = 0.0, h2s: float = 0.0) -> tuple[float, float]:
    """Default pseudo-criticals: Sutton corrected by Wichert-Aziz. N2 is not corrected."""
    if n2 > 0.05:
        warnings.warn(
            f"pseudocriticals: n2 = {n2:.3g} mol frac; Sutton + Wichert-Aziz do not correct "
            "for N2 and the Z error grows above ~5 mol%",
            UserWarning,
            stacklevel=2,
        )
    tpc, ppc = sutton_pseudocriticals(gas_sg)
    tpc, ppc, _ = wichert_aziz(tpc, ppc, co2, h2s)
    return tpc, ppc


# --- Z factor -------------------------------------------------------------------

def _bisect(f: Callable[[float], float], lo: float, hi: float, tol: float = 1e-12) -> float:
    """Root of f on [lo, hi] by bisection. Fallback when Newton fails; no scipy in the hot path."""
    flo, fhi = f(lo), f(hi)
    if flo == 0.0:
        return lo
    if fhi == 0.0:
        return hi
    if flo * fhi > 0.0:
        raise RuntimeError(f"Z-factor root not bracketed on [{lo}, {hi}]")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if fm == 0.0 or hi - lo < tol:
            return mid
        if flo * fm < 0.0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return 0.5 * (lo + hi)


_DAK_A =(0.3265, -1.0700, -0.5339, 0.01569, -0.05165, 0.5475, -0.7361, 0.1844, 0.1056, 0.6134, 0.7210)


def _dak_z_of_rho(rho: float, tpr: float) -> tuple[float, float]:
    """Z(rho_r) and dZ/drho_r for the DAK equation."""
    a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11 = _DAK_A
    t = tpr
    c1 = a1 + a2 / t + a3 / t**3 + a4 / t**4 + a5 / t**5
    c2 = a6 + a7 / t + a8 / t**2
    c3 = a9 * (a7 / t + a8 / t**2)
    r2 = rho * rho
    e = math.exp(-a11 * r2)
    z = 1.0 + c1 * rho + c2 * r2 - c3 * rho**5 + a10 * (1.0 + a11 * r2) * (r2 / t**3) * e
    dz = (
        c1
        + 2.0 * c2 * rho
        - 5.0 * c3 * rho**4
        + (2.0 * a10 * rho / t**3) * e * (1.0 + a11 * r2 - a11**2 * r2 * r2)
    )
    return z, dz


def _check_dak_range(tpr: float, ppr: float) -> None:
    if tpr <= 1.0:
        check_range("Dranchuk-Abou-Kassem", "Tpr", tpr, 0.7, 1.0)
        check_range("Dranchuk-Abou-Kassem", "Ppr (Tpr <= 1)", ppr, 0.0, 1.0)
    else:
        check_range("Dranchuk-Abou-Kassem", "Tpr", tpr, 1.0, 3.0)
        check_range("Dranchuk-Abou-Kassem", "Ppr", ppr, 0.2, 30.0)


def z_dak(ppr: float, tpr: float) -> float:
    """Dranchuk-Abou-Kassem (1975) Z factor. Newton on reduced density, bisection fallback."""
    if ppr <= 0.0:
        return 1.0
    _check_dak_range(tpr, ppr)
    k = 0.27 * ppr / tpr  # rho_r * Z = k

    def f(rho: float) -> float:
        z, _ = _dak_z_of_rho(rho, tpr)
        return rho * z - k

    rho = k  # Z = 1 start
    for _ in range(50):
        z, dz = _dak_z_of_rho(rho, tpr)
        g = rho * z - k
        dg = z + rho * dz
        if dg == 0.0:
            break
        rho_new = rho - g / dg
        if rho_new <= 0.0:
            rho_new = 0.5 * rho
        if abs(rho_new - rho) < 1e-12:
            rho = rho_new
            break
        rho = rho_new
    else:
        rho = math.nan
    if not (rho > 0.0 and abs(f(rho)) < 1e-9):
        rho = _bisect(f, 1e-9, 3.5)
    return k / rho


def z_hall_yarborough(ppr: float, tpr: float) -> float:
    """Hall-Yarborough (1973) Z factor. Newton on reduced density y, bisection fallback."""
    if ppr <= 0.0:
        return 1.0
    check_range("Hall-Yarborough", "Tpr", tpr, 1.2, 3.0)
    check_range("Hall-Yarborough", "Ppr", ppr, 0.1, 24.0)
    t = 1.0 / tpr
    lhs = 0.06125 * ppr * t * math.exp(-1.2 * (1.0 - t) ** 2)
    b1 = 14.76 * t - 9.76 * t**2 + 4.58 * t**3
    b2 = 90.7 * t - 242.2 * t**2 + 42.4 * t**3
    n = 2.18 + 2.82 * t

    def f(y: float) -> float:
        return -lhs + (y + y**2 + y**3 - y**4) / (1.0 - y) ** 3 - b1 * y**2 + b2 * y**n

    def df(y: float) -> float:
        return (
            (1.0 + 4.0 * y + 4.0 * y**2 - 4.0 * y**3 + y**4) / (1.0 - y) ** 4
            - 2.0 * b1 * y
            + n * b2 * y ** (n - 1.0)
        )

    y = lhs  # Z = 1 start
    for _ in range(50):
        g = f(y)
        d = df(y)
        if d == 0.0:
            break
        y_new = y - g / d
        if not (0.0 < y_new < 1.0):
            y_new = 0.5 * (y + (0.0 if y_new <= 0.0 else 1.0))
        if abs(y_new - y) < 1e-12:
            y = y_new
            break
        y = y_new
    else:
        y = math.nan
    if not (0.0 < y < 1.0 and abs(f(y)) < 1e-9):
        y = _bisect(f, 1e-9, 0.9)
    return lhs / y


Z_METHODS = {"dak": z_dak, "hall_yarborough": z_hall_yarborough}


# --- density, FVF, viscosity ----------------------------------------------------

def gas_density(p: float, t_f: float, gas_sg: float, z: float) -> float:
    """lbm/ft3 from the real gas law."""
    return p * M_AIR * gas_sg / (z * R_PSIA_FT3 * rankine(t_f))


def gas_fvf(p: float, t_f: float, z: float) -> float:
    """Bg in ft3/scf (divide by 5.6146 for rb/scf)."""
    return (P_SC / T_SC_R) * z * rankine(t_f) / p


def lee_gonzalez_eakin(t_f: float, gas_sg: float, rho_g: float, p: float | None = None) -> float:
    """Lee-Gonzalez-Eakin (1966) gas viscosity, cp.

    ``rho_g`` in lbm/ft3 at (p, T). ``p`` is only used for the range check.
    mu = 1e-4 K exp(X rho^Y) with rho in g/cm3, K = (9.4 + 0.02 M) T^1.5 / (209 + 19 M + T),
    X = 3.5 + 986/T + 0.01 M, Y = 2.4 - 0.2 X, T in degR.
    """
    check_range("Lee-Gonzalez-Eakin", "T", t_f, 100.0, 340.0, "degF")
    if p is not None:
        check_range("Lee-Gonzalez-Eakin", "p", p, 100.0, 8000.0, "psia")
    check_range("Lee-Gonzalez-Eakin", "gas_sg", gas_sg, 0.55, 1.0)
    t = rankine(t_f)
    m = M_AIR * gas_sg
    k = (9.4 + 0.02 * m) * t**1.5 / (209.0 + 19.0 * m + t)
    x = 3.5 + 986.0 / t + 0.01 * m
    y = 2.4 - 0.2 * x
    rho_gcc = rho_g / 62.428
    return 1e-4 * k * math.exp(x * rho_gcc**y)


# --- model ----------------------------------------------------------------------

class DryGasPVT(PVTModel):
    """Dry gas: no condensate, no water. Composition enters only through gravity and acid gas."""

    fluid_type = "dry_gas"

    def __init__(
        self,
        gas_sg: float,
        n2: float = 0.0,
        co2: float = 0.0,
        h2s: float = 0.0,
        *,
        z_method: str = "dak",
    ):
        if z_method not in Z_METHODS:
            raise ValueError(f"unknown gas_z correlation {z_method!r}; choose from {list(Z_METHODS)}")
        self.gas_sg = float(gas_sg)
        self.n2, self.co2, self.h2s = float(n2), float(co2), float(h2s)
        self.z_method = z_method
        self._z = Z_METHODS[z_method]
        self.tpc, self.ppc = pseudocriticals(self.gas_sg, self.n2, self.co2, self.h2s)
        # gravity-based pseudo-composition for the ideal-gas heat capacity (heat_capacity.py);
        # raises if the gravity and inerts are inconsistent, warns above 0.90 HC gravity
        self.composition = heat_capacity.pseudo_composition(self.gas_sg, self.n2, self.co2, self.h2s)

    # --- ideal-gas heat capacity ------------------------------------------------------

    def cp0_molar(self, t: float) -> float:
        """Ideal-gas cp, Btu/(lbmol degR), at ``t`` degF."""
        return heat_capacity.cp0_molar(t, self.composition)

    def cp0_mass(self, t: float) -> float:
        """Ideal-gas cp, Btu/(lbm degR), at ``t`` degF."""
        return heat_capacity.cp0_mass(t, self.composition)

    def k_ratio(self, t: float) -> float:
        """Ideal-gas cp0/cv0 at ``t`` degF (warns outside 200 to 600 K)."""
        return heat_capacity.k0(t, self.composition)

    def delta_h0(self, t1: float, t2: float) -> float:
        """Ideal-gas enthalpy change t1 -> t2 (degF), Btu/lbmol."""
        return heat_capacity.delta_h0(t1, t2, self.composition)

    def z(self, p: float, t: float) -> float:
        return self._z(p / self.ppc, rankine(t) / self.tpc)

    def bg(self, p: float, t: float) -> float:
        return gas_fvf(p, t, self.z(p, t))

    def gas_density(self, p: float, t: float) -> float:
        return gas_density(p, t, self.gas_sg, self.z(p, t))

    def gas_viscosity(self, p: float, t: float) -> float:
        return lee_gonzalez_eakin(t, self.gas_sg, self.gas_density(p, t), p)

    def state(self, p: float, t: float) -> PVTState:
        z = self.z(p, t)
        rho = gas_density(p, t, self.gas_sg, z)
        return PVTState(
            p=p,
            t=t,
            z=z,
            bg=gas_fvf(p, t, z),
            rho_g=rho,
            mu_g=lee_gonzalez_eakin(t, self.gas_sg, rho, p),
            gas_sg=self.gas_sg,
        )

    def __repr__(self) -> str:
        return (
            f"DryGasPVT(gas_sg={self.gas_sg}, n2={self.n2}, co2={self.co2}, h2s={self.h2s}, "
            f"z_method={self.z_method!r})"
        )
