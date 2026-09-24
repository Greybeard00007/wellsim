"""Gate G2: the LSU PERTT Lab large-diameter air-water runs, compared POINT BY POINT.

What this is
    131 runs from the LSU Final Report (award M17PX00030) Table A.1, PDF pages 155-158,
    extracted to ``docs/validation/data/lsu_table_a1.csv``. Air and water, vertical
    upward, nominal 4, 8 and 12 in pipe, superficial liquid velocities to 4.35 m/s and gas
    to 29.7 m/s, at about atmospheric pressure. Each run reports a TOTAL pressure gradient
    and, on 93 of the 131, a liquid holdup.

    This is NOT a march. The reports give no tap spacing (BOEM M15PC00007 refers it to a
    figure) and no per-run pressure, so there is nothing to integrate over and no inlet
    condition to integrate from. What they do give is a gradient and a holdup AT a stated
    condition, so the gate compares point values: at each row's superficial velocities,
    the closure's alpha_g against the reported H_l, and the total gradient built from that
    alpha_g against the reported dp/dz.

The gradient, all three terms (the reported value is total; BOEM M15PC00007 p.44)

    rho_m  = alpha_g rho_g + (1 - alpha_g) rho_l
    grav   = rho_m / 144                                       psi/ft, vertical
    fric   = f rho_m v_m^2 / (2 g_c D) / 144, Moody f at Re_m  psi/ft
    E_k    = rho_m v_m v_sg / (g_c p 144)                      dimensionless
    dp/dz  = (grav + fric) / (1 - E_k)                         psi/ft

    E_k is the homogeneous acceleration term: the gas expands as the pressure falls, so
    v_sg rises along the pipe and the mixture accelerates. At these conditions it is NOT
    a small correction. At 14.7 psia the absolute pressure is so low that E_k approaches
    and can exceed 1 on the high gas-rate rows, where the form above is singular. Those
    rows are reported as not evaluable rather than given a number; the count is in the
    results. This is a real property of the standard form at atmospheric pressure, not a
    numerical failure, and it is the single largest thing the 14.7 psia assumption drives.

Assumptions, each stated because none is in the source per run
    pressure     14.7 psia (Interim Report Table 1 gives the campaign as "approximately
                 14.7 psi"; BOEM M15PC00007 p.13 says "close to atmospheric"). The
                 sensitivity to this is computed ONCE, not per row, by
                 :func:`pressure_sensitivity`.
    temperature  70 degF, ambient. Nothing per run is reported.
    water        rho 62.3 lbm/ft3, mu 1.0 cp, sigma 72 dyne/cm at those conditions.
    roughness    PVC 6e-5 in (the 4 and 12 in sections), commercial steel 0.0018 in (the
                 8 in section). Materials from BOEM M15PC00007 pp. 30, 36.

Air goes through :mod:`wellsim.core.pvt.air`, an ideal-gas path that refuses DAK.
"""

from __future__ import annotations

import csv
import math
import pathlib
from dataclasses import dataclass, field
from typing import Any, Callable, Sequence

from wellsim.core.friction import darcy_friction_factor, reynolds_number
from wellsim.core.pvt.air import AirIdealGas
from wellsim.core.vlp.holdup import holdup as drift_flux_holdup

__all__ = [
    "Row", "Point", "load_rows", "evaluate", "evaluate_all", "summarise",
    "pressure_sensitivity", "regime_confusion", "normalise_observed_regime",
    "DEFAULT_CSV", "REF_PRESSURE_PSIA", "REF_TEMPERATURE_DEGF",
    "WATER_RHO_LBM_FT3", "WATER_MU_CP", "WATER_SIGMA_DYNE_CM", "FAST_SUBSET_RUNS",
    "Consistency", "consistency", "consistency_summary", "screened_rows", "UNCERTAINTY",
    "implied_gas_velocity_ratio",
]

DEFAULT_CSV = pathlib.Path(__file__).resolve().parents[2] / "docs" / "validation" / "data" / "lsu_table_a1.csv"

REF_PRESSURE_PSIA = 14.7
REF_TEMPERATURE_DEGF = 70.0
WATER_RHO_LBM_FT3 = 62.3
WATER_MU_CP = 1.0
WATER_SIGMA_DYNE_CM = 72.0
ROUGHNESS_IN = {"PVC": 6.0e-5, "steel": 0.0018}
G_C = 32.174
M_S_TO_FT_S = 1.0 / 0.3048
KPA_M_TO_PSI_FT = 0.1450377 * 0.3048  # kPa -> psi, then per m -> per ft

# 12 runs for the default suite, chosen to span all three diameters AND every one of the
# seven reported flow regimes, so a regression in any regime shows up without the slow run:
#   1 Bubbly, 2 Slug/Churn, 3 Churn, 8 Annular (all 0.10 m)
#   15 Churn/Annular (0.10), 44 Slug (0.20), 46 Churn (0.20), 50 Bubble (0.20)
#   100 Churn (0.30), 122 and 131 unlabelled high-rate (0.30), 123 Bubbly (0.30)
FAST_SUBSET_RUNS = (1, 2, 3, 8, 15, 44, 46, 50, 100, 122, 123, 131)


@dataclass(frozen=True)
class Row:
    """One reported run, in the units the source uses plus the march units."""
    run: int
    pdf_page: int
    nominal_id_m: str
    id_in: float
    material: str
    u_sl_m_s: float
    u_sg_m_s: float
    dpdz_kpa_m: float
    h_l: float | None
    obs_regime: str

    @property
    def v_sl(self) -> float:
        """ft/s"""
        return self.u_sl_m_s * M_S_TO_FT_S

    @property
    def v_sg(self) -> float:
        """ft/s"""
        return self.u_sg_m_s * M_S_TO_FT_S

    @property
    def dpdz_psi_ft(self) -> float:
        return self.dpdz_kpa_m * KPA_M_TO_PSI_FT

    @property
    def roughness_in(self) -> float:
        return ROUGHNESS_IN[self.material]

    @property
    def slip_ratio(self) -> float:
        return self.v_sg / self.v_sl if self.v_sl > 0.0 else math.inf


@dataclass
class Point:
    """The model at one row's conditions, beside what was reported."""
    row: Row
    alpha_g: float
    h_l_pred: float
    regime_pred: str
    rho_g: float
    rho_m: float
    mu_m: float
    v_m: float
    re: float
    f: float
    grav_psi_ft: float
    fric_psi_ft: float
    e_k: float
    dpdz_pred_psi_ft: float | None  # None where E_k >= 1 and the form is singular
    evaluable: bool = True
    note: str = ""

    @property
    def holdup_error(self) -> float | None:
        """Relative error on H_l, model minus reported over reported."""
        if self.row.h_l is None or self.row.h_l == 0.0:
            return None
        return (self.h_l_pred - self.row.h_l) / self.row.h_l

    @property
    def gradient_error(self) -> float | None:
        if not self.evaluable or self.dpdz_pred_psi_ft is None or self.row.dpdz_psi_ft == 0.0:
            return None
        return (self.dpdz_pred_psi_ft - self.row.dpdz_psi_ft) / self.row.dpdz_psi_ft


def load_rows(path: str | pathlib.Path = DEFAULT_CSV) -> list[Row]:
    """Read the CSV. Units convert HERE, never in the file."""
    rows: list[Row] = []
    with pathlib.Path(path).open("r", encoding="utf-8") as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    for d in csv.DictReader(lines):
        rows.append(Row(
            run=int(d["run"]), pdf_page=int(d["pdf_page"]), nominal_id_m=d["nominal_id_m"],
            id_in=float(d["id_in"]), material=d["material"],
            u_sl_m_s=float(d["u_sl_m_s"]), u_sg_m_s=float(d["u_sg_m_s"]),
            dpdz_kpa_m=float(d["dpdz_kpa_m"]),
            h_l=float(d["h_l"]) if d["h_l"] else None,
            obs_regime=d["obs_regime"].strip(),
        ))
    return rows


def evaluate(row: Row, p_psia: float = REF_PRESSURE_PSIA, t_degf: float = REF_TEMPERATURE_DEGF,
             holdup_fn: Callable[..., Any] | None = None) -> Point:
    """The closure and the three-term gradient at one row's conditions.

    ``holdup_fn`` defaults to the project drift-flux closure. A different callable is how
    the Beggs-Brill cross-check is injected from the tests without putting it on the model
    path; it must return an object with ``alpha_g`` and ``regime``.
    """
    air = AirIdealGas()
    rho_g = air.gas_density(p_psia, t_degf)
    mu_g = air.gas_viscosity(p_psia, t_degf)
    fn = holdup_fn or drift_flux_holdup
    hd = fn(row.v_sg, row.v_sl, rho_g, WATER_RHO_LBM_FT3, WATER_MU_CP, WATER_SIGMA_DYNE_CM,
            row.id_in, 0.0, 90.0)
    alpha = hd.alpha_g
    rho_m = alpha * rho_g + (1.0 - alpha) * WATER_RHO_LBM_FT3
    mu_m = alpha * mu_g + (1.0 - alpha) * WATER_MU_CP
    v_m = row.v_sg + row.v_sl
    d_ft = row.id_in / 12.0
    re = reynolds_number(rho_m, v_m, d_ft, mu_m)
    f = darcy_friction_factor(re, row.roughness_in / row.id_in)
    grav = rho_m / 144.0
    fric = f * rho_m * v_m * v_m / (2.0 * G_C * d_ft) / 144.0
    e_k = rho_m * v_m * row.v_sg / (G_C * p_psia * 144.0)
    if e_k < 1.0:
        dpdz = (grav + fric) / (1.0 - e_k)
        evaluable, note = True, ""
    else:
        dpdz, evaluable = None, False
        note = (f"acceleration term E_k = {e_k:.3f} is at or above 1 at {p_psia:g} psia: the "
                "homogeneous (grav + fric)/(1 - E_k) form is singular there")
    return Point(row=row, alpha_g=alpha, h_l_pred=1.0 - alpha, regime_pred=hd.regime,
                 rho_g=rho_g, rho_m=rho_m, mu_m=mu_m, v_m=v_m, re=re, f=f,
                 grav_psi_ft=grav, fric_psi_ft=fric, e_k=e_k, dpdz_pred_psi_ft=dpdz,
                 evaluable=evaluable, note=note)


def evaluate_all(rows: Sequence[Row], **kw) -> list[Point]:
    return [evaluate(r, **kw) for r in rows]


def _mae(values: Sequence[float]) -> float | None:
    vals = [abs(v) for v in values if v is not None]
    return sum(vals) / len(vals) if vals else None


def _within(values: Sequence[float], band: float) -> float | None:
    vals = [v for v in values if v is not None]
    if not vals:
        return None
    return sum(1 for v in vals if abs(v) <= band) / len(vals)


def summarise(points: Sequence[Point], holdup_runs: set[int] | None = None) -> dict[str, Any]:
    """Mean absolute error and the within-20% fraction, overall and split.

    ``holdup_runs`` restricts the HOLDUP statistics to those run numbers, leaving the
    gradient statistics over everything. That is how the consistency screen is applied
    (docs/validation/G2-consistency.md): 39 of the 93 reported holdups contradict the
    gradient reported for the same run by more than the run's own stated uncertainty, and
    the model cannot be graded against a number its own source contradicts. Nothing is
    tuned to either column; the failing rows are simply not scored on holdup.
    """
    out: dict[str, Any] = {}

    def block(sel: Sequence[Point]) -> dict[str, Any]:
        h = [p.holdup_error for p in sel
             if p.holdup_error is not None
             and (holdup_runs is None or p.row.run in holdup_runs)]
        g = [p.gradient_error for p in sel if p.gradient_error is not None]
        return {
            "n": len(sel),
            "n_holdup": len(h), "holdup_mae": _mae(h), "holdup_within_20pct": _within(h, 0.20),
            "n_gradient": len(g), "gradient_mae": _mae(g), "gradient_within_20pct": _within(g, 0.20),
            "n_not_evaluable": sum(1 for p in sel if not p.evaluable),
        }

    out["all"] = block(points)
    out["by_diameter"] = {
        nid: block([p for p in points if p.row.nominal_id_m == nid])
        for nid in sorted({p.row.nominal_id_m for p in points})
    }
    out["by_observed_regime"] = {
        reg: block([p for p in points if p.row.obs_regime == reg])
        for reg in sorted({p.row.obs_regime for p in points if p.row.obs_regime})
    }
    low = [p for p in points if p.row.slip_ratio < 1.0]
    out["slip_below_1"] = block(low)
    return out


def pressure_sensitivity(rows: Sequence[Row], p_lo: float = REF_PRESSURE_PSIA,
                         p_hi: float = 16.0) -> dict[str, Any]:
    """How much the predicted gradient moves if the assumed pressure were ``p_hi``
    instead of ``p_lo``. Computed ONCE over the whole set, not per row."""
    a = evaluate_all(rows, p_psia=p_lo)
    b = evaluate_all(rows, p_psia=p_hi)
    moves = []
    for pa, pb in zip(a, b):
        if pa.dpdz_pred_psi_ft and pb.dpdz_pred_psi_ft:
            moves.append((pb.dpdz_pred_psi_ft - pa.dpdz_pred_psi_ft) / pa.dpdz_pred_psi_ft)
    sa, sb = summarise(a), summarise(b)
    return {
        "p_lo_psia": p_lo, "p_hi_psia": p_hi,
        "n_compared": len(moves),
        "mean_relative_move": sum(moves) / len(moves) if moves else None,
        "max_relative_move": max(moves, key=abs) if moves else None,
        "gradient_mae_at_p_lo": sa["all"]["gradient_mae"],
        "gradient_mae_at_p_hi": sb["all"]["gradient_mae"],
        "not_evaluable_at_p_lo": sa["all"]["n_not_evaluable"],
        "not_evaluable_at_p_hi": sb["all"]["n_not_evaluable"],
    }


# --- flow regime ---------------------------------------------------------------------

def normalise_observed_regime(label: str) -> str:
    """LSU writes Bubble and Bubbly for the same thing, and uses slashes for transitions.
    Mapped onto the closure's own vocabulary; a transition keeps both names."""
    s = label.strip().lower().replace("bubble", "bubbly")
    return {"": "", "slug/churn": "slug/churn", "churn/annular": "churn/annular"}.get(s, s)


def regime_confusion(points: Sequence[Point]) -> dict[tuple[str, str], int]:
    """(observed, predicted) -> count, over the rows that report a regime."""
    table: dict[tuple[str, str], int] = {}
    for p in points:
        obs = normalise_observed_regime(p.row.obs_regime)
        if not obs:
            continue
        key = (obs, p.regime_pred)
        table[key] = table.get(key, 0) + 1
    return table


# --- data consistency screen (step 2b) ------------------------------------------------

# BOEM M15PC00007 Table 4, p.34: reported measurement uncertainty per test section.
UNCERTAINTY = {          # nominal ID (m) -> (dp/dz psi/ft, H_l absolute)
    "0.10": (0.040, 0.19),   # the 3.83 in section
    "0.20": (0.006, 0.03),   # the 7.83 in section
    "0.30": (0.020, 0.05),   # the 11.7 in section
}


@dataclass
class Consistency:
    """One row's two reported columns checked against each other.

    The reported gradient is total. Strip the friction and acceleration terms from it,
    using the closure's own mixture velocity, and what is left is hydrostatic, which fixes
    the liquid holdup. That implied holdup is compared with the holdup the same row
    reports. Neither column is adjusted; this only asks whether they agree.
    """
    row: Row
    h_l_reported: float
    h_l_implied: float
    dpdz_reported_psi_ft: float
    fric_psi_ft: float
    accel_psi_ft: float
    hydrostatic_psi_ft: float
    v_m: float
    tol_h_l: float           # combined uncertainty on the difference
    tol_from_h_l: float
    tol_from_dpdz: float

    @property
    def difference(self) -> float:
        """Implied minus reported. Negative means the gradient is too small for the
        holdup the row claims."""
        return self.h_l_implied - self.h_l_reported

    @property
    def within_uncertainty(self) -> bool:
        return abs(self.difference) <= self.tol_h_l


def consistency(rows: Sequence[Row], p_psia: float = REF_PRESSURE_PSIA,
                t_degf: float = REF_TEMPERATURE_DEGF) -> list[Consistency]:
    """The screen, over the rows that report a holdup.

    H_l_implied = (dp/dz - dp/dz_friction - dp/dz_accel) / (rho_l g)

    with rho_l g in field units = rho_l / 144 psi/ft per unit holdup. The gas contributes
    alpha rho_g to the real mixture density, which is under 0.15% of rho_l here, and is
    dropped as the formula above drops it.

    The friction and acceleration terms are evaluated at the closure's mixture state, which
    is the only self-consistent choice: the reported holdup is what is being tested, so it
    cannot also be the input that sets those terms.
    """
    out: list[Consistency] = []
    rho_l_grad = WATER_RHO_LBM_FT3 / 144.0     # psi/ft per unit liquid holdup
    for row in rows:
        if row.h_l is None:
            continue
        pt = evaluate(row, p_psia=p_psia, t_degf=t_degf)
        # the acceleration term as a gradient, from the same homogeneous form the gate uses
        accel = pt.e_k * (pt.dpdz_pred_psi_ft if pt.dpdz_pred_psi_ft is not None else 0.0)
        hydro = row.dpdz_psi_ft - pt.fric_psi_ft - accel
        d_dpdz, d_hl = UNCERTAINTY[row.nominal_id_m]
        tol_from_dpdz = d_dpdz / rho_l_grad
        tol = math.sqrt(d_hl * d_hl + tol_from_dpdz * tol_from_dpdz)
        out.append(Consistency(
            row=row, h_l_reported=row.h_l, h_l_implied=hydro / rho_l_grad,
            dpdz_reported_psi_ft=row.dpdz_psi_ft, fric_psi_ft=pt.fric_psi_ft,
            accel_psi_ft=accel, hydrostatic_psi_ft=hydro, v_m=pt.v_m,
            tol_h_l=tol, tol_from_h_l=d_hl, tol_from_dpdz=tol_from_dpdz,
        ))
    return out


def consistency_summary(cons: Sequence[Consistency]) -> dict[str, Any]:
    """Distribution of the difference, and the failure counts, split two ways."""
    def block(sel: Sequence[Consistency]) -> dict[str, Any]:
        if not sel:
            return {"n": 0}
        d = sorted(c.difference for c in sel)
        n = len(d)
        return {
            "n": n,
            "mean": sum(d) / n,
            "median": d[n // 2] if n % 2 else 0.5 * (d[n // 2 - 1] + d[n // 2]),
            "min": d[0], "max": d[-1],
            "n_fail": sum(1 for c in sel if not c.within_uncertainty),
            "frac_fail": sum(1 for c in sel if not c.within_uncertainty) / n,
            "n_negative": sum(1 for c in sel if c.difference < 0.0),
        }

    vm_bins = [(0.0, 2.0), (2.0, 5.0), (5.0, 15.0), (15.0, 1e9)]
    return {
        "all": block(cons),
        "by_diameter": {k: block([c for c in cons if c.row.nominal_id_m == k])
                        for k in sorted({c.row.nominal_id_m for c in cons})},
        "by_mixture_velocity": {
            f"{lo:g}-{hi:g} ft/s" if hi < 1e8 else f">{lo:g} ft/s":
                block([c for c in cons if lo <= c.v_m < hi])
            for lo, hi in vm_bins
        },
    }


def screened_rows(cons: Sequence[Consistency]) -> set[int]:
    """Run numbers whose two reported columns agree inside the measurement uncertainty."""
    return {c.row.run for c in cons if c.within_uncertainty}


def implied_gas_velocity_ratio(row: Row) -> float | None:
    """How fast the gas would have to move in situ for the REPORTED holdup to be true,
    against what drift flux allows: (v_sg / alpha_reported) / (C0 v_m + v_d).

    A purely kinematic check on the holdup column, independent of the gradient column and
    of any pressure assumption. C0 = 1.2 and v_d = 0.8 ft/s are the bubbly-flow values;
    the test only asks whether a row is off by a factor, not by a few per cent, so the
    exact coefficients do not matter. Ratios near 1 are normal. A ratio of 20 means the
    reported holdup cannot be a measurement of that run.
    """
    if row.h_l is None:
        return None
    alpha = 1.0 - row.h_l
    if alpha <= 0.0:
        return None
    return (row.v_sg / alpha) / (1.2 * (row.v_sg + row.v_sl) + 0.8)
