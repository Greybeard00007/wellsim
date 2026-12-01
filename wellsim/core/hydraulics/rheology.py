"""Drilling-fluid rheology (D2): the Herschel-Bulkley law and its fit from viscometer readings.

    tau = tau_y + K gamma^n          for |tau| > tau_y      (gamma the shear rate, 1/s)
    gamma = 0                        for |tau| <= tau_y     (the plug)

Bingham plastic (n = 1, K = PV) and power law (tau_y = 0) are special cases, and Newtonian
is both. Stresses are carried in lbf/100 ft2, the unit a viscometer dial reports, and
converted to lbf/ft2 only inside the flow solutions.

Fit from Fann (coaxial-cylinder) readings, the API RP 13D (2010) style three-point fit
(MEMORY form, NEEDS HAND CHECK against the RP):

    tau_y = 2 theta_3 - theta_6     (the low-shear-rate yield stress, floored at 0)
    n     = 3.32 log10[(theta_600 - tau_y) / (theta_300 - tau_y)]
    K     = (theta_300 - tau_y) / 511^n          lbf s^n / 100 ft2

with the dial reading taken as the stress in lbf/100 ft2 and the 300 rpm shear rate as 511
1/s (rpm x 1.7023, MEMORY). A least-squares fit over every reading is also provided
(COMPUTED: minimises the squared stress residual for a given tau_y, scanning tau_y); its
residual is reported so a poor fit is visible.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

__all__ = ["HerschelBulkley", "RPM_TO_PER_S", "CP_TO_LBF_S_PER_100FT2", "fit_api", "fit_least_squares"]

RPM_TO_PER_S = 1.7023  # Fann 35 R1B1 geometry, MEMORY
CP_TO_LBF_S_PER_100FT2 = 2.0885434e-3  # 1 cp = 2.0885434e-5 lbf s / ft2 (exact conversion)


@dataclass(frozen=True)
class HerschelBulkley:
    tau_y: float  # lbf/100 ft2
    k: float  # lbf s^n / 100 ft2
    n: float
    source: str = ""
    fit_rms: float | None = None  # lbf/100 ft2, when fitted to readings

    def __post_init__(self):
        if self.tau_y < 0.0 or self.k <= 0.0 or not (0.05 <= self.n <= 1.5):
            raise ValueError(f"unphysical Herschel-Bulkley parameters tau_y {self.tau_y}, K {self.k}, n {self.n}")

    @classmethod
    def newtonian(cls, mu_cp: float) -> "HerschelBulkley":
        return cls(0.0, mu_cp * CP_TO_LBF_S_PER_100FT2, 1.0, "newtonian")

    @classmethod
    def bingham(cls, pv_cp: float, yp: float) -> "HerschelBulkley":
        """PV in cp, YP in lbf/100 ft2."""
        return cls(yp, pv_cp * CP_TO_LBF_S_PER_100FT2, 1.0, "bingham")

    def stress(self, gamma: float) -> float:
        """lbf/100 ft2 at shear rate gamma (1/s), gamma >= 0."""
        return self.tau_y + self.k * gamma ** self.n

    def dial(self, rpm: float) -> float:
        return self.stress(rpm * RPM_TO_PER_S)

    # SI-free field units for the flow solutions
    @property
    def tau_y_psf(self) -> float:
        return self.tau_y / 100.0

    @property
    def k_psf(self) -> float:
        return self.k / 100.0

    def describe(self) -> str:
        return f"Herschel-Bulkley tau_y {self.tau_y:.3g} lbf/100ft2, K {self.k:.4g} lbf s^n/100ft2, n {self.n:.3f}"


def fit_api(readings: dict[float, float]) -> HerschelBulkley:
    """The three-point fit above. ``readings`` maps rpm -> dial; needs 600, 300, 6 and 3."""
    try:
        r600, r300, r6, r3 = (float(readings[k]) for k in (600, 300, 6, 3))
    except KeyError as e:
        raise ValueError(f"the API fit needs the 600, 300, 6 and 3 rpm readings (missing {e})") from None
    tau_y = max(2.0 * r3 - r6, 0.0)
    if not (r600 > r300 > tau_y):
        raise ValueError(f"readings not increasing above the yield stress: 600 {r600}, 300 {r300}, tau_y {tau_y}")
    n = 3.32 * math.log10((r600 - tau_y) / (r300 - tau_y))
    k = (r300 - tau_y) / (300.0 * RPM_TO_PER_S) ** n
    hb = HerschelBulkley(tau_y, k, n, "api_three_point")
    rms = math.sqrt(sum((hb.dial(rpm) - th) ** 2 for rpm, th in readings.items()) / len(readings))
    return HerschelBulkley(tau_y, k, n, "api_three_point", rms)


def fit_least_squares(readings: dict[float, float]) -> HerschelBulkley:
    """Least squares on stress over all readings (at least three). For a fixed tau_y the
    log-linear fit gives n and K; tau_y is scanned from 0 to just under the lowest reading
    and refined by golden section on the residual. COMPUTED."""
    pts = sorted((float(r) * RPM_TO_PER_S, float(t)) for r, t in readings.items() if r > 0)
    if len(pts) < 3:
        raise ValueError("a least-squares fit needs at least three readings")
    t_min = min(t for _, t in pts)

    def fit_for(ty):
        xs, ys = [], []
        for g, t in pts:
            if t - ty <= 0.0:
                return None
            xs.append(math.log(g))
            ys.append(math.log(t - ty))
        m = len(xs)
        mx, my = sum(xs) / m, sum(ys) / m
        sxx = sum((x - mx) ** 2 for x in xs)
        n = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
        k = math.exp(my - n * mx)
        res = math.sqrt(sum((ty + k * g ** n - t) ** 2 for g, t in pts) / m)
        return res, k, n

    grid = [t_min * i / 40.0 for i in range(40)]
    scored = [(fit_for(ty), ty) for ty in grid]
    scored = [(s, ty) for s, ty in scored if s is not None and 0.05 <= s[2] <= 1.5]
    if not scored:
        raise ValueError("no Herschel-Bulkley fit with 0.05 <= n <= 1.5 matches these readings")
    best_i = min(range(len(scored)), key=lambda i: scored[i][0][0])
    a = scored[max(best_i - 1, 0)][1]
    b = scored[min(best_i + 1, len(scored) - 1)][1]
    gr = (math.sqrt(5.0) - 1.0) / 2.0

    def res(ty):
        s = fit_for(ty)
        return math.inf if s is None or not (0.05 <= s[2] <= 1.5) else s[0]

    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, fd = res(c), res(d)
    for _ in range(60):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = res(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = res(d)
    ty = c if fc < fd else d
    r, k, n = fit_for(ty)
    best = scored[best_i]
    if best[0][0] < r:
        (r, k, n), ty = best
    return HerschelBulkley(ty, k, n, "least_squares", r)
