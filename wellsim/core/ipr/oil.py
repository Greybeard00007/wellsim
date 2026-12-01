"""Oil inflow (M4-3): straight-line PI above the bubble point, Vogel below it.

    J = k h / (141.2 B_o mu_o [ln(r_e/r_w) - 0.75 + s])       stb/d/psi (pseudo-steady radial)
    q_o = J (p_r - p_wf)                                        p_wf >= p_b
    q_o = J (p_r - p_b) + (J p_b / 1.8) [1 - 0.2 (p_wf/p_b) - 0.8 (p_wf/p_b)^2]   p_wf < p_b

with p_b = min(p_b(T_res), p_r), so a saturated reservoir is plain Vogel with
q_max = J p_r / 1.8. B_o and mu_o are taken at reservoir pressure and temperature (the
undersaturated values when p_r > p_b), stated on the result. Skin is the mechanical skin
scaled by h/h_p plus the Papatzacos partial-penetration pseudo-skin, exactly as the gas IPR
builds it. Non-Darcy flow is neglected for oil (stated). A user productivity index replaces
the Darcy J and the note says so.

Sources: the 141.2 field constant and the -0.75 pseudo-steady term (MEMORY, standard field
form; the gas IPR's 1422 T constant is its gas counterpart); Vogel, J.V. (1968) "Inflow
Performance Relationships for Solution-Gas Drive Wells", JPT 20(1) 83-92 (MEMORY form);
the composite form above p_b is the standard combination (MEMORY). NEEDS HAND CHECK.
Water and gas follow the oil: q_w = q_o WC / (1 - WC) at the stock-tank water cut and
q_g = q_o R_p (the producing GOR), plus the gas the water carries.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from wellsim.core.ipr.partial_penetration import papatzacos_skin

__all__ = ["OilIPR", "DARCY_OIL_CONSTANT"]

DARCY_OIL_CONSTANT = 141.2  # field units, MEMORY


@dataclass
class OilIPR:
    pvt: object  # BlackOilPVT
    p_res: float
    t_res: float
    k: float
    h: float
    r_e: float
    r_w: float
    skin: float = 0.0
    h_p: float | None = None
    h_1: float = 0.0
    kv_kh: float | None = None
    productivity_index: float | None = None

    def __post_init__(self) -> None:
        if self.h_p is None:
            self.h_p = self.h
        self.h_pd = self.h_p / self.h
        self.kv_kh_defaulted = False
        if self.h_p < self.h:
            if self.kv_kh is None:
                self.kv_kh = 0.1
                self.kv_kh_defaulted = True
            self.s_pp = papatzacos_skin(self.h, self.h_p, self.h_1, self.r_w, self.kv_kh)
        else:
            self.s_pp = 0.0
        self.s_mech = (self.h / self.h_p) * self.skin
        self.s_total = self.s_pp + self.s_mech
        self.geom = math.log(self.r_e / self.r_w) - 0.75 + self.s_total
        bo = self.pvt
        self.pb = min(bo.bubble_point(self.t_res), self.p_res)
        self.bo_res = bo.bo(self.p_res, self.t_res)
        self.mu_res = bo.oil_viscosity(self.p_res, self.t_res)
        if self.productivity_index is not None:
            self.j = float(self.productivity_index)
            self.j_source = "user"
        else:
            if self.geom <= 0.0:
                raise ValueError(f"oil IPR geometry term ln(re/rw) - 0.75 + s = {self.geom:.3f} is not positive")
            self.j = self.k * self.h / (DARCY_OIL_CONSTANT * self.bo_res * self.mu_res * self.geom)
            self.j_source = "darcy"
        self.q_b = self.j * (self.p_res - self.pb)
        self.q_max = self.q_b + self.j * self.pb / 1.8

    def rate(self, p_wf: float) -> float:
        """Oil rate, stb/d, at a flowing sandface pressure; 0 at or above p_r."""
        if p_wf >= self.p_res:
            return 0.0
        p_wf = max(p_wf, 0.0)
        if p_wf >= self.pb:
            return self.j * (self.p_res - p_wf)
        x = p_wf / self.pb
        return self.q_b + self.j * self.pb / 1.8 * (1.0 - 0.2 * x - 0.8 * x * x)

    def water_rate(self, q_o: float) -> float:
        wc = self.pvt.water_cut
        return q_o * wc / (1.0 - wc)

    def aof(self) -> float:
        return self.q_max

    def cap_active(self, p_wf: float) -> bool:
        return False

    def describe(self) -> dict:
        return {
            "model": "oil_pi_vogel",
            "productivity_index_stbd_psi": self.j,
            "j_source": self.j_source,
            "bubble_point_psia": self.pb,
            "bo_at_p_res": self.bo_res,
            "mu_o_at_p_res_cp": self.mu_res,
            "skin": self.skin,
            "skin_mechanical_scaled": self.s_mech,
            "skin_partial_penetration": self.s_pp,
            "skin_total": self.s_total,
            "h_pd": self.h_pd,
            "kv_kh": self.kv_kh,
            "kv_kh_defaulted": self.kv_kh_defaulted,
            "geometry_term": self.geom,
            "q_b_stbd": self.q_b,
            "q_max_stbd": self.q_max,
            "non_darcy": False,
        }
