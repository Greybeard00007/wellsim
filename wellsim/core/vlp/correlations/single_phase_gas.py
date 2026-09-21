"""Single-phase gas pressure gradient (spec 4.3, correlation 1).

Steady one-dimensional momentum balance for a gas of constant mass flux G = w / A
along measured depth x (positive downward, flow upward):

    dp/dx = (grav + fric) / (1 - Ma^2)

    grav = rho sin(theta) / 144                        psi/ft
    fric = f rho v^2 / (2 g_c d) / 144                 psi/ft
    Ma^2 = v^2 / c^2,  c^2 = k g_c (dp/drho)_T * 144   (see wellsim.core.exit)

The 1/(1 - Ma^2) factor is the acceleration (kinetic energy) term: rho v dv/dx with
G constant becomes -(G^2/rho^2) drho/dx, and drho/dx = (drho/dp) dp/dx along the
flow. The density derivative is taken along an isentropic path (k times the
isothermal derivative) so that the singularity of the integrator coincides with the
Mach 1 choke criterion at the exit. The contribution of the prescribed temperature
gradient to drho/dx is dropped: with dT/dx of order 0.01 degF/ft it is below
1e-3 psi/ft even at Mach 0.9.

Cullender and Smith (1956) drop the acceleration term entirely; at ordinary gas-well
velocities Ma^2 is below 1e-3 and the two agree, which is the basis of the G1 check
in tests/test_vlp_gas.py.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

from wellsim.core.exit import G_C, sonic_velocity
from wellsim.core.friction import darcy_friction_factor, reynolds_number

if TYPE_CHECKING:
    from wellsim.core.geometry import FlowSegment
    from wellsim.core.pvt.base import PVTModel

__all__ = ["NAME", "GasGradient", "gas_gradient"]

NAME = "single_phase_gas"


@dataclass(frozen=True, slots=True)
class GasGradient:
    p: float
    t: float
    rho: float  # lbm/ft3
    v: float  # ft/s
    mu: float  # cp
    re: float
    f: float  # Moody
    c: float  # sonic velocity, ft/s
    mach: float
    grav: float  # psi/ft
    fric: float  # psi/ft

    @property
    def ek(self) -> float:
        """Acceleration (kinetic energy) factor Ma^2; dp/dx = (grav + fric) / (1 - ek)."""
        return self.mach * self.mach

    @property
    def dpdx(self) -> float:
        """Total gradient along MD, psi/ft, positive downward. Infinite at Mach 1."""
        return (self.grav + self.fric) / (1.0 - self.ek)


def gas_gradient(
    pvt: "PVTModel", p: float, t: float, w: float, seg: "FlowSegment", k: float | None = None
) -> GasGradient:
    """Gradient terms at (p, t) for mass rate ``w`` (lbm/s) in segment ``seg``. ``k`` None
    means the PVT model's ideal-gas cp0/cv0 at ``t``."""
    st = pvt.state(p, t)
    rho, mu = st.rho_g, st.mu_g
    v = w / (rho * seg.area)
    d = seg.d_ft
    re = reynolds_number(rho, v, d, mu)
    f = darcy_friction_factor(re, seg.rel_rough)
    c = sonic_velocity(pvt, p, t, k, state=st)  # reuses the Z solve in st
    grav = rho * seg.sin_theta / 144.0
    fric = f * rho * v * v / (2.0 * G_C * d) / 144.0
    return GasGradient(p=p, t=t, rho=rho, v=v, mu=mu, re=re, f=f, c=c, mach=v / c, grav=grav, fric=fric)
