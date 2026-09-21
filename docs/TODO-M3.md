# Carried into M3

Physics deferred during M2, in priority order. Each item names the warning the solver
emits today so the placeholder can be retired when the item lands.

## 1. Partial-penetration skin (done, M2.5-1)

Papatzacos (1987, SPE-13956-PA) pseudo-skin in `core/ipr/partial_penetration.py` from
`exposed_interval` (h_p), `exposed_top_offset` (h_1) and `kv_kh`; mechanical skin scaled
by h/h_p; D keeps h_p^2. The "skin is not applied" warning is retired; the result carries
a note with s_pp, h_pD and kv/kh, a warning when kv_kh is defaulted to 0.1, and a warning
when h_pD < 0.05. Formula VERIFIED against Lu et al. 2010 (see PROVENANCE.md). Still out of scope: deviated
(slanted) penetration through the pay; the pseudo-skin assumes a vertical well and a
horizontal open interval measured along the zone thickness.

## 2. Temperature: adiabatic total-enthalpy balance along the march

Step 3a (M2.5-3a) is done: analytic DAK partials, a single Z solve per gradient with
(dp/drho)_T = (RT/M)(Z + r dZ/dr) on the PVT state, and `core/pvt/real_gas_thermo.py`
with h_dep, h(T,p), cp_real, cv_real, mu_JT, adiabatic sound speed and an isenthalpic
throttle. DAK warns below Tpr 1.05. Validation against NIST methane is run but not
pinned (PROVENANCE.md); the energy equation itself is not in the march yet and k0 still
feeds the sonic velocity there.

The linear profile (spec 4.4) fixes the exit temperature by hand, defaults it to reservoir
temperature minus 10 degF, and ignores expansion cooling. At blowout rates the gas
expands through thousands of psi in seconds, so the first real temperature model should be
an energy balance marched with the pressure:

    d(h + v^2 / 2 g_c + g z / g_c) = 0 per unit mass (adiabatic),

with real-gas enthalpy h(p, T) from the PVT model (ideal-gas cp plus the departure from
the same Z equation), the kinetic term from the march velocity and the potential term
from sin(theta). This gives Joule-Thomson cooling and the kinetic-energy temperature drop
at the exit without any heat-transfer input. Formation heat exchange is second-order at
blowout rates; Hasan-Kabir steady-state heat transfer is a later addition on top of this
balance, not a prerequisite. Retire the "default exit temperature is the warm end" warning
when the balance is the default.

Sensitivity that motivates it (dry_gas_vertical, exit temperature 250 to 60 degF):
rate +6%, flowing BHP -3%, choked exit pressure -9%.

## Also open

- Default non-Darcy beta correlation (spec open question 2); Jones is the placeholder.
- Done (M2.5-2): cp/cv for the sonic velocity is the ideal-gas cp0(T)/cv0(T) of a
  gravity pseudo-composition (`core/pvt/heat_capacity.py`, NIST WebBook data), at local
  temperature; `Exit.k_override` reproduces the old constant 1.28. `delta_h0` (analytic
  integral of cp0) is ready for the enthalpy balance above.
- Real-gas isentropic exponent at internal chokes (high pressure) is not modelled; k0 is
  ideal-gas and the sonic velocity pairs it with the real-gas isothermal (dp/drho)_T.
  The departure-function correction belongs with the real-gas enthalpy in item 2.
- Restriction contraction loss at an `exit_id` or a choked internal narrowing (spec 9.4).
- Hand checks listed at the end of `docs/PROVENANCE.md`.
