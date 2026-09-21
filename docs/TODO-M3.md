# Carried into M3

Physics deferred during M2, in priority order. Each item names the warning the solver
emits today so the placeholder can be retired when the item lands.

## 1. Partial-penetration skin

When `reservoir.exposed_interval` is shorter than `net_pay` the exposed interval enters
only the non-Darcy D term (through h_p^2). No mechanical partial-penetration skin is added,
so the rate is overstated. Implement the Brons-Marting or Odeh (1980) skin for the
top-of-reservoir scenario (spec 4.2), add it to the IPR geometry term, and retire the
"partial-penetration skin is not applied" warning.

## 2. Temperature: adiabatic total-enthalpy balance along the march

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
- cp/cv for the sonic velocity is a constant 1.28; replace with an ideal-gas heat capacity
  correlation once the enthalpy model above exists (same cp).
- Restriction contraction loss at an `exit_id` or a choked internal narrowing (spec 9.4).
- Hand checks listed at the end of `docs/PROVENANCE.md`.
