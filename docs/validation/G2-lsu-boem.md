# Gate G2: LSU/BOEM large-diameter two-phase data

Target (spec section 7): match LSU's reported error for the same correlation. No gate
test exists yet; the data are not in hand. This page lists what a test needs from each
case so that the extraction can be done in one pass when the reports are read.

Sources (validation library 1.1, 1.2, 1.4):

- Waltrich et al., LSU for BOEM (2016), *Experimental Investigation of Two-Phase Flows in
  Large-Diameter Pipes and Evaluation of Flow Models Applied to Worst-Case-Discharge
  Calculations*, contract M15PC00007 (boem.gov).
- Teles, Waltrich et al., LSU for BOEM (2018), *Development and Improvement of Flow
  Models Applied to Multiphase Flows in Large-Diameter Pipes and High-Velocity Flows*,
  award M17PX00030 (boem.gov).
- LSU dissertation, drift-flux model for upward two-phase high-velocity flow in
  large-diameter pipes (repository.lsu.edu, gradschool_dissertations/5848).

## Fields a test needs from each case

Geometry (one row per test section):

| field | unit | notes |
|---|---|---|
| pipe inside diameter | in | large-diameter sections (6, 8, 12 in as reported) |
| test-section length | ft | between the pressure taps used for the gradient |
| inclination from horizontal | deg | vertical sections expected; confirm |
| roughness | in | as stated, or the material so a standard value can be tagged |
| pressure-tap positions | ft | needed if more than two taps |

Fluids:

| field | unit | notes |
|---|---|---|
| gas identity | - | air or natural gas; if air, the DAK PVT is not applicable and an air EOS row is needed |
| gas specific gravity or composition | - | |
| liquid identity | - | water, oil or a test liquid |
| liquid density | lbm/ft3 or ppg | at test temperature |
| liquid viscosity | cp | at test temperature |
| gas-liquid surface tension | dyne/cm | at test temperature |
| test temperature | degF | |

Rates and conditions (one row per run):

| field | unit | notes |
|---|---|---|
| gas rate | scf/min or Mscf/d | state the standard conditions used by LSU |
| liquid rate | gpm or stb/d | |
| superficial velocities | ft/s | as reported, to cross-check the rate conversion |
| inlet or reference pressure | psia | where the gradient starts |
| measured pressure gradient | psi/ft | or the pressures at the taps |
| measured liquid holdup | - | if available (quick-closing valves or tomography) |
| observed flow regime | - | as reported |

LSU's model comparison (to score against, per the G2 target):

| field | notes |
|---|---|
| correlations evaluated | Hagedorn-Brown, Duns-Ros, Beggs-Brill, Ansari, Hasan-Kabir, drift-flux variants, as listed |
| error statistic used | mean, absolute mean, standard deviation of relative error |
| reported error per correlation | the band the implementation must reproduce |
| any runs excluded by LSU | and why |

## How the test would run

For each run: build a case with the section geometry, the liquid block (rho_l, mu_l,
sigma, c_l), the reported gas and liquid rates and the reference pressure; call
`outflow_profile` (no inflow) over the tap spacing; compare the marched pressure
difference with the measured one; aggregate the relative errors and compare with LSU's
statistic for the drift-flux or Hasan-Kabir closure. Every extracted number gets a
PROVENANCE.md row tagged FETCHED with the page or table.

Open questions before the extraction:

- Whether LSU's air-water runs can be used at all with the DAK gas PVT (an air EOS or
  ideal-gas branch may be needed for the gas density and sound speed).
- Whether the reported gradients are total or frictional (some rigs subtract the
  hydrostatic head).
