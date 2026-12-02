# Drilling hydraulics, tripping and procedures: design record

Decided 1 Dec 2026 (owner, chat). wellsim grows from a blowout / dynamic-kill tool into a
well-design and well-operations system on ONE well model and ONE UI.

## Owner decisions

1. **Home: inside wellsim.** Useful code from `well_control_calcs` (Bingham / power-law
   rheology, kill-planner procedures) and `kill_sheet` (Burkhardt trip-speed sheet) is reused
   only where it meets wellsim's provenance rules; nothing is imported unverified.
2. **First capability: swab / surge and the pump-out-of-hole decision**, then backreaming,
   then the procedure generator, then transient surge and kick tolerance.
3. **Procedures as PDF and Word (.docx).**

## Scope by phase

| Phase | Deliverable | Basis |
|---|---|---|
| D1 | `drilling` case block: mud (viscometer readings), pore / fracture window by TVD, drillstring and BHA with tool joints, bit and float, trip settings | inputs only |
| D2 | Hydraulics engine: Herschel-Bulkley fit from Fann readings; laminar slot (annulus) and pipe flow solved EXACTLY from the momentum balance with a moving wall; turbulent friction on the generalised Reynolds number | derivation (COMPUTED) for laminar; turbulence correlation MEMORY until checked |
| D3 | Steady-state swab / surge along the string, closed or open end, pumps on or off; trip-speed schedule stand by stand against pore + trip margin and fracture - margin over the whole open hole; pump-out decision and pump-rate window | built on D2 |
| D4 | Backreaming: pump + pull + rotate; rotation correction and cuttings-load indicators, labelled empirical | MEMORY correlations, flagged |
| D5 | Procedure generator: PDF and Word, cover, well data, assumptions, trip and pump-out schedules, kill pump schedule, charts, sign-off | formatting |
| D6 | Transient surge (compressibility, pipe elasticity, inertia) and kick tolerance (gas migration) | later |

## Modelling choices recorded now

- Laminar flow is solved from the equations, not from a correlation: in the slot
  representation of the annulus (width pi (D_o + D_i)/2, gap (D_o - D_i)/2) the shear stress is
  linear across the gap, tau = tau_0 - G y, and the Herschel-Bulkley law integrates in closed
  form, so the velocity profile, the clinging effect of the moving pipe and the plug are all
  exact for that geometry. The pipe bore is the same in cylindrical form. Eccentricity and the
  slot approximation's error at small diameter ratios are corrections on top, stated.
- Swab / surge is steady state: the mud is incompressible, the pipe rigid, no inertia. The
  peak-to-average pipe speed factor (default 1.5) is an input and is warned when defaulted.
- Every assumption is a warning on the result, exactly as in the blowout solver.

## Status (1 Dec 2026)

- D1, D2, D3, D5: done (commit 0ea738e).
- D4 backreaming: done. Concentric helical laminar flow solved exactly (Newtonian decoupling
  checked), cuttings slip by sphere drag with the transport ratio, cuttings-load sensitivity,
  four downhole states per depth, a Backreaming page and a backreaming procedure. The field
  rise of ECD with rotation is an optional MEASURED input, never modelled from nothing.
- D4b eccentricity: done. Narrow-gap strip solution with the exact slot flow per strip (Newtonian
  1/(1 + 1.5 e^2) checked), global value with per-component overrides, laminar only. On the
  example it flips the pump-out decision at e = 0.5: the input matters and concentric is the
  warned default.
- Next candidates: a cuttings-bed model for deviated hole,
  transient surge, kick tolerance, and a swab/surge validation dataset.
- Q1 (minimum curvature, caliper, schematic, pressure window) and Q2 (downhole mud density and
  rheology vs pressure and temperature) done 1 Dec 2026. Next: calibration to measured data,
  validation gates (API RP 13D, Burkhardt), transient surge, cuttings beds, kick tolerance.
- Q3 (transient surge) and Q3b (trip schedule checked against it) done 1 Dec 2026.
- Q4 kick tolerance done 2 Dec 2026 (`core/kick_tolerance.py`, Kick tolerance page, PDF/Word
  sheet). Single real-gas bubble (DAK z, static geothermal temperature) taken at the bit at the
  stated intensity over the static mud column, shut in, then moved up the actual annulus at
  constant bottomhole pressure; every open-hole point (shoe at the LOT/FIT, window elsewhere,
  optional surface rating) checked at shut-in and at every gas position (exact positions with the
  gas top at each check point and annulus boundary, plus a 40-position sweep). Pit gain found by
  a proven mass bracket (0.2%). Reports the shut-in-only limit beside it, SIDPP, SICP at the limit,
  MAASP and the largest intensity for a vanishing kick; curves against intensity and through the
  section. When the gas column alone keeps the open hole below fracture the result says "not
  limited by the open hole" instead of reporting the annulus volume as a tolerance. Not modelled:
  gas solubility in oil-based mud, a dispersed influx, annular friction while circulating
  (left out: conservative), the wait-and-weight method (kill mud reaching the annulus).
- Q5 gel breaking done 2 Dec 2026 (`core/hydraulics/gel.py`, Gel breaking page, PDF/Word gel sheet,
  gel steps in the trip procedure). Gel strength from the 10-s / 10-min / 30-min readings, linear in
  log time (extrapolated past the last reading, flagged). Force balance dp = tau L / (300 gap) over the
  annulus above each open-hole point (bore + annulus for the standpipe), eccentric widest strip
  1/(1 + e), open end bounded by the bore. Checks the first pull and run after the slips time and
  breaking circulation after the static time at every station, and gives the longest safe pause by
  inverting the gel law exactly. drilling_hpht: the first pull on bottom after 2 min swabs below the
  trip margin (longest pause 17 s). Not modelled: gels at downhole temperature, the float opening
  pressure, the start's water hammer (transient model).
- Q6 drillstring stretch done 2 Dec 2026 (`core/hydraulics/string_dynamics.py`, coupled into
  `transient.simulate`, on by default: `drilling.string_dynamics`). The string is an elastic rod
  (steel stiffness, steel plus bore-mud mass) solved by characteristics on a travel-time grid; the
  block drives the top. Node loads: mud drag on the pipe wall (exact laminar slot wall stress),
  annulus pressure on shoulders and the closed bit (solved implicitly with the fluid: an explicit lag
  pumped energy into the string's ringing and blew up), and soft-string Coulomb wall friction with
  stick-slip. Every fluid node sees its local pipe speed. Findings: on the vertical example the bit
  overshoots the block by 32% during the 3 s ramp (string period 3.4 s) but the BHP swab moves by 1%;
  on the deviated example wall friction holds the bit until about 80,000 lbf of overpull and it then
  lurches to 1.73 times the block speed, so the swab peak is 8.8% ABOVE the rigid string's (-136.8 vs
  -125.7 psi). Time-step check: 0.42% (100 travel-time cells minimum; 40 gave 0.67%). The Q3
  statement that a rigid string is conservative was wrong and is withdrawn.
