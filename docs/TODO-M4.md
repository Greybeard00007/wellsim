# Carried into M4 and beyond

M3 (multiphase: holdup closure, two-phase march, gas-liquid nodal, dynamic kill) closed
22 Sep 2026. Items below are open; each names where the placeholder or gap lives.

## Earlier: inverse mode (done 22 Sep 2026)

Pulled ahead of M4 because M4 is gated on hand checks; inverse mode is a prerequisite
for Monte Carlo.

- Done: effective kh from an observed rate (the forward nodal operating point equals the
  observation; h, skin and p_r fixed; Brent in ln kh to 0.5% on q_g) and p_r from a
  shut-in wellhead pressure through a static real-gas column (`core/inverse.py`, the
  `observed` case block, `tests/test_inverse.py`). Each result carries dq_g/d(ln kh) and
  the kh range for q_g +/- 20% (elasticity about 0.3 on both examples: a 20% rate error
  is a factor 1.9 on kh).
- Open: no published inverse case (a field rate with a known kh) is wired in; q_l in
  'pi' mode is refused (J is coupled to the unknown pwf); the SIWHP inverse has no
  liquid leg and no afterflow model; inversion cost is 10 to 26 forward solves.

## Now: rw-1, relief-well hydraulics for the dynamic kill

One relief well: surface lines, a string on its own trajectory, an exit restriction (bit
TFA or an intersection loss coefficient), pump pressure and hydraulic horsepower at the
kill rate, a free-fall check, injection-temperature bounds, a pump schedule, and the pump
pressure carried through the mc-1 kill samples. Two relief wells (shared manifold, split
rate, or sequential intersection) are NOT in rw-1; they go on the deferred list below.

Test budget: the default suite is at 170 s (752 tests) after mc-1. rw-1's tests stay
fast -- the pump balance is closed-form arithmetic on top of the existing Colebrook
routine, so everything but the two kill searches (the injection-temperature bounds) is
sub-second, and those go under `-m slow`.

### rw-2 (22 Sep 2026): the relief-string arrival temperature

Done. The kill fluid's arrival temperature at z_inj now comes from Ramey (1962) for
downward single-phase flow, integrated along the relief string's own survey, instead of
being bracketed between the surface and geothermal temperatures. The U -> infinity limit
(no pipe, annulus or cement resistance) makes it an upper bound on arrival temperature,
not an estimate; the surface temperature is the lower bound, and both kill rates are
reported with the gap between them.

Open on rw-2, carried forward:

- The rw-2 temperature brackets, on ks-2 corrected rates: surface 60 degF gives 26.1604
  bbl/min, the Ramey arrival 82.83 degF gives 26.7735, and the geothermal 180 degF gives
  27.9771. So the rw-2 bracket is **2.34%** (surface to arrival) and the rw-1 bracket was
  **6.94%** (surface to geothermal), both under the project convention of dividing by the
  smaller value, which `gap_relative` on the result object now follows. The figures rw-2
  first reported, 0.99% and 5.27%, were measured with the pre-ks-2 search and are
  superseded. rw-2 still closes the bracket about threefold, but 2.34% is above the 1%
  search tolerance rather than at it, so rw-3 below is worth doing.
- The Hasan-Kabir time function f(t_D) as published is NOT continuous at t_D = 1.5: the
  short-time branch gives 0.87399 and the long-time branch 0.85265, a jump of 0.02134
  (2.44%). rw-2 implements both branches exactly as published and pins the jump rather
  than tuning a coefficient to close it. It is on the hand-check list below. The jump does
  not make the kill search jagged: t_D = alpha t / r_w^2 does not depend on rate, so f is a
  constant for a given case and A varies only through the mass rate.
- A finite U (pipe, annulus, cement) would turn the bound into an estimate.
- The blowing well stays adiabatic; rw-2 touched the relief string only.
- FIXED by ks-2 (22 Sep 2026), kept here for the record. `min_kill_rate` was not
  start-independent to its stated 1% tolerance. On rw_wgr at 12 ppg
  the same search at the same injection temperature returns 25.8774 bbl/min from a warm
  start below the root (q_start of none, 0 or 20 bbl/min, three runs agreeing to 0.005%)
  and 26.6278 bbl/min from a start above it (q_start 30), a 2.90% spread. The pattern
  repeats at the other injection temperature (2.67%). So the search converges cleanly from
  below and lands about 3% high from above, which is larger than the whole 0.99% arrival
  temperature bracket rw-2 just closed, and larger than the 1% tolerance the result is
  pinned at. Two consequences: the rw-2 bound gap is only meaningful because both runs
  approach from below (the arrival run warm-starts from the surface run), and the mc-1 kill
  chains warm-start from the previous sample q_k_min, which can be above or below the next
  sample answer. The likely cause is the confirmation loop at the end of `min_kill_rate`,
  which steps q_k up by 1% until the full scan finds no root and so inherits wherever the
  bracket left it. ks-2 confirmed that diagnosis (out/ks-diagnosis.md), deleted the
  scan gate and the 1% bump, made the Brent tolerance relative to the root, and added an
  always-on proving check. Four starts now agree to 0.44% inside a 1% tolerance. The
  re-pins are in docs/PROVENANCE.md; at both old 12 ppg pins the residual minimum was about
  -54 psi, so the old answers were not merely imprecise, the well was still flowing.

### Recorded from mc-1 (22 Sep 2026), before rw-1 starts

Across kh 500 to 20,000 md-ft on the mc_wgr example the blowout rate is reservoir-limited:
kh ranks +0.989 against q_g and nothing else comes near (p_r +0.118, cd -0.040, net pay
+0.006). That means the reported rate spread is very nearly a restatement of the kh prior,
not an emergent result: widen the kh range and the rate band widens with it, almost one
for one. Per job, kh must come from an offset-well or log-based range, or be pinned by a
rate band; a generic factor-40 kh range produces a factor-4 rate range that says more
about the analyst than about the well. The elasticity dlnq/dlnkh near 0.3 (core/inverse.py)
is the same statement from the other side.

## Earlier: mc-1, Monte Carlo on blowout rate and kill rate

mc-1: Monte Carlo sampling p_r, net pay, open interval and exit condition (triangular),
kh log-uniform; an observed rate band is a filter on forward samples, never an input to
invert. Outputs: blowout rate, static-hold mud weight and kill rate at the 10/50/90th
percentiles, labeled in words, with an input ranking.

The design changed from the earlier "Monte Carlo on kh" (sample around an inverted kh)
because a rate estimate from a flare or a plume is not a defensible input on most jobs,
while reservoir pressure, net pay and the exit condition are: they come from offset wells,
logs and the wellhead, not from watching a fire. Inverting an observed rate to kh and
sampling around it would launder that indefensible number into the answer. A rate band,
when there is one, is applied the other way round: as a filter on forward samples, which
says which combinations of the defensible inputs are consistent with what was seen.

## Done: rw-3, finite U on the relief string (22 Sep 2026)

rw-3: finite U on the relief string (pipe wall, annulus, cement and f(t) in series) to turn
the Ramey bound into an estimate. Ahead of full Hasan-Kabir wellbore heat transfer, and a
much smaller job: the relaxation length already has the right shape,

    A = w c_p [ 1 / (2 pi r_to U) + f(t) / (2 pi k_e) ]

and rw-2 implements only the second term, the U -> infinity limit. rw-3 adds the first:
the overall coefficient U from the fluid film, the pipe wall, the annular fluid and the
cement sheath in series, referred to r_to. That makes A larger, the fluid arrive cooler,
and the answer an estimate bracketed by rw-2 above and the surface temperature below,
instead of a 2.34% band.

What it needs that rw-2 does not have: pipe OD and wall, the annulus geometry and fluid,
the cement sheath thickness and conductivity, and a convection correlation for the inside
film. Those are inputs a relief-well plan has. The blowing well stays adiabatic in rw-3;
full Hasan-Kabir (the blowing well march, transient and two-phase) stays deferred below,
and rw-3 does not depend on it.

Done. `1/U = r_to/(r_ti h_i) + r_to ln(r_to/r_ti)/k_pipe + r_to ln(r_w/r_to)/k_cem`, with
h_i from Dittus-Boelter and the formation f(t) term kept where rw-2 has it. Three
injection temperatures are now reported and the MIDDLE one is the answer: on rw_wgr,
surface 60.00 degF gives 26.1604 bbl/min, the finite-U estimate 64.03 degF gives 26.3647,
and the U -> infinity bound 82.83 degF gives 26.7767, so 0.78% below and 1.56% above the
estimate, 2.36% end to end.

What rw-3 showed, and it is the useful result: **the cement annulus is 99.35% of the
resistance** on this string (R_film 0.000371, R_pipe 0.001290, R_annulus 0.255409 hr ft2
degF/Btu), so U is only 3.89 Btu/(hr ft2 degF) and A is 167,497 ft against a bound of
26,260 ft and a string of 11,500 ft. The kill fluid gets 4.03 degF of the 120 degF
available, 3.4%, where the rw-2 bound said 22.83 degF. So the true arrival temperature
sits very near the COLD end of the rw-2 bracket, not in the middle of it, and the rw-2
bound was loose by about a factor of five in heating.

Open on rw-3, in the order they matter:

- k_annulus (rw-3b renamed it from k_cem) carries almost all of the RESISTANCE, but not
  the answer: over its plausible range, 0.4 to 1.2 Btu/(hr ft degF), the arrival
  temperature moves 3.62 degF and the converged kill rate moves 0.2768%, inside the 1%
  search tolerance. The 0.1 to 100 sweep rw-3 ran is what made it look decisive, and that
  is not a range any annulus occupies. It is off the hand-check list.
  What the fill IS matters for the default: on a dynamic kill the relief annulus holds
  STATIC drilling fluid, because the kill fluid goes down the string and out at the
  intersection and nothing returns. `annulus_fill` is 'mud' by default (0.7) with 'cement'
  (1.0) the alternative; both warn when the conductivity is defaulted.
- The annulus resistance assumes a solid conductive sheath from r_to to r_w with no
  convection in it. An uncemented interval is handled (k_e over the same annulus, flagged
  in the output) but a fluid-filled annulus with natural convection is not.
- Dittus-Boelter and the three-resistance series form are both MEMORY.

## Next: non-homogeneous friction and acceleration, then annular C0

**Non-homogeneous friction and acceleration in the two-phase gradient (gas core over a
slow film), then an alpha-dependent annular C0 returning to 1 at the gas limit - in that
order; C0 alone made the gate 340x worse and broke the gas limit. Gated on Hasan-Kabir.**

The order is not a preference, it is forced. G2-2 measured it: raising the annular C0 from
1.0 to 1.12 fixed the annular holdup almost exactly (run 8 predicted 0.113 against 0.11
reported, from 0.010) and took the annular gradient MAE from 61.07% to 20,777.70% and the
overall from 20.41% to 340.76%, because a realistic mixture density drove E_k to 0.9911
and the homogeneous 1/(1-E_k) factor to 112 at 14.7 psia. It also breaks the single-phase
gas limit: with v_d = 0, alpha tends to 1/C0 rather than 1 as the liquid vanishes, and the
M3-2 gas-limit test fails by 41% on pwf. The closure got better and the gate got worse.

### The evidence, from the 0.20 m block

The 43.89% gradient MAE on that block is concentrated, not spread: 9 of 28 rows carry 73%
of the total absolute error (MAE 99.4% over those 9, 17.6% over the other 19). All 9 are
at mixture velocity 19.8 to 44.0 ft/s, and all 9 over-predict.

**They over-predict AT THE REPORTED HOLDUP.** That is what points at the friction and
acceleration terms rather than at the closure. Computed with the holdup the source itself
reports, the gravitational term alone is already 0.70 to 1.17 of the entire reported
gradient, mean 0.94. Friction then adds 26 to 78% of the reported total on top of that,
and the acceleration factor multiplies by a further 1.09 to 1.44. Even with a perfect
holdup those rows would over-predict. The closure predicts annular on 0 of the 28, so no
annular coefficient could have touched them.

The physical reading: in churn and annular flow a fast gas core shears a slow wall film.
The mixture form f rho_m v_m^2 / (2 g_c D) with a Moody f at Re_m assumes a homogeneous
mixture moving at v_m, which is the wrong velocity and the wrong density for the shear
that is actually happening. The same objection applies to the homogeneous acceleration
factor.

Gated on Hasan-Kabir: the annular film and core treatment, and the C0 form that returns to
1 at the gas limit, both come from there, and this project has never read it directly.

## M4: black-oil PVT and oil IPR (gate G3)

- Black-oil hand checks before anything else: Standing (Rs, Pb, Bo) and Vasquez-Beggs
  against the original papers (`docs/PROVENANCE.md`, hand-check list). These gate M4.
- Oil IPR (`core/ipr/oil.py`); `Case.liquid` filled from the black-oil PVT instead of the
  explicit rho_l, mu_l, cp_l, sigma, c_l block; the `black_oil_annulus_kill` example.
- G3: published blowout-rate cases (Oudeman, Norwegian studies) within 15%.

## Performance pass (done 22 Sep 2026; before Monte Carlo in M7)

Done (perf-2, commits ec80c9e, 08cccd9, 6d1e0e9): injection junction without
re-marching, analytic holdup sensitivity, closed-form closure solve. After: dry gas
0.30 s, WGR nodal 0.55 s, kill search 5.6 s, 19-row sweep 75 s (out/perf.md).
Done (perf step 4, 22 Sep 2026): warm-started kill search, each residual-minimum
evaluation after the first bracketed +/- 15% of the pwf span around the previous
minimiser; 12 ppg search 96 -> 71 outflow calls (4.3 s), 19-row sweep 1,184 -> 923
calls (60.5 s). Monte Carlo on blowout rate and on kill rate are both unblocked (mc-1
above). Remaining lever: carry the minimiser across sweep rows or Monte Carlo samples
(each row's first evaluation still runs the cold scan, 16 of its 49 calls). mc-1 carries
q_k_min across samples within a chain, which is the same lever one level up.

Timings before the pass, for the record:

- Dry-gas solves 0.3 s; the parted-tubing case 0.7 s quiet, over 1 s loaded.
- Two-phase nodal solves 1.1 to 1.5 s (each outflow evaluation is a march with about 300
  gradient calls, each with five holdup evaluations for the sensitivity).
- Kill-rate search 10 to 30 s per density (60 to 100 outflow evaluations); the rho_k
  sweep test runs under `-m slow` (about 6 min).
- Candidates: cache the DAK state between the gradient and the closure, a cheaper
  holdup sensitivity away from the ramp, a coarser march tolerance inside the kill
  search with a final full-tolerance confirmation.

## Gates

- **G2 is in** (23 Sep 2026). 131 LSU PERTT air-water runs from the Final Report Table
  A.1, compared as point values because the reports give neither tap spacing nor per-run
  pressure. Both of the open questions the gate page logged are answered: air-water (so a
  separate ideal-gas air path, DAK refused) and total gradients. PASS on the stated
  criterion, low-slip gradient MAE 2.97% against a 10% bar taken from LSU's own finding.
  See `docs/validation/G2-results.md`.
  A data consistency screen runs before scoring (`docs/validation/G2-consistency.md`).
  Table A.1's two reported columns contradict each other on 39 of the 93 rows that report
  a holdup, by more than each run's own stated uncertainty. They agree at low mixture
  velocity in every section and diverge above about 5 ft/s, with the sign of the
  divergence FLIPPING between the 3.83 in section and the two larger ones, which no single
  physical effect would do. Row 1 is separately wrong: its reported holdup of 0.99 needs
  23 times the drift-flux in-situ gas velocity. So gradient is scored on all 131 rows and
  holdup only on the 54 that pass.
  Open on G2, in the order they matter:
  - The closure degrades badly into churn and annular: gradient MAE 28.99% (churn),
    61.07% (annular), 88.82% (churn/annular), against 3 to 5% in bubbly and slug. On the
    highest gas-rate row it predicts a liquid holdup of 0.01 against a reported 0.11. That
    is the one real physics finding from this gate and it wants investigating before any
    standing bar is set on those regimes.
  - The holdup column of Table A.1 is only partly usable, and the pattern of its failure
    (velocity-dependent, sign-flipping with pipe size) points at the shut-in-and-weigh
    measurement rather than at the model. Worth raising with LSU if the contact exists;
    worth not over-fitting a closure to in the meantime.
  - Standing bars are deliberately NOT set yet. Only the low-slip criterion is asserted;
    the holdup errors, the per-diameter and per-regime splits, the Beggs-Brill cross-check
    and the regime confusion are reported for the owner to read first.
  - The regime map disagrees more than the numbers do: 16 exact name matches out of 42
    labelled rows, with the closure calling slug where LSU observed churn on 15 of them.
  - Tap spacing and per-run pressure remain unavailable, so a marched version of G2 is not
    possible from these documents.
- G1 for the multiphase march is still open; no equivalent dataset has been read.

## Physics deferred

- Hasan-Kabir wellbore heat transfer. DEMOTED back to deferred by rw-2 (22 Sep 2026),
  having been promoted by rw-1 the same day. The 5.27% swing that promoted it was not a
  heat-transfer result: it was the width of a bracket, the gap between assuming the kill
  fluid arrives at z_inj at the surface temperature and assuming it arrives fully
  equilibrated with the formation. rw-2 computes the relief-string arrival temperature
  directly (Ramey 1962 in the U -> infinity limit, `core/relief_well.py`), which closes
  most of that gap from above, so the bracket is no longer the dominant uncertainty in the
  kill path. What is still deferred is the real thing: the blowing well's march is still
  adiabatic, and the relief-string arrival temperature is an upper bound rather than an
  estimate because the U -> infinity limit drops the pipe, annulus and cement resistance.
  Adding those resistances (the full Ramey A with a finite U, or Hasan-Kabir directly)
  turns the bound into an estimate; nothing in rw-2 depends on it first.
- Gradual tapers: every area change is sudden (`core/vlp/area_change.py`).
- Two or more relief wells: a shared manifold and a split rate, or sequential
  intersection at two depths. rw-1 does one relief well only; the kill search injects a
  single mass rate at a single z_inj, so more than one well needs the injection point (or
  the rate split) to become a list before the hydraulics can follow.
- Relief-well trajectory beyond a segment list: minimum curvature, dogleg severity and
  the string-in-hole annulus if the relief well circulates rather than injecting down the
  open string.
- Two-phase critical flow beyond HEM: Henry-Fauske or an equivalent (`core/vlp/two_phase.py`
  reports the Wallis frozen speed as a diagnostic; the choke is the 2x2 singular point).
- Mud rheology in the liquid friction: the kill fluid and the formation liquid are
  Newtonian (`core/kill.py`, `core/vlp/two_phase.py`); the M5 `kill` block already
  carries a rheology model that the friction does not use yet.
- Dense-phase gas region (Tpr 1.0 to 1.05 at high Ppr) refused, not computed.

## Hand checks still open

- Taitel, Barnea and Dukler 1980 dispersed-bubble constants (v_ms), first on the list
  since M3-1e; the 0.52 cap and the annular 3.1.
- Hasan-Kabir deviated wells: sin(theta) on the bubbly drift; churn C0 = 1.15.
- Hasan-Kabir 1992 annulus Taylor-bubble coefficients (0.30 + 0.22 d_i/d_o).
- Firoozabadi-Katz curve-fit attribution.
- Cullender-Smith primary source and the SPE paper behind the UTP nine-well table.
- rw-3: the series-resistance form 1/U = r_to/(r_ti h_i) + r_to ln(r_to/r_ti)/k_pipe +
  r_to ln(r_w/r_to)/k_annulus, and the Dittus-Boelter Nu = 0.023 Re^0.8 Pr^0.4 heating
  form. Both MEMORY.
  (k_annulus itself came OFF this list in rw-3b. rw-3 put it on after sweeping 0.1 to 100,
  which is not a range any annulus occupies. Over the plausible 0.4 to 1.2 the arrival
  temperature moves 3.62 degF but the converged kill rate moves 0.2768%, inside the 1%
  search tolerance, so the model cannot resolve it and hand-checking it would buy nothing.
  At the shipped tolerance all three give the same 26.3648 bbl/min, which is the search
  quantising to its bracket rather than true insensitivity; the verdict rests on the
  converged 1e-4 spread.)
- Hasan-Kabir transient time function f(t_D) (rw-2): the 1.1281 and 0.3 of the short-time
  branch, and the 0.4063, 0.5 and 0.6 of the long-time branch. Both are MEMORY. The two
  branches disagree by 2.44% at the t_D = 1.5 switch, so at least one of the five
  constants is not what rw-2 has. The long-time branch is close to the line-source
  solution 0.5 (ln t_D + 0.80907) times the same (1 + 0.6/t_D) factor, which gives 0.85017
  at t_D = 1.5, so the short-time branch is the more suspect of the two.
- Ramey (1962) relaxation length A = w c_p f(t) / (2 pi k_e) and the claim that the
  U -> infinity limit is an upper bound on arrival temperature for downward flow.
