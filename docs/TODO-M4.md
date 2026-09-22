# Carried into M4 and beyond

M3 (multiphase: holdup closure, two-phase march, gas-liquid nodal, dynamic kill) closed
22 Sep 2026. Items below are open; each names where the placeholder or gap lives.

## Now: inverse mode (done 22 Sep 2026)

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

## Next: mc-1, Monte Carlo on blowout rate and kill rate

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

## Gates pending data

- G1/G2 for the multiphase march: `docs/validation/G2-lsu-boem.md` lists the geometry,
  fluid, rate and measurement fields each LSU/BOEM case needs; no gate tests until the
  reports are read. Open questions there: air-water runs against the DAK gas PVT, and
  whether reported gradients are total or frictional.

## Physics deferred

- Hasan-Kabir wellbore heat transfer (the adiabatic march overstates cooling at low rates).
- Gradual tapers: every area change is sudden (`core/vlp/area_change.py`).
- Relief-well hydraulics, pump pressure and injection temperature for the dynamic kill
  (the M5 `kill` block); the kill fluid now enters at the stream temperature at z_inj.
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
