# wellsim: briefing for a fresh session

## Purpose

Personal steady-state blowout-rate and dynamic-kill simulator (Stage 1 spec in
`docs/wellsim-stage1-spec.md`). Every physics number it reports must be traceable
to a public source or a derivation; the validation library in
`docs/wellsim-validation-library.md` defines the gates.

## Repo layout

```
wellsim/core/          physics, oilfield units, pure functions, no UI
  units.py             unit tables; conversion only at I/O boundaries
  pvt/                 base.py (PVTModel, PVTState, RangeWarning), dry_gas.py, black_oil.py,
                       heat_capacity.py (ideal-gas cp0, k0, delta_h0 from a gravity pseudo-composition)
  ipr/gas.py           pseudo-pressure PSS gas IPR with non-Darcy D (oil.py lands in M4)
  geometry.py          flow-path segments (hydraulic diameter, area, roughness, sin theta)
  temperature.py       linear flowing profile
  friction.py          Colebrook-White
  exit.py              real-gas sonic velocity, Mach-1 exit check, sonic_pressure()
  vlp/march.py         marching integrator, regular through Mach 1, internal-choke reset
  vlp/area_change.py   sudden expansion (Borda-Carnot) and contraction (Crane loss + isentropic) steps
  vlp/correlations/    single_phase_gas.py (multiphase lands in M3)
  nodal.py             pwf-space root of pwf_vlp(q_ipr(pwf)) - pwf (default); rate-space scan + Brent kept one release
  numerics.py          own brent()/bracket (no scipy in the solver path)
  solver.py            solve(case) -> Result, pure; collects every warning
wellsim/cases/         schema.py (pydantic, canonical units), loader.py, examples/*.yaml
wellsim/tests/         pytest; every expected value carries a provenance tag
docs/                  spec, validation library, PROVENANCE.md, TODO-M3.md
```

## Running things

```
.venv\Scripts\python -m pytest            # pyproject already adds -q and -m "not perf"; do not add another -q (it hides the summary)
.venv\Scripts\python -m pytest -m perf    # the wall-time budget test (1 s per solve); only meaningful on a quiet machine
.venv\Scripts\python -m pytest -m slow    # the M3-4 rho_k kill sweep (about 7 min)
.venv\Scripts\python -c "from wellsim.cases.loader import load_case; from wellsim.core.solver import solve; r = solve(load_case('wellsim/cases/examples/dry_gas_vertical.yaml')); print(r.gas_rate, r.pwf, r.exit.p, r.exit.choked, r.choke_md, r.warnings)"
```

Examples: `dry_gas_vertical` (choked exit, ~587 MMscf/d), `dry_gas_big_bore_liner`
(casing over 6 in open hole, unchoked narrowing), `dry_gas_parted_tubing` (choke at
the 500 ft restriction, exit choked too), `black_oil_annulus_kill` (raises
NotImplementedError until M4). Diagnostic scripts run with `PYTHONPATH=.` and live in
the session scratchpad, never in the repo.

## Provenance rules

`docs/PROVENANCE.md` lists every value a test compares against, with one tag:

- FETCHED: read from a named page or PDF in-session (secondary unless the paper is named)
- COMPUTED: derived in the test, or an internal-consistency / trend check
- MEMORY: recalled from a publication, not verified against it
- NEEDS HAND CHECK: MEMORY item that a gate depends on; listed at the end of the doc
- VERIFIED: independently checked by the owner against a named source or hand derivation

Every test value carries its tag in a comment, and the doc gets a row when a test is
added. Never cite a source as consulted when it was not. When a value cannot be
confirmed, keep the test on the stated assumption and record the gap; do not tune inputs
to make it pass.

## Working conventions

- Diagnostics are printed and reported, not committed. Commit only what the owner asks
  for, with the message they give.
- Tolerances are never loosened without the owner's explicit approval; an outlier is
  documented and tested as an outlier (see D40 in PROVENANCE.md).
- Assumptions become warnings on the result, never silent defaults (defaulted exit
  temperature, partial penetration, choked exit or restriction, extrapolated
  correlations via RangeWarning).
- The solver raises rather than clamps: Mach > 1 outside the choke logic raises
  SupersonicError; correlations warn but never clamp inputs.
- Report numbers faithfully; state what was and was not verified.
- Every table printed for the owner fits in 80 columns. Split a wide table into two
  narrower ones, or print one case per block; never let a row wrap.
- Every end-of-step summary is also written to `out/last_summary.md` (`out/` is
  gitignored), so the last report survives the terminal.
- Commit messages end with `Co-Authored-By: Claude Fable 5.1 <noreply@anthropic.com>`.

## Environment traps (Windows 11, project .venv, Python 3.13)

- Git Bash heredocs containing apostrophes or triple quotes fail to parse. Write patch
  scripts and long files with the Write tool, then run them; keep heredocs quote-free.
- `PYTHONIOENCODING=utf-8` when printing extracted PDF text (cp1252 console).
- Importing `scipy.optimize` was once blocked by an application-control policy; the
  solver path uses its own Brent for that reason. Keep scipy out of hot loops.
- No poppler: read PDFs with `pypdf` (`PdfReader(...).extract_text()`).
- Many textbook aggregator sites (GlobalSpec, ScienceDirect topics, ResearchGate,
  scribd, petrowiki, PSU e-education) refuse WebFetch; university eprint PDFs work.
- Git warns about LF to CRLF on every commit; harmless.

## Git

Remote `origin` is `a private homelab remote (address not published)` (homelab,
SSH, works without prompts). Branch `main` only. Push after each commit the owner asks
to push; confirm `git rev-parse main` equals `git rev-parse origin/main`.

## Current state

HEAD: "M2.5-5: default beta decided" on top of `6ce0b88`. 561 tests: 560 run by default in
25 to 140 s depending on machine load, plus one wall-time test behind `-m perf`.
Gate G1 (gas VLP) holds against a published Cullender-Smith example (0.03%) and a
nine-well field table; the nine wells are pinned bit-for-bit on the profile path.

Completed 21 Sep 2026 (M2.5 series), each with its proving test:
- M2.5-1 partial-penetration pseudo-skin (Papatzacos, `core/ipr/partial_penetration.py`):
  owner hand value 15.46 to 0.01% and Brons-Marting cross-check 2.8%, both VERIFIED
  against Lu et al. 2010; mechanical skin scaled by h/h_p; D keeps h_p^2.
- M2.5-2 ideal-gas cp(T) from a gravity pseudo-composition (`core/pvt/heat_capacity.py`,
  NIST WebBook data, fits < 0.1%): owner hand values k0 1.270 and 1.30; `Exit.k_override`
  reproduces the old constant 1.28.
- M2.5-3a real-gas thermodynamics from analytic DAK partials (`core/pvt/real_gas_thermo.py`:
  h_dep, cp, cv, mu_JT, sound speed, entropy): NIST methane gates, true critical point
  (DAK accuracy) and Sutton (regression), departure 6/11%, mu_JT 5/10%, sound speed
  2.4/2.5%, throttle 2.0/4.5 K, entropy 0.8/1.2%.
- M2.5-3b adiabatic energy equation in the march (default `temperature.model`), choke at
  the adiabatic sound speed, isenthalpic sandface throttle: Fanno choking length within
  0.5% and temperature profile within 0.1% from M 0.2 and 0.5; total enthalpy drift
  < 0.01 K per march. `model: profile` is the pre-3b path bit-for-bit.
- Nodal solve in pwf space (f = pwf_vlp(q_ipr(pwf)) - pwf, IPR capped at its maximum,
  outflow "not evaluable" above the reservoir-pressure ceiling; f jump raises NodalError):
  pwf and rate spaces agree to 1e-6; rate space kept one release behind `nodal_space`.
- M2.5-4 sudden area changes (`core/vlp/area_change.py`): Borda-Carnot expansion (low-Mach
  loss to 1e-4), Crane K_c = 0.5 (1 - beta^2) contraction with isentropic deceleration:
  isentropic nozzle from M 0.3 matches A/A* within 0.1% (ratios 1.5, 2; ratio 3 chokes).
- Exit discharge coefficient `exit.cd` (default 1.0, warning when a restricted exit leaves
  it unset); the exit restriction is entered as a sudden contraction (Crane loss only at
  cd = 1). Restricted-exit rates fell about 2x against the old throat-pressure start.

Known biases and rules:
- DAK departures run a few percent small, so marched temperatures run warm (about 2 to
  4 K per throttle in the methane checks).
- The sandface Joule-Thomson throttle is steady-state; early-time exit temperatures are
  warmer than reported (note fires above 20 degF of cooling).
- Gas-region rule for every energy-balance inversion (exit, restrictions, area changes):
  Tpr < 1.05 at Ppr > 1, or Tpr < 0.7 or Z < 0.3 at Ppr <= 1, is refused and treated as
  Mach > 1, never interpolated. The DAK warm start is used only at Tpr >= 1.
- Wellbore heat transfer is not modelled: cooling is overstated at low rates.
- The two-phase choke (singular point of the 2x2 momentum-energy system) sits below the
  Wallis frozen sound speed because the liquid heat capacity makes the gas expansion
  near-isothermal; the ratio tends to 1/sqrt(k). Wallis c_m and Mach are diagnostics.
- Dense-phase gas-region refusal (known limitation): cold dense exits with Tpr 1.0 to 1.05
  at high pressure are refused rather than computed; a dense-phase EOS would be needed.
- Every table for the owner fits 80 columns; every summary also goes to out/last_summary.md.

- M2.5-5 default non-Darcy beta decided: `auto` = Jones with permeability only, Geertsma
  when porosity is supplied, named on the result notes (spec open question 2 closed).

Next: M3 multiphase, gates G1/G2. Built: M3-1 (drift-flux holdup closure,
`core/vlp/holdup.py`: Hasan-Kabir coefficients, slug drift ramp, logistic blends,
churn needs v_m > v_ms) and M3-2 (two-phase adiabatic march, `core/vlp/two_phase.py`,
given rates, `outflow_profile(case, pvt, q_gas, w_liquid)`; gas hand-off byte-identical;
choke at the 2x2 singular point with the Wallis c_m reported) and M3-3 (liquid inflow
`liquid_inflow` wgr/pi and the gas-liquid nodal solve, `core/solver_two_phase.py`; every
root returned and tagged; examples `gas_water_wgr`, `gas_water_pi`) and M3-4 (dynamic kill,
`core/kill.py`, `dynamic_kill` block: q_k_min by the no-roots criterion, Blount-Soeiinah
rate and static hold always reported; the rho_k sweep test is under `-m slow`, about 7 min).
Next: gates G1/G2 (docs/validation/G2-lsu-boem.md lists the data needed), then the
performance pass (two-phase solves run 1.1 to 1.5 s, a kill-rate search 10 to 30 s).

Still open (details in `docs/TODO-M3.md` and the hand-check list in `docs/PROVENANCE.md`):
Firoozabadi-Katz curve-fit attribution; Hasan-Kabir heat transfer; gradual tapers (every
area change is sudden); inverse mode (back out kh from an observed rate or shut-in pressure
with only a schematic, survey and DDRs). Gating M4, not M3: the black-oil hand checks
(Standing, Vasquez-Beggs). Gating Monte Carlo (M7), not M3: the performance pass (the
parted-tubing case runs 0.7 s quiet, over 1 s loaded).
