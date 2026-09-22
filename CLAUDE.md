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
- The kill rate is found from the continuous minimum of the outflow-minus-inflow
  residual, never from a scan; a scan under-reports the kill rate.
- Pin evaluations at 1e-6 relative; pin searched or optimized results at the search
  tolerance. Never pin a search result tighter than its own stopping rule.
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

HEAD: "M3 closed: static hold on absolute basis, handoff" on top of `ea3e509` (M3-4).
Tests: 670 in the default run (about 3 min; the kill tests take half of it), 1 behind
`-m perf` (wall-time budget), 1 behind `-m slow` (the rho_k kill sweep, about 6 min).
Gate G1 (gas VLP) holds against the Cullender-Smith example and the nine-well table.

M3 (multiphase), completed 21 to 22 Sep 2026, each with its proving test:
- M3-1 drift-flux holdup closure (`core/vlp/holdup.py`): Zuber-Findlay with Hasan-Kabir
  coefficients, slug drift ramped from the Harmathy to the Taylor-bubble velocity over
  alpha_g 0.25 to 0.52, logistic blends at the other switches, churn needs v_m > v_ms.
  Proof: the bubbly and slug hand points (`test_hand_check_points`) and the 24 monotone
  sweeps over v_sl, diameter and inclination (`test_holdup_crosscheck.py`).
- M3-2 two-phase adiabatic march (`core/vlp/two_phase.py`, a `model` hook on `march()`):
  mixture density and friction, slip momentum flux, mass-weighted energy with the liquid
  pressure term, mixture area changes, choke at the 2x2 singular point. Proof: the 200 gpm
  liquid limit (Re 211,011, Colebrook f 0.0170, 381 psi friction at 0.0006 in) and the
  1e-6 gas limit on two choked examples (`test_two_phase.py`).
- M3-3 liquid inflow and gas-liquid nodal (`core/solver_two_phase.py`, `liquid_inflow`
  wgr/pi): every root returned and tagged by the derivative test, unstable roots warned.
  Proof: the two-root WGR case at p_r 4,000 psia (`test_nodal_two_phase.py`). Examples
  `gas_water_wgr`, `gas_water_pi`.
- M3-4 dynamic kill (`core/kill.py`, `dynamic_kill` block): q_k_min from the continuous
  minimum of the residual, Blount-Soeiinah rate and static hold (absolute basis,
  p_exit + 0.052 rho_k TVD) always reported, two-leg march with injection at z_inj.
  Proof: the big-bore Blount-Soeiinah hand check (72.15 bbl/min, per-segment Re, f and
  pressure terms) and the rho_k sweep, monotone and above Blount-Soeiinah on every row
  (`test_kill.py`, sweep under `-m slow`).

Known behaviours:
- The two-phase choke (singular point of the 2x2 momentum-energy system) sits below the
  Wallis frozen sound speed because the liquid heat capacity makes the gas expansion
  near-isothermal; the ratio tends to 1/sqrt(k). Wallis c_m and Mach are diagnostics.
- Beggs-Brill overpredicts liquid holdup in annular flow (about 5x at 100 ft/s); it is a
  cross-check in the tests only, never in the model path.
- At zero gas and zero liquid rate the two-phase outflow is the static liquid column,
  the q -> 0+ limit of the loaded column, so a loaded well shows its rising crossing.
- The kill fluid enters at the stream temperature at z_inj; static hold and the
  Blount-Soeiinah column both include the exit pressure and agree in sign.
- DAK departures run a few percent small (marched temperatures warm by 2 to 4 K per
  throttle); the sandface throttle is steady-state; wellbore heat transfer is not
  modelled; the gas-region rule (Tpr < 1.05 at Ppr > 1, or Tpr < 0.7 or Z < 0.3 at
  Ppr <= 1) is refused, never interpolated; dense-phase exits are a known limitation.
- Every table for the owner fits 80 columns; every summary also goes to out/last_summary.md.

Open items (`docs/TODO-M4.md`, hand-check list in `docs/PROVENANCE.md`):
- G1/G2 gate tests for the multiphase march, pending the LSU/BOEM data
  (`docs/validation/G2-lsu-boem.md` lists the fields needed).
- Black-oil hand checks (Standing, Vasquez-Beggs) gate M4.
- Performance pass before Monte Carlo, now including the two-phase solves (1.1 to 1.5 s)
  and the kill-rate search (10 to 30 s).
- Hasan-Kabir heat transfer; gradual tapers; inverse mode (kh from an observed rate or
  shut-in pressure); relief-well hydraulics and injection temperature; two-phase critical
  flow beyond HEM (Henry-Fauske); mud rheology in the liquid friction.
- Hand checks: Taitel v_ms constants, bubbly sin(theta), Firoozabadi-Katz attribution.
