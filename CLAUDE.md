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
  geometry.py          flow-path segments (hydraulic diameter, area, roughness, sin theta, d_o, d_i)
  temperature.py       linear flowing profile
  friction.py          Colebrook-White
  exit.py              real-gas sonic velocity, Mach-1 exit check, sonic_pressure()
  vlp/march.py         marching integrator, regular through Mach 1, internal-choke reset, model hook
  vlp/area_change.py   sudden expansion (Borda-Carnot) and contraction (Crane loss + isentropic) steps
  vlp/correlations/    single_phase_gas.py
  vlp/holdup.py        drift-flux holdup closure (M3-1); vlp/two_phase.py the two-phase march (M3-2)
  nodal.py             pwf-space root of pwf_vlp(q_ipr(pwf)) - pwf; every root returned and tagged
  solver.py            solve(case) -> Result, pure; solver_two_phase.py the gas-liquid nodal (M3-3)
  kill.py              dynamic kill with a Newtonian kill fluid (M3-4)
  inverse.py           inverse mode: kh from an observed rate, p_r from SIWHP (observed block)
  numerics.py          own brent()/bracket (no scipy in the solver path)
wellsim/cases/         schema.py (pydantic, canonical units), loader.py, examples/*.yaml
wellsim/tests/         pytest; every expected value carries a provenance tag
docs/                  spec, validation library, PROVENANCE.md, TODO-M4.md, validation/G2-lsu-boem.md
```

## Running things

```
.venv\Scripts\python -m pytest            # pyproject adds -q and -m "not perf and not slow"; do not add another -q
.venv\Scripts\python -m pytest -m perf    # the wall-time budget test (1 s per solve); only meaningful on a quiet machine
.venv\Scripts\python -m pytest -m slow    # the M3-4 rho_k kill sweep (75 s)
.venv\Scripts\python -c "from wellsim.cases.loader import load_case; from wellsim.core.solver import solve; r = solve(load_case('wellsim/cases/examples/dry_gas_vertical.yaml')); print(r.gas_rate, r.pwf, r.exit.p, r.exit.choked, r.choke_md, r.warnings)"
```

Examples: `dry_gas_vertical` (choked exit), `dry_gas_big_bore_liner`, `dry_gas_parted_tubing`
(internal choke), `gas_water_wgr` and `gas_water_pi` (gas-liquid nodal), `black_oil_annulus_kill`
(raises until M4). Diagnostic scripts run with `PYTHONPATH=.` from the scratchpad, never the repo.

## Provenance rules

`docs/PROVENANCE.md` lists every value a test compares against, with one tag:

- FETCHED: read from a named page or PDF in-session (secondary unless the paper is named)
- COMPUTED: derived in the test, or an internal-consistency / trend check
- MEMORY: recalled from a publication, not verified against it
- NEEDS HAND CHECK: MEMORY item that a gate depends on; listed at the end of the doc
- VERIFIED: independently checked by the owner against a named source or hand derivation

Every test value carries its tag in a comment, and the doc gets a row when a test is
added. Never cite a source as consulted when it was not. When a value cannot be confirmed,
keep the test on the stated assumption and record the gap; never tune inputs to pass.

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
- No poppler: read PDFs with `pypdf`; `PYTHONIOENCODING=utf-8` when printing the text.
- Importing `scipy.optimize` was once blocked by an application-control policy; the
  solver path uses its own Brent for that reason. Keep scipy out of hot loops.
- Many textbook aggregator sites (GlobalSpec, ScienceDirect topics, ResearchGate,
  scribd, petrowiki, PSU e-education) refuse WebFetch; university eprint PDFs work.
- Git warns about LF to CRLF on every commit; harmless.

## Git

Remote `origin` is `a private homelab remote (address not published)` (homelab,
SSH, works without prompts). Branch `main` only. Push after each commit the owner asks
to push; confirm `git rev-parse main` equals `git rev-parse origin/main`.

## Current state

HEAD: "perf: warm-started kill search" on top of `e4fafcc` (Inverse mode: kh from rate,
p_r from SIWHP). Tests: 737 in the default run (about 130 s), 1 behind `-m perf`
(wall-time budget), 1 behind `-m slow` (the rho_k kill sweep, 60 s). Perf pins in
`tests/test_perf_pins.py`.
Gate G1 (gas VLP) holds against the Cullender-Smith example and the nine-well table.

Inverse mode (22 Sep 2026, `core/inverse.py`, `observed` case block): `invert(case)` returns
an InverseResult (value, observation, fixed inputs, statement, a case copy with the value
set). kh from an observed rate is Brent in ln kh on the forward solve over 1e-2 to 1e6 md-ft
(top stepped down a decade at a time when not evaluable), 0.5% on q_g and on kh, with
dq_g/d(ln kh) and the kh range for q_g +/- 20% (exact when bounds are given, linearised
always). p_r from SIWHP is a static real-gas column (RK4 in TVD, geothermal linear in TVD);
liquid cases are refused. Proof: the two kh round trips (0.03% and 0.06%), the SIWHP round
trip (machine precision), the 12 ppg kill rate from the inverted case (+0.002%).

M3 (multiphase), completed 21 to 22 Sep 2026, each with its proving test:
- M3-1 drift-flux holdup closure (`core/vlp/holdup.py`): Zuber-Findlay with Hasan-Kabir
  coefficients, slug drift ramped Harmathy to Taylor-bubble over alpha_g 0.25 to 0.52,
  logistic blends elsewhere, churn needs v_m > v_ms; closed-form solve, analytic dalpha/drho_g.
  Proof: the bubbly and slug hand points and the 24 monotone sweeps (`test_holdup_crosscheck.py`).
- M3-2 two-phase adiabatic march (`core/vlp/two_phase.py`, a `model` hook on `march()`):
  mixture density and friction, slip momentum flux, mass-weighted energy with the liquid
  pressure term, mixture area changes, choke at the 2x2 singular point. Proof: the 200 gpm
  liquid limit (Re 211,011, f 0.0170, 381 psi) and the 1e-6 gas limit (`test_two_phase.py`).
- M3-3 liquid inflow and gas-liquid nodal (`core/solver_two_phase.py`, `liquid_inflow`
  wgr/pi): every root returned and tagged by the derivative test, unstable roots warned.
  Proof: the two-root WGR case at p_r 4,000 psia (`test_nodal_two_phase.py`).
- M3-4 dynamic kill (`core/kill.py`, `dynamic_kill` block): q_k_min from the continuous
  minimum of the residual, Blount-Soeiinah rate and static hold (absolute basis,
  p_exit + 0.052 rho_k TVD) always reported, two-leg march with the junction closed
  algebraically at z_inj. Proof: the big-bore Blount-Soeiinah hand check (72.15 bbl/min)
  and the rho_k sweep, monotone and above Blount-Soeiinah (`test_kill.py`, `-m slow`).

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
- DAK departures run a few percent small (marched temperatures 2 to 4 K warm per throttle);
  the sandface throttle is steady-state; no wellbore heat transfer; the gas-region rule
  (Tpr < 1.05 at Ppr > 1, or Tpr < 0.7 or Z < 0.3 at Ppr <= 1) is refused, never interpolated.

Open items (`docs/TODO-M4.md`, hand-check list in `docs/PROVENANCE.md`):
- Inverse mode (kh from an observed rate, p_r from a shut-in wellhead pressure) was
  pulled ahead of M4 because M4 is gated on hand checks; inverse mode is a prerequisite
  for Monte Carlo. Done 22 Sep 2026; Monte Carlo on kh is the next lever (the elasticity
  dlnq/dlnkh is about 0.3 on both examples).
- G1/G2 gate tests for the multiphase march, pending the LSU/BOEM data
  (`docs/validation/G2-lsu-boem.md` lists the fields needed).
- Black-oil hand checks (Standing, Vasquez-Beggs) gate M4.
- Performance pass done (22 Sep 2026): dry gas 0.30 s, WGR nodal 0.55 s, kill search
  4.3 s (warm-started residual minimum, 71 outflow calls), 19-row sweep 60 s. Remaining
  lever: carry the minimiser across sweep rows or Monte Carlo samples (each row's first
  evaluation still runs the cold scan).
- Hasan-Kabir heat transfer; gradual tapers; relief-well hydraulics and injection
  temperature; two-phase critical flow beyond HEM (Henry-Fauske); mud rheology in the
  liquid friction.
- Hand checks: Taitel v_ms constants, bubbly sin(theta), Firoozabadi-Katz attribution.
