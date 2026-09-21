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

M2 (dry-gas blowout rate end to end) is complete; M2.5-1 (partial-penetration skin,
`35eeca9`) and M2.5-2 (ideal-gas cp(T) heat capacity ratio, `afbbb35` plus closeout) have
landed, with M2.5-3a and 3b on top; 558 tests pass in 8 to 45 s depending on machine load. Gate G1 for the gas VLP is met against a published Cullender-Smith
example (0.03%) and a nine-well field table; the 1422, 2.222e-15, Jones and Geertsma
constants and the Papatzacos and Brons-Marting forms are VERIFIED, Firoozabadi-Katz is
still a placeholder. Known model limits are all surfaced as result warnings;
informational items (the partial-penetration skin used, the heat-capacity composition
and k0) go on `Result.notes`. Partial penetration: `exposed_interval` (h_p),
`exposed_top_offset` (h_1), `kv_kh` (0.1 with a warning when omitted); mechanical skin
scales by h/h_p; the non-Darcy D carries h_p^2 with gas viscosity at p_wf and reservoir
temperature. Heat capacity: `core/pvt/heat_capacity.py` builds a CH4/C2H6 (or C2H6/C3H8)
pseudo-composition from gravity and inerts (raises if the hydrocarbons come out lighter
than methane, so a gravity inconsistent with its acid-gas fractions is an error), with
pure-component cp FETCHED from NIST WebBook; `DryGasPVT.k_ratio(t)` feeds the sonic
velocity everywhere; `Exit.k_override: 1.28` reproduces pre-M2.5-2 results exactly.
The rate of `dry_gas_vertical` moved -0.03% and its choked exit pressure +1.7%.
M2.5-3a (real-gas thermodynamics groundwork for the enthalpy balance): `PVTState` carries
Tpr, Ppr, reduced density, both analytic DAK partials and (dp/drho)_T from one Z solve;
`sonic_velocity(..., state=st)` and `gas_gradient` reuse it (one Z solve per gradient
evaluation; the old forward difference is gone, rates moved by at most 5e-6 relative).
`core/pvt/real_gas_thermo.py` has h_dep, h(T,p), cp_real, cv_real, mu_JT, adiabatic sound
speed and an isenthalpic throttle, all checked against quadrature and finite differences.
`DryGasPVT(..., tpc=, ppc=)` overrides the pseudo-criticals. DAK warns below Tpr 1.05.
NIST methane gates are pinned (true critical point = DAK accuracy gate, Sutton =
regression gate; departures run a few percent small, temperatures warm).
M2.5-3b: the default `temperature.model` is `adiabatic`: the march carries [x, p, T]
with the coupled momentum and energy equations (`gas_gradient_adiabatic`, Cramer's rule
per rhs call), chokes where the determinant vanishes (v = adiabatic c_s), conserves
h + v^2/2 across area changes, and starts from an exit temperature fixed by the total
enthalpy H_t = h(p_res, T_res)/M - TVD/J (isenthalpic sandface throttle, `sandface_jt`).
`model: profile` (alias `linear`) is the pre-3b path bit-for-bit (nine-well test pins it
at 1e-12); `k_override` forces it. `Result.temperature` carries sandface T, exit T, exit
Mach and min Tpr. Total-enthalpy drift < 0.01 K per march with `vlp_temperature_tol`
0.005 degF. `DryGasPVT.state(p, t, warm=True)` warm-starts the DAK Newton (adiabatic
path only); `check_range` issues each (correlation, variable) once per collector block.
dry_gas_vertical: rate +2.5% vs profile mode, exit 52 degF; 0.22 s per solve on a quiet
machine and 0.9 s under load (budget 1 s; timings on this box vary 4x with load). The
nodal solve is in pwf space: f(pwf) = pwf_vlp(q_ipr(pwf)) - pwf, Brent between ambient and
reservoir pressure converged to 1e-6 psi, with the IPR capped flat at its maximum below
p_aof (cap note on the result) and a march that cannot pass the rate counted as +inf
(a jump straight to negative is reported wellbore-limited). `numerics.nodal_space =
"rate"` keeps the old scan-in-rate solver for one release. The outflow is "not evaluable"
(+inf in pwf space, reason on the result notes) when the choked exit pressure would exceed
reservoir pressure, and the energy-balance inversions (exit, restrictions) never raise: a
state outside the dry-gas region (Ppr > 1 with Tpr < 1.05; Ppr <= 1 with Tpr < 0.7 or
Z < 0.3) counts as Mach > 1. An f jump from +inf to negative raises NodalError.
M2.5-4: area changes in the adiabatic march are sudden (`core/vlp/area_change.py`): a
narrower conduit below is a flow-direction expansion solved by the Borda-Carnot momentum
balance (subsonic root; the adiabatic sonic state when none exists, which replaced the
k0 sonic reset), a wider conduit below is a contraction solved as a Crane loss
K_c = 0.5 (1 - beta^2) plus an isentropic deceleration on the DAK entropy
(`real_gas_thermo.entropy`, NIST-gated at 0.8% / 1.2%). Both are bracketed Brents in
pressure with the energy-balance temperature inside. `MarchResult.area_changes` records
each step; the solver notes them. Examples moved +0.01% and +0.13%; the parted-tubing
choke is unchanged. Wall time rose about 30% (0.32 / 0.36 / 0.70 s on a quiet machine). Pinned rates moved by up to
1.2e-5 when the default changed, because the rate-space Brent had stopped at a 0.5 psi
residual. Sandface JT cooling above
20 degF is flagged as a steady-state assumption (early-time exits are warmer).

Next, in the agreed order (details in `docs/TODO-M3.md`):

1. Done (M2.5-1): partial-penetration skin in the gas IPR; "rate overstated" warning retired.
2. Done (M2.5-2): ideal-gas cp(T) of a gravity pseudo-composition replaces the constant
   cp/cv 1.28 in the sonic velocity; `Exit.k_override` keeps the old value available.
3. Done (M2.5-3a/3b): adiabatic total-enthalpy balance along the march (real-gas
   enthalpy, kinetic and potential terms). Hasan-Kabir heat transfer is still open.
4. Done (M2.5-4): sudden area changes in the adiabatic march (Borda-Carnot expansion,
   Crane loss plus isentropic contraction, `core/vlp/area_change.py`); the `exit_id`
   restriction is entered the same way, with `exit.cd` (default 1.0, warning when a
   restricted exit leaves it unset) scaling the exit area; cd < 1 skips the Crane loss.
5. Decide the default non-Darcy beta correlation (spec open question 2).
6. Then M3 proper: multiphase correlations, gates G1 and G2.

Hand checks still owed are listed at the end of `docs/PROVENANCE.md`; the black-oil
ones (Standing, Vasquez-Beggs) must be done before M4.
