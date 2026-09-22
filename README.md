# wellsim

Personal steady-state blowout-rate and dynamic-kill simulator. Spec and validation
library are in `docs/`.

- Internal units are oilfield units (`wellsim/core/units.py`). Conversion happens only at
  the I/O boundary: case inputs may carry units (`"300 bar"`, `{value: 100, unit: degC}`)
  and are stored canonical.
- Cases are pydantic models (`wellsim/cases/schema.py`) loaded from YAML
  (`wellsim/cases/loader.py`). Examples in `wellsim/cases/examples/`.
- `solve(case) -> result` will be a pure function; no global state, no UI in `core/`.

```
.venv\Scripts\python -m pytest
```

Milestones: see `docs/wellsim-stage1-spec.md` section 8. M0: skeleton, schema, units,
test harness. M1: PVT behind `wellsim.core.pvt.PVTModel` (black oil, dry gas), each
correlation unit-tested against published worked examples (gate G1); out-of-range use
raises a `RangeWarning`, collected with `collect_range_warnings()`. Where every test
value came from, and which need a hand check against the original papers, is in
`docs/PROVENANCE.md`.


M2: dry-gas blowout rate end to end. `wellsim.core.solver.solve(case)` returns a `Result`
carrying the rate, flowing BHP, exit state (choked or not), choked-restriction depths, the
pressure profile, the nodal curves, correlation choices, the canonical inputs and every
warning. Pieces: gas IPR with pseudo-pressure and non-Darcy skin (`core/ipr/gas.py`),
flow-path geometry (`core/geometry.py`), linear temperature profile (`core/temperature.py`),
single-phase gas gradient with the acceleration term
(`core/vlp/correlations/single_phase_gas.py`), a marching integrator that is regular through
the sonic point and resets to the sonic pressure at any choked internal narrowing
(`core/vlp/march.py`), the real-gas Mach 1 exit check (`core/exit.py`) and the nodal solver
(`core/nodal.py`), which finds the root of pwf_vlp(q_ipr(pwf)) - pwf between ambient and
reservoir pressure with the IPR capped at its maximum. Results warn
about choked exits and restrictions, defaulted exit temperature, an assumed kv/kh for a
partially penetrating interval (Papatzacos pseudo-skin, `core/ipr/partial_penetration.py`),
and every correlation used outside its published range. Real-gas enthalpy, cp, Joule-Thomson
coefficient and sound speed come from analytic DAK departures (`core/pvt/real_gas_thermo.py`),
gated against NIST methane data; DAK departures run a few percent small, so predicted
temperatures run warm, about 2 to 4 K per throttle in the methane checks. The default
temperature model is adiabatic: the march integrates the coupled momentum and energy
equations, chokes at the adiabatic sound speed, and reports sandface and exit temperatures;
`temperature.model: profile` restores the prescribed linear profile. Wellbore heat transfer
is not modelled, so cooling is overstated at low rates. Gas enters the wellbore after an
isenthalpic throttle from reservoir pressure to the flowing bottomhole pressure
(`temperature.sandface_jt`, default true): a steady-state assumption, since the near-wellbore
rock reaches thermal equilibrium with the flowing gas in minutes to days at blowout rates;
early-time exit temperatures are warmer than reported, and the result notes flag sandface
cooling above 20 degF. States outside the gas region the model represents (Tpr below 1.05
at Ppr above 1, or Tpr below 0.7 or Z below 0.3 at Ppr at or below 1) are refused and treated
as Mach above 1 in the choke searches, never interpolated; the outflow is then reported as
not evaluable rather than computed from a liquid-like density root. Area changes are treated
as sudden: a flow-direction expansion follows the Borda-Carnot momentum balance (choked at the
adiabatic sonic state when no subsonic root exists) and a contraction follows a Crane loss plus
an isentropic deceleration; gradual tapers are not modelled. An exit restriction (`exit.exit_id`)
takes a discharge coefficient `exit.cd` (default 1.0) on its area and is entered as a sudden
contraction from the top conduit, with the Crane loss only when cd is 1.0. The VLP is checked against a published
Cullender-Smith worked example and a nine-well field table; provenance of every expected
value is in `docs/PROVENANCE.md`. Examples: `dry_gas_vertical` (choked exit),
`dry_gas_big_bore_liner` (casing over open hole), `dry_gas_parted_tubing` (choke at an
internal restriction).

```python
from wellsim.cases.loader import load_case
from wellsim.core.solver import solve

r = solve(load_case("wellsim/cases/examples/dry_gas_vertical.yaml"))
print(r.gas_rate, r.pwf, r.exit.p, r.exit.choked, r.warnings)
```

Case-input note: `fluid.gas_sg` is the **well-stream** gas gravity (all produced gas plus the gas
equivalent of any liquid), not the separator gas gravity. The nine-well Cullender-Smith comparison in
`docs/PROVENANCE.md` shows a 5% gravity difference moving bottomhole pressure by about 1.3%.
Deferred physics carried into M3 is listed in `docs/TODO-M3.md`.


mc-1: forward Monte Carlo on blowout rate, static-hold mud weight and kill rate
(`wellsim/core/montecarlo.py`, the optional `mc` case block). Reservoir pressure, net pay,
the open interval and the exit condition (discharge coefficient or restriction diameter)
are sampled as triangulars and kh log-uniform, on a Latin hypercube from a required seed;
permeability is derived, k = kh / net_pay, so beta and the non-Darcy D follow from k as in
the forward solve. Those inputs are the ones a job can defend: offset wells, logs, the
casing tally and the wellhead. A blowout rate read off a flare or a plume is not one of
them and is never an input; when there is a rate estimate it enters as `mc.rate_band`, a
filter on forward samples that says which combinations of the defensible inputs are
consistent with what was seen. The rate pass is one `solve` per sample (processes, never
threads: the range-warning collector swaps a module global and the process-wide warnings
filter); a sample that raises or does not flow is recorded with its reason and never
dropped, and the percentiles come from the survivors only. The static-hold mud weight
(p_r - p_exit)/(0.052 TVD) needs no solve. The kill pass stratifies the survivors into
equal-probability bins of gas rate, takes one from each and runs the dynamic-kill search
at the planned kill density, warm-starting each search from the previous kill rate in its
chain; a chain, not a worker, is the unit of warm-starting, so the answer does not depend
on the worker count. The report (`out/mc_summary.md`) gives the 10th, 50th and 90th
percentiles of gas rate, static-hold mud weight and kill rate, each labeled in words
rather than as a P-number, the fraction of kill samples where the static hold fails, a
Spearman rank correlation of every sampled input against rate and against kill rate, the
percentiles at n/2 against n, and the failures by reason. Example:
`mc_wgr.json` (2,000 samples, 100 kill searches, about 8 minutes on 8 cores).

```python
from wellsim.cases.loader import load_case
from wellsim.core import montecarlo as mc

if __name__ == "__main__":  # the pool spawns on Windows
    r = mc.run(load_case("wellsim/cases/examples/mc_wgr.json"))
    print(mc.write_summary(r))
```
