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
