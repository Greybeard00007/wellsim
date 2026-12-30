> **This project is now part of Wells Suite** — [https://wells.kirkkeel.com](https://wells.kirkkeel.com) (public repository link to be added).
> Active development continues in Wells Suite; this standalone repository is kept for reference.

# wellsim

Well control and drilling hydraulics, in one modelling system with a web app and professional
PDF / Word procedures.

- **Blowout and kill:** steady-state blowout rate (dry gas, gas-water, and black oil, which is not yet validated), dynamic kill
  with a proven minimum kill rate, relief-well hydraulics, inverse mode and Monte Carlo.
- **Drilling:** well design and pressure window, kick tolerance, swab/surge (steady, eccentric and
  transient with an elastic drillstring), trip schedules and pump-out, gel breaking, backreaming,
  and managed pressure drilling (surface back pressure on connections and stripping out of hole).
- **Procedures:** every result exports to a branded PDF and Word document.

Every number the model reports is traced to a public source or a derivation
(`docs/PROVENANCE.md`); assumptions are reported as warnings, never applied silently. This is
engineering software: review and approve its output before use.

## Validation status

What each part has been checked against. The full record, with a tag on every expected value
(FETCHED, COMPUTED, MEMORY, NEEDS HAND CHECK, VERIFIED), is in `docs/PROVENANCE.md`.

| Capability | Checked against | Result | Status |
|---|---|---|---|
| Gas PVT and real-gas thermodynamics | NIST WebBook methane data (gate G1) | DAK departures run a few percent small, so predicted temperatures run 2 to 4 K warm per throttle | Validated, with that known bias |
| Gas outflow (VLP) | A published Cullender-Smith worked example, and the same report's Cullender-Smith results for nine field wells (gate G1) | Bottomhole pressure 2,657.1 psia against the hand value of 2,658 (0.03%); all nine wells inside the 2% G1 tolerance of the report's figures | Validated |
| Gas-liquid outflow | LSU PERTT large-diameter air-water tests, 131 runs (gate G2, BOEM M15PC00007) | Low-slip gradient mean absolute error 3.84% against a 10% bar; 3 to 5% in bubble, bubbly and slug flow | Validated in bubble, bubbly and slug flow |
| Gas-liquid outflow, churn and annular | Same LSU data | Gradient mean absolute error 18% churn, 61% annular | **Not validated.** A blowout is mostly annular, so read gas-water rates with this in mind |
| Black oil | Gate G3 | Not run; Standing and Vasquez-Beggs values still need hand checks | **Not validated.** Every black-oil result carries a warning saying so |
| Dynamic kill | Blount-Soeiinah big-bore hand check; a proving check on every kill search | 72.15 bbl/min hand check; the returned rate kills and one tolerance step below it does not | Checked by hand, not against a field kill |
| Drilling hydraulics (swab/surge, gel, MPD) | Closed forms: Buckingham-Reiner, Bingham slot, power-law pipe | Agreement to 1e-9 | Internally checked; no published swab/surge or MPD dataset yet |
| Kick tolerance | The uniform-annulus single-bubble closed form | Matches | Internally checked; no published worked example yet |

## Run it

Needs Python 3.12 or newer.

```
pip install -r requirements-dev.txt     # app + test deps; requirements.txt is app only
streamlit run streamlit_app.py          # http://localhost:8501
python -m pytest                        # the default suite
```

Or with Docker: `docker compose up -d --build` serves the app on port 8081.

Hosting it publicly? Set `WELLSIM_PUBLIC_DEMO=1` (docker-compose already does). Monte Carlo is
then capped at 200 samples on one worker (`WELLSIM_MC_MAX_SAMPLES` to change it), runs one at a
time across all visitors, and runs older than a day are deleted. On Streamlit Community Cloud,
put `WELLSIM_PUBLIC_DEMO = "1"` at the top level of the app's secrets.

## More

- `docs/DEVELOPMENT.md`: the milestone notes (M0 to M4, mc-1, rw-1 to rw-3, ks-2) with the
  physics and every assumption, moved here from this README.
- `docs/PROVENANCE.md`: where every test value came from.
- `docs/wellsim-validation-library.md`: the validation gates and sources.
