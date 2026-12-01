# M4-0 hand-check pins: status (1 Dec 2026)

`docs/M4-design.md` planned M4-0 as hand-check pins "done in chat", each value
triangulated against three independent reproductions. **No such record was ever
committed**, so this file states what is actually checked rather than what was planned.
The detail and the tags are in `docs/PROVENANCE.md`, section "M4: black oil".

| Item | Planned | Status now |
|---|---|---|
| Vasquez-Beggs Rs / Pb coefficients (both API branches) | 3 reproductions | FETCHED from 1 secondary (Harmony Enterprise docs); equations not read (images) |
| Vasquez-Beggs saturated Bo coefficients | 3 reproductions | FETCHED from the same 1 secondary |
| Vasquez-Beggs separator gas-gravity correction | 3 reproductions | SEARCH SUMMARY of a forum post only |
| Vasquez-Beggs co, undersaturated Bo, undersaturated viscosity | 3 reproductions | co: pengtools SI example (1.6% off, earlier); viscosity form: TIU lecture + pengtools (earlier); no published numbers |
| Vasquez-Beggs fit range | confirm the ~2,200 scf/stb GOR limit | code carries Rs 9.3 to 2199 scf/stb (MEMORY); Harmony gives p 140.7 to 9514.7, gamma_g 0.511 to 1.351, API 15.3 to 59.5 but no Rs range in text |
| Standing Rs, Pb, Bo | 3 reproductions | unchanged since M1 (Bo answers FETCHED from Ahmed via a lecture; inputs MEMORY) |
| Beggs-Robinson dead and live | 3 reproductions | unchanged since M1 (pengtools example, FETCHED) |
| McCain Bw, density, viscosity, Rsw | 3 reproductions | unchanged since M1 (Bw, cw, viscosity FETCHED from pengtools; density and Rsw MEMORY) |
| Woelflin tight curve and inversion point | 3 reproductions | SEARCH SUMMARY only, and the three pairs as given cross each other: NOT trustworthy as is |

Consequence: M4-1 to M4-5 are implemented and tested for consistency, but **G3 cannot
be claimed** and the black-oil numbers are model output on unverified correlation
constants. The owner's hand checks are what turn these rows into VERIFIED.
