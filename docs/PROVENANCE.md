# Provenance of validation values (M1 PVT and M2 gas VLP / IPR, gate G1)

Every number a unit test compares against is listed here with how it was obtained.
The tags are also used in the test comments. The M1 (PVT) section is first; the M2
section (gas VLP, gas IPR, exit choke) follows it.

| Tag | Meaning |
|---|---|
| FETCHED | Read from the named web page or PDF during the M1 or M2 session (both 21 Sep 2026). Secondary source unless the original paper is named. |
| MEMORY | Recalled from a publication. Not verified against that publication this session. |
| COMPUTED | The expected value is the equation evaluated in the test itself, or an internal-consistency or trend check. Confirms the code matches an equation form, not that the form or coefficients are right. |
| VERIFIED | Independently hand-derived or checked against a named primary or peer-reviewed source by the project owner (not by the M1/M2 sessions). The date and source are given in the row. |
| NEEDS HAND CHECK before M4 | Value or coefficient set that should be verified against the original paper or book before the black-oil blowout rate gate (G3) depends on it. |

No expected value was traced to an original paper during M1. Everything FETCHED came through a secondary source: the pengtools wiki, the zFactor R package, the GasCompressibility-py docs, a PetroSkills blog, or university lecture PDFs reproducing Ahmed's Reservoir Engineering Handbook.

## Values

| Test (file :: function) | Correlation | Expected value(s) | Tag | Source and notes |
|---|---|---|---|---|
| gas :: test_sutton_gamma_0p7 | Sutton | Tpc 377.59 °R, Ppc 663.287 psia at SG 0.7 | FETCHED | GasCompressibility-py docs, Sutton page example output (aegis4048.github.io). Not Sutton (1985) itself. |
| gas :: test_wichert_aziz_epsilon_docs | Wichert-Aziz | ε 19.348 °R at CO2 0.10, H2S 0.05 | FETCHED | Same page. |
| gas :: test_wichert_aziz_ahmed_sour_gas_example | Wichert-Aziz, DAK, gas density | ε 20.735, Tpc' 368.64, Ppc' 630.44, Z 0.89 (chart), ρ 11.98 lb/ft3 | FETCHED | KSU PGE 362 lecture 6 PDF (Khamis 2015), text extracted. Reproduces an Ahmed ch. 2 example; book not consulted, example number MEMORY. |
| gas :: test_dak_vs_standing_katz_chart | DAK | 36 chart Z values, Tpr 1.2 to 3.0, Ppr 0.5 to 5.5 | FETCHED | zFactor R package vignette "Dranchuk-AbouKassem", getStandingKatzMatrix output. Package author's digitisation of the Standing-Katz (1942) chart. Worst DAK error 1.2% at Tpr 3. |
| gas :: test_hall_yarborough_vs_standing_katz_chart | Hall-Yarborough | same 36 values | FETCHED | Same. Worst error 0.8%. |
| gas :: test_dak_matches_independent_implementation | DAK | 8 values to 7 digits | FETCHED | zFactor vignette, its own DAK output. Cross-check of two implementations. This is what pins the A1 to A11 coefficients, which are MEMORY. |
| gas :: test_dak_ahmed_example_2_2 | DAK | Ppr 4.50, Tpr 1.67, Z 0.85 (chart) | FETCHED | TIU Reservoir Engineering I "Natural Gases Part II" PDF (N. Ali 2022), text extracted. Reproduces an Ahmed example; "2-2" is MEMORY. |
| gas :: test_z_low_pressure_limit_is_unity | DAK, H-Y | Z within 0.01 of 1 | COMPUTED | Physical limit. |
| gas :: test_dak_and_hall_yarborough_agree_in_common_range | DAK vs H-Y | within 1.5% | COMPUTED | Tolerance is my choice. |
| gas :: test_lge_gpsa_chart_point | Lee-Gonzalez-Eakin | 0.015 cP at SG 0.7, 212 °F, 725 psia, tolerance 6% | FETCHED | PetroSkills blog (Dec 2022 tip of the month) reporting a reading of GPSA Data Book Fig. 23-23. Two significant figures. Implementation gives 0.0142, 5% low. **LGE has no G1-grade published value yet.** |
| gas :: test_lge_reference_form | Lee-Gonzalez-Eakin | equation evaluated in the test | COMPUTED | Equation form FETCHED from PSU PNG 520 module 19 and LibreTexts 19.3. Paper not consulted. |
| gas :: test_lge_increases_with_density_and_temperature | Lee-Gonzalez-Eakin | trends | COMPUTED | |
| gas :: range-warning tests | Sutton, W-A, DAK, H-Y, LGE | limits coded in dry_gas.py | mixed | Sutton 0.57 to 1.68 and LGE 100 to 340 °F, 100 to 8000 psia FETCHED (search snippets, IHS Harmony page). Wichert-Aziz, DAK, Hall-Yarborough limits MEMORY. |
| gas :: DryGasPVT model tests | model wiring | consistency | COMPUTED | |
| oil :: test_standing_pb_ahmed_table | Standing Pb | inputs (T, Rs, SG, API) for 5 oils; Pb 2181, 2503, 1883, 2884, 3561 | MEMORY, **NEEDS HAND CHECK before M4** | Ahmed ch. 2 six-oil example. In the TIU lecture 6 PDF the input table and Pb answers are images and were not extracted. Five rows recompute to 0.03% of the remembered answers, but that is my computation agreeing with my memory. See "The sixth oil" below. |
| oil :: test_standing_bo_ahmed_table | Standing Bo | Bo 1.506, 1.487, 1.495, 1.571, 1.461 | FETCHED (answers), MEMORY (inputs) | The lecture's Bo error calculation was extractable text and lists these predicted values against measured 1.528, 1.474, 1.529, 1.570, 1.385. The inputs feeding them are still MEMORY. |
| oil :: test_standing_chart_example_1947 | Standing Pb, Bo | Pb 1930 psia, Bo 1.22 for Rs 350, SG 0.75, 30 API, 200 °F; Pb tolerance 2.5% | MEMORY, **NEEDS HAND CHECK before M4** | My recollection of the example printed on Standing's 1947 charts. Two web searches failed to confirm it. Equation gives 1890, 2.1% off. |
| oil :: test_standing_rs_is_inverse_of_pb | Standing | round trip | COMPUTED | |
| oil :: test_standing_out_of_range_warns | Standing | limits Pb 130 to 7000, T 100 to 258, Rs 20 to 1425, API 16.5 to 63.8, SG 0.59 to 0.95 | MEMORY | |
| oil :: test_vasquez_beggs_co_pengtools_example | Vasquez-Beggs co | 0.002907 1/MPa, i.e. 2.004e-5 1/psi; got 1.6% off | FETCHED (value), MEMORY (coefficients), **NEEDS HAND CHECK before M4** | pengtools "Vasquez and Beggs Oil Compressibility" example in SI form. The field-unit coefficients (-1433, 5, 17.2, -1180, 12.61) are MEMORY of Vasquez and Beggs (1980). |
| oil :: test_vasquez_beggs_undersaturated_viscosity_shape | V-B viscosity above Pb | equation evaluated in test, continuity, monotonic | COMPUTED, **NEEDS HAND CHECK before M4** | Form m = 2.6 p^1.187 10^(-3.9e-5 p - 5) FETCHED from TIU lecture 6 PDF and pengtools; paper not consulted. No numeric example. |
| oil :: test_vasquez_beggs_rs_pb_round_trip_and_bo | V-B Rs, Pb, Bo (alternates) | round trip; 15% and 5% of Standing | COMPUTED, **NEEDS HAND CHECK before M4** | Coefficient sets (Rs 0.0362/1.0937/25.724 and 0.0178/1.1870/23.931; Bo 4.677e-4/1.751e-5/-1.811e-8 and 4.670e-4/1.100e-5/1.337e-9) are MEMORY of the 1980 paper's Table 1. No published value checked. |
| oil :: test_beggs_robinson_pengtools_example | Beggs-Robinson | μod 17.44 cP, μob 8.24 cP at 137 °F, 22 API, Rs 90 | FETCHED | pengtools "Beggs and Robinson Oil Viscosity correlation" example. Coefficients also from that page. Paper not consulted. |
| oil :: test_beggs_robinson_out_of_range_warns | Beggs-Robinson | limits T 70 to 295, Rs 20 to 2070, p 0 to 5250, API 16 to 58 | FETCHED | pengtools range table; API range from a search snippet. |
| oil :: test_oil_density_stock_tank_limit | oil density | 62.4 × oil SG | COMPUTED | Definition. |
| oil :: BlackOilPVT model tests | model wiring | consistency, trends, GOR cap, schema | COMPUTED | |
| water :: test_mccain_bw_pengtools_example | McCain Bw | 1.022 at 3176 psia, 165 °F; ΔVwP -0.0047241, ΔVwT 0.027 | FETCHED | pengtools "Water formation volume factor". Coefficients also from that page. McCain (1990) not consulted. |
| water :: test_mccain_cw_pengtools_example | McCain cw | 2.6348e-6 1/psi at 3500 psia, 165 °F, 74,289.3 mg/L | FETCHED | pengtools "Water compressibility". Coefficients and range from that page. |
| water :: test_mccain_water_viscosity_pengtools_example | McCain viscosity | 0.45 cP at 1 atm, 0.52 cP at 3176 psia, 165 °F, 7.1 wt% | FETCHED | pengtools "Water viscosity". Coefficients from that page. 7.1 wt% = 71,000 ppm is my conversion. |
| water :: test_water_density_sc | water density at SC | 62.368 lb/ft3 pure; SG 1.0476 at 7.1 wt% (1% tolerance) | MEMORY (62.368, tautological), FETCHED (1.0476) | 62.368 is the constant in the coded equation, so that assertion only checks the constant. The density equation itself is MEMORY of McCain (1990). 1.0476 is stated in the pengtools viscosity example without derivation; equation gives 0.35% higher. |
| water :: test_mccain_rsw_pure_water_vs_culberson_mcketta | McCain Rsw | about 15 scf/stb at 200 °F, 3000 psia, tolerance 5% | MEMORY | My recollection of the Culberson-McKetta (1951) chart. Polynomial coefficients also MEMORY. Only the "within 5%" accuracy claim and the salinity-factor form were FETCHED (search snippets). Weakest value in the suite. |
| water :: test_mccain_out_of_range_warns | McCain | limits | mixed | Bw, cw, Rsw limits FETCHED; viscosity limits (100 to 400 °F, 26 wt%, 14,000 psia) MEMORY. |
| water :: test_baker_swerdloff_water_vs_crc_pure_water | Baker-Swerdloff gas-water | 71.99 mN/m, water against air at 25 °C | MEMORY | CRC Handbook value as I recall it. Not a PVT source; a physical check of the low-temperature end. |
| water :: test_baker_swerdloff_water_equation_form_and_trends | Baker-Swerdloff gas-water | equation evaluated in test | COMPUTED | Equation form FETCHED from pengtools "Gas/Water Interfacial Tension". Attribution to Beggs (2003) and Brill and Mukherjee (1999) is MEMORY. No numeric example located. |
| water :: test_baker_swerdloff_oil_equation_form_and_trends | Baker-Swerdloff gas-oil | equation evaluated in test; 25 to 35 dyne/cm band | COMPUTED (values), MEMORY (band) | Equation form FETCHED from pengtools "Gas/Oil Interfacial Tension". Original 1956 chart not consulted. No numeric example located. |

## Equation forms and coefficients

Separate from the test values, the correlation code itself has provenance:

| Correlation | Coefficients | Status |
|---|---|---|
| Sutton | MEMORY | Reproduces the GasCompressibility-py example to 0.007%, which is as far as a secondary source can take it. |
| Wichert-Aziz | MEMORY | Reproduces two independent secondary-source examples to 0.01%. |
| Dranchuk-Abou-Kassem | MEMORY | Reproduces zFactor's independent implementation to 1e-7 and the digitised chart to 1.2%. Effectively pinned. |
| Hall-Yarborough | MEMORY | Reproduces the digitised chart to 0.8%. |
| Lee-Gonzalez-Eakin | FETCHED form | PSU and LibreTexts pages. No numeric example beyond the GPSA chart reading. |
| Standing Rs, Pb, Bo | MEMORY | Bo pinned by the FETCHED Ahmed answers; Pb and Rs only by MEMORY answers. **NEEDS HAND CHECK before M4.** |
| Vasquez-Beggs (all four) | MEMORY | Only the co equation has any external check, and that is 1.6% from an SI-form example. **NEEDS HAND CHECK before M4.** |
| Beggs-Robinson | FETCHED form | pengtools page; reproduces its example. |
| McCain Bw, cw, viscosity | FETCHED form | pengtools pages. |
| McCain density, Rsw | MEMORY | No external numeric check beyond the 1.0476 SG and the recalled chart value. |
| Baker-Swerdloff | FETCHED form | pengtools pages. No numeric example anywhere. |

## The sixth oil in the Standing Pb table

Ahmed's example has six oils. Five are in the test. The sixth (Ahmed's oil #4, which I remember as T 237 °F, Rs 968 scf/stb, gas SG 0.898, 40.5 API, measured Pb 2884 and Bo 1.619, Standing predictions 2896 and 1.618) is not.

From the remembered inputs the implementation gives Pb 3040 psia (5.0% from the remembered answer) and Bo 1.635 (1.05% from the FETCHED answer 1.618). The other five rows agree to 0.03%, so the equation is coded correctly and the disagreement is in the inputs I remembered for this row. I tried solving for a gas SG that would reproduce Pb 2896: it needs 0.952, which then makes Bo worse (1.653). No single input change fixes both, so I could not tell which remembered value is wrong. The row was dropped rather than adjusted to pass. The hand check before M4 should restore it with the book's inputs.

## What a hand check needs

- Ahmed, Reservoir Engineering Handbook, ch. 2: the six-oil table and the Standing Pb and Bo solution tables. Confirm all inputs, restore oil #4, and confirm the example numbers cited in the gas tests.
- Standing (1947) or Standing (1977/1981): the chart-annotated example (350 scf/stb, 0.75, 30 API, 200 °F) and the equation coefficients.
- Vasquez and Beggs (1980), SPE 6719: Table 1 coefficients for Rs and Bo, the co equation, and the undersaturated viscosity equation.
- A Lee-Gonzalez-Eakin worked example with a printed viscosity, from McCain (1990) ch. 6 or Ahmed ch. 2, to close the LGE gap at 2%.
- McCain (1990) ch. 16: density equation, Rsw polynomial coefficients, and viscosity ranges.


---

# M2: single-phase gas VLP, gas IPR, exit choke

One published worked example with fully stated inputs was FETCHED for the VLP (gate G1).
Nothing with a printed rate was FETCHED for the gas IPR; its constants are tied down by
SI derivations (COMPUTED) and their textbook values are MEMORY.

## Sources consulted in M2

| Short name | What it is | How it was read |
|---|---|---|
| UTP report | N. Abdul Rahman, *Developing a Mathematical Model for Predicting the Bottom-hole Flowing Pressure of a Gas Well*, Universiti Teknologi PETRONAS final-year project report, utpedia.utp.edu.my/id/eprint/10676 (PDF, 75 pages). | Downloaded, text extracted with pypdf. Sections 4.2 (manual calculation), 4.3 (spreadsheet), Tables 1 to 3. Secondary source: reproduces the Cullender and Smith (1956) method; states its nine-well data come from "an SPE paper", not named. |
| petroleumoffice.com "Gas Well Deliverability" | Vendor documentation page. | Fetched. Gives the pseudo-pressure IPR with 1424 T, a D-factor form attributed to Jones, Blount and Glaze (1976), and "beta = 1.88e10 / k^1.2" labelled Geertsma. The D and beta forms on that page do not match the textbook forms used here and were **not** used; see the equation table. |
| Search snippets | Google results for the beta correlations and for the Cullender-Smith example. | A WVU thesis snippet confirms Geertsma (1974) uses exponents 1/2 on k and 5.5 on porosity; a snippet of a Cullender-Smith spreadsheet example mentions roughness 0.0006 in. No constants beyond that. |

Blocked (HTTP 403 or refused): GlobalSpec Appendix E example, ScienceDirect "Cullender" topic page, ResearchGate C-S validation paper, WVU thesis PDF, petrowiki "Wellbore flow performance", PSU PNG 301 page, scribd.

## Values

| Test (file :: function) | What | Expected value(s) | Tag | Source and notes |
|---|---|---|---|---|
| vlp :: test_cullender_smith_utp_example_top_down | single-phase gas march, top-down | Pwf 2658 psia (hand, 2 steps + Simpson) and 2662 psia (spreadsheet); midpoint 2421 psia at 3409 ft; f 0.019133. Inputs: gamma 0.65, Ptf 2175 psia, Ttf 118 degF, Twf 216 degF, L 6818 ft vertical, d 2.441 in, roughness 0.0023 in, q 6300 Mscf/d. Tolerance 2% (G1). | FETCHED | UTP report sections 4.2 and 4.3. The report uses Standing pseudo-criticals (Ppc 667, Tpc 366) and an explicit Z fit; this code uses Sutton (670.1, 365.1) and DAK. Implementation gives 2657.1 psia: 0.03% from the hand value, 0.18% from the spreadsheet. Colebrook f at the wellhead 0.01952 vs the report's Jain-form 0.0195 / 0.019133. |
| vlp :: test_cullender_smith_utp_example_bottom_up_round_trip | march up from the computed Pwf | returns Ptf within 0.05 psi | COMPUTED | |
| vlp :: test_march_matches_own_cullender_smith | 2-step C-S with this code's PVT and friction | within 0.3% of the march | COMPUTED | Isolates the integrator from the correlation chain. C-S form in the test: 18.75 gamma L = int (p/TZ) dp / [0.001 (p/TZ)^2 + F^2], F^2 = 0.6716 f_Moody q^2/d^5. |
| vlp :: test_cullender_smith_constant_derivation | the 18.75 and 0.6716 | derived from M_air/R and the momentum balance | COMPUTED | 18.75 = 1000 (M_air/R)/144 to 0.2%. Textbook F^2 = 2.6665 f q^2/d^5 with Fanning f (MEMORY, Lee and Wattenbarger / Ikoku): 2.6665/4 = 0.6666 vs derived 0.6716 (0.7%, standard-condition constants). |
| vlp :: test_utp_field_wells_against_report_cullender_smith (9 wells) | march vs the report's C-S spreadsheet | A13 2665, A27 2694, B37 2978, B25 2981, B63 2932, C18 3295, C19 3107, D23 3421, D40 2947 psia; tolerance 2% (G1) | FETCHED (values), MEMORY (roughness) | UTP report Table 2 (repeated as Table 8) and Table 3. Inputs per well: Depth, Gas gravity, Length of tubing, Flow rate MMscf/d, Flowing (wellhead) pressure, Tubing temperature, Flowing well temperature, Diameter. The tubing length is used as the vertical flow length; the Depth column (80 to 90 ft deeper) is unused. Roughness is not stated; the Cullender and Smith (1956) standard 0.0006 in absolute roughness (MEMORY) is used. With that this code sits 0.7% to 1.6% **below** the report on all nine (A13 -0.74, A27 -0.85, B37 -1.25, B25 -1.23, B63 -1.30, C18 -1.46, C19 -1.62, D23 -1.40, D40 -1.26%). **Gravity finding:** the shortfall is a near-constant 3.7 to 5.5% (mean 4.6%) of the total wellhead-to-bottomhole pressure gain across friction shares of 27% to 54%. In the C-S form the whole right-hand side is 18.75 gamma L, so only gravity or length scales the static and friction gains together; a Z-factor difference acts with opposite sign on the two and cannot be uniform. Length is ruled out by the report's own columns (Depth is only 1 to 1.6% longer than Length). Rerunning at 1.05 x gamma moves the mean error vs the report from -1.23% to +0.15% with a 0.3% spread. Likely cause: the table lists separator gas gravity while the report's spreadsheet or its source paper used well-stream gravity (the report's introduction says the gas equivalent of produced liquid is used to modify rate and gravity for condensate wells). The tests stay on the tabulated gravity. |
| vlp :: test_utp_field_wells_against_measured_summary (8 wells) | march vs measured Pwf | A13 2659.10, A27 2693.35, B37 2955.08, B25 2969.99, B63 2909.30, C18 3273.15, C19 3074.28, D23 3407.78 psia; mean abs error < 1.0%, max < 1.5% | FETCHED | Same tables, D40 excluded (next row). With 0.0006 in roughness and the tabulated gravity this code: mean 0.70%, max 1.02% (D23), all low; at 1.05 x gamma it is +0.2% to +1.1% high on all eight. The report's own C-S errors on these eight run 0.02% to 1.1%, all high or equal. |
| vlp :: test_utp_well_d40_is_a_data_outlier | D40 | measured 3023.65 psia; report C-S 2947 (-2.5%); this code 2910 (-3.8%) | FETCHED | D40's measured pressure is inconsistent with its stated inputs: two independent calculations both undershoot it by more than 2%, while on the other eight wells the report matches or exceeds the measured value. Likely a liquid-loaded column or a data error in the source table. The test asserts both undershoots exceed 2% and that the report is not below measured on the other eight; D40 stays in the report comparison and is excluded from the measured summary. |
| vlp :: test_static_column_matches_fine_euler | q = 0 | 1-ft Euler integration of rho/144 | COMPUTED | |
| vlp :: test_step_size_convergence | max step 200/0.5 psi vs 25/0.01 psi | within 0.1 psi | COMPUTED | Spec section 6 target. |
| vlp :: test_march_lands_on_conduit_boundaries, test_acceleration_term_..., test_upward_march_reports_choke_inside, test_top_down_march_from_choked_exit_is_regular | integrator behaviour | | COMPUTED | |
| ipr :: test_pseudo_pressure_ideal_limit | m(p) table | p^2/(mu Z) for constant mu Z | COMPUTED | Nodes exact; between nodes linear interpolation error h^2/(4 p^2). |
| ipr :: test_ipr_constant_1422_derived_from_si | 1422 | radial Darcy integral in SI converted to Mscf/d, md, ft, degR, psia^2/cp | VERIFIED | Confirmed by independent hand derivation from Darcy radial flow in field units at standard conditions of **14.7 psia and 60 degF** (owner check, 21 Sep 2026). The test derivation gives 1422.4 with the code's P_SC 14.696 psia. Textbook attribution (Lee 1982, Ahmed ch. 8) remains MEMORY but is no longer load-bearing. The petroleumoffice page (FETCHED) prints 1424, the variant with slightly different standard-condition constants. |
| ipr :: test_non_darcy_d_constant_derived_from_si | 2.222e-15 | Forchheimer integrated radially: D = beta rho_sc k h / (2 pi mu h_p^2 r_w) converted to field units | VERIFIED | Confirmed by independent hand derivation from the general form D = 2.715e-15 beta k M p_sc / (h mu r_w T_sc) with M = 28.97 gamma, at standard conditions of **14.7 psia and 60 degF** (owner check, 21 Sep 2026). The test derivation gives 2.2224e-15. Form D = 2.222e-15 gamma k h beta/(mu r_w h_p^2) as in Ahmed ch. 8 (attribution MEMORY). The petroleumoffice Jones-Blount-Glaze form D = 3.161e-12 beta gamma T/(k h r_w^2 mu) is a different parametrisation and was not used. |
| ipr :: test_geertsma_field_constant_from_cgs | 48511 | 0.005/(phi^5.5 sqrt(k)) in 1/cm, cm^2 converted to 1/ft, md | VERIFIED | Dimensionally consistent form beta = 0.005/(phi^5.5 k^0.5) confirmed against Elsanoose et al., Energies 2022, 15, 7616, eq. 5, citing Geertsma, SPEJ Oct 1974 (SPE-4706-PA); field constant 48,511 (beta 1/ft, k md) confirmed by hand conversion (owner check, 21 Sep 2026). Code value 48511.339 = 0.005 / sqrt(9.869233e-12) x 30.48. |
| ipr :: beta_jones | 6.15e10 / k^1.55 (k md, beta 1/ft) | trends only in tests | VERIFIED | Confirmed against Elsanoose et al., Energies 2022, 15, 7616, eq. 7, citing Jones, SPE 16949 (1987) (owner check, 21 Sep 2026). Default beta correlation (spec open question 2 still open; chosen because it needs only k). |
| ipr :: beta_firoozabadi_katz | **as coded: beta = 2.6e10 / k^1.2**, k in md, beta in 1/ft | trends only in tests | MEMORY, **NEEDS HAND CHECK before G3** | Source: the M2 session's recollection of a textbook fit attributed to Firoozabadi and Katz (1979), JPT 31(2) 211-216; no page or equation number can be cited. The original 1979 JPT paper presents beta vs permeability as a chart, and the published equation forms are later curve fits by other authors, so the specific fit (author, constant, exponent, units) must be attributed before this correlation is offered as more than a placeholder. |
| ipr :: remaining GasIPR tests | inverses, monotonicity, Darcy limit, user beta, h_p | | COMPUTED | rate(p_wf) turns over by ~0.1% a few hundred psi above atmospheric because D carries mu(p_wf); the AOF is taken as the maximum of the curve. |
| partial_penetration :: test_papatzacos_hand_value | Papatzacos pseudo-skin | h 100, h_p 20, h_1 0, r_w 0.35, kv/kh 1 gives s_pp 15.46; tolerance 0.5% | COMPUTED | Owner's independent hand calculation of the coded formula (21 Sep 2026). Confirms the implementation, not the formula: the formula itself is MEMORY (equation table). Code gives 15.462. |
| partial_penetration :: test_brons_marting_agrees_within_10_percent | Brons-Marting cross-check (test-only) | same case; s_BM = (1/b - 1)(ln h_D - G(b)), G = 2.948 - 7.363 b + 11.45 b^2 - 4.675 b^3, h_D = (h/r_w) sqrt(kh/kv); agree within 10% | MEMORY | Brons and Marting (1961) form and polynomial fit for a top-placed interval, recalled, paper not consulted. Papatzacos 15.46 vs Brons-Marting 15.04 (2.8%). |
| partial_penetration :: limits, symmetry, centred, monotonic, D and skin combination tests | s_pp = 0 at h_p = h (1e-10); top and bottom placement identical (1e-10); centred < top; s_pp rises as h_pD and kv/kh fall; D at h_p = h equals 2.222e-15 beta gamma k/(mu r_w h); D scales 1/h_p^2; s_total = s_pp + (h/h_p) s_d; kv_kh defaults to 0.1 with a flag | | COMPUTED | Algebraic properties of the coded formula. The h/h_p scaling of the mechanical skin is MEMORY (standard practice: damage skin measured over the open interval, referred to the full pay). |
| solver :: test_partial_penetration_note_and_kv_kh_warning, ..._explicit_kv_kh_and_offset, ..._thin_interval_warns, ..._silent_at_full_pay, test_open_interval_must_fit_in_net_pay | notes and warnings | note carries s_pp, h_pD, kv/kh; warning when kv_kh is defaulted; warning when h_pD < 0.05; symmetric rate for top and bottom placement; h_1 + h_p <= h enforced | COMPUTED | The 0.05 threshold is a modelling choice, not a published range. |
| exit :: test_sonic_velocity_ideal_gas_limit | c at 20 psia | sqrt(k Z R T g_c/M) | COMPUTED | k = cp/cv = 1.28 default is MEMORY (typical for 0.6 to 0.7 gravity sweet gas); no published value checked. Listed as an uncertainty in the result warnings. |
| exit :: choke tests | Mach = 1 at p* > ambient; linear scaling of p* with rate | | COMPUTED | |
| friction :: test_colebrook_smooth_pipe_moody_value | f at Re 1e5, smooth | 0.018, 2% | MEMORY | Moody chart / Prandtl smooth-pipe law 0.01799. |
| friction :: other tests | Colebrook self-consistency, laminar, rough limit, Re units | | COMPUTED | Colebrook-White form itself is MEMORY (standard). |
| nodal, geometry, temperature, solver tests | synthetic curves, geometry arithmetic, example case behaviour | | COMPUTED | |
| choke :: test_parted_tubing_* , test_rate_invariant_to_geometry_above_the_choke, test_march_sonic_reset_matches_sonic_pressure, test_supersonic_safety_net, test_step_size_resets_at_conduit_boundary | internal choke at a downward narrowing | Mach <= 1 everywhere; choke reported at 500 ft; every pressure discontinuity is a recorded choke; rate identical (0.00000%) when the casing above the choke is changed from 8.681 to 12.415 in; p below the restriction equals sonic_pressure(); Mach > 1 elsewhere raises | COMPUTED | The reset-to-sonic-pressure treatment is a modelling decision (see the equation table). No published restricted-flow case checked. |
| solver :: test_partial_penetration_*, test_default_exit_temperature_warning, test_exit_temperature_above_reservoir_warns | warnings | fire and stay silent as specified | COMPUTED | The 2 to 6% rate understatement quoted in the exit-temperature warning is this code's own sensitivity (dry_gas_vertical, exit 250 to 60 degF: rate +6%, BHP -3%, exit p -9%), not a published figure. |
| solver :: test_dual_nodal_convergence_pressure_residual, nodal :: test_pressure_tolerance_tightens_beyond_rate_tolerance | dual convergence | residual within pressure_tol (0.5 and 0.05 psi) on a 2000 md IPR; synthetic curves | COMPUTED | |

## Equation forms and coefficients (M2)

| Item | Coefficients | Status |
|---|---|---|
| Single-phase gas gradient with acceleration term | derived; sonic velocity c^2 = k g_c (dp/drho)_T | COMPUTED. The choice to take the density derivative along an isentropic path (so the integrator singularity coincides with Mach 1) is a modelling decision, documented in `single_phase_gas.py`. |
| Internal choke at a restriction | at each downward narrowing, if Mach >= 1 at the continuity pressure the pressure is reset to the sonic pressure of the narrower conduit and the march continues; pressures above the restriction are a continuity estimate | COMPUTED modelling decision. Consistent with the exit treatment (Mach 1 at the controlling area); no contraction loss, no supersonic expansion above the throat. Spec 9.4 lists restrictions as a stretch item. |
| Cullender-Smith reference form (tests only) | 18.75, 0.6716 (Moody) / 2.6665 (Fanning) | COMPUTED / MEMORY as above |
| Gas IPR 1422 | | VERIFIED (owner hand derivation at 14.7 psia, 60 degF) |
| Non-Darcy D 2.222e-15 | | VERIFIED (owner hand derivation from 2.715e-15 beta k M p_sc/(h mu r_w T_sc), M = 28.97 gamma, 14.7 psia, 60 degF) |
| Beta: Jones 6.15e10 k^-1.55; Geertsma 0.005/(phi^5.5 k^0.5) cgs = 48511/(phi^5.5 k^0.5) field | | VERIFIED against Elsanoose et al. (2022) eqs. 7 and 5 and hand conversion |
| Non-Darcy D with the open interval: D = 2.222e-15 beta gamma k h/(mu r_w h_p^2) | | Constant VERIFIED (above); the h_p^2 form is MEMORY (Ahmed ch. 8). Reduces exactly to the full-pay form at h_p = h (tested). |
| Papatzacos (1987, SPE-13956-PA) partial-penetration pseudo-skin: h_pD = h_p/h, h_1D = h_1/h, r_D = (r_w/h) sqrt(kv/kh), A = 1/(h_1D + h_pD/4), B = 1/(h_1D + 3 h_pD/4), s_pp = (1/h_pD - 1) ln(pi/(2 r_D)) + (1/h_pD) ln[(h_pD/(2 + h_pD)) sqrt((A-1)/(B-1))] | | MEMORY: recalled form, paper not consulted in-session. Implementation confirmed by the owner's hand value (15.46) and cross-checked against Brons-Marting (MEMORY) to 2.8%. **NEEDS HAND CHECK**: compare the coded form with the paper's eq. for s_pp. |
| Skin combination s_total = s_pp + (h/h_p) s_d | | MEMORY (standard practice). |
| kv/kh default 0.1 when a partial interval is given without it | | Modelling choice; always warned, never silent. |
| Beta: Firoozabadi-Katz 2.6e10 k^-1.2 (k md, beta 1/ft) | | MEMORY. **NEEDS HAND CHECK before G3**: attribute the specific curve fit; the 1979 paper is a chart. |
| Colebrook-White, Swamee-Jain start | | MEMORY (standard forms) |
| Heat capacity ratio 1.28 | | MEMORY (typical value, not a correlation) |

## What a hand check needs (M2 additions)

- Cullender and Smith (1956), "Practical Solution of Gas-Flow Equations for Wells and Pipelines with Large Temperature Gradients", Trans. AIME 207: the worked example and the F^2 constant, to replace the secondary UTP source.
- The SPE paper behind the UTP report's nine-well table (the report does not name it): identify it, and establish its gravity basis (separator gas or well-stream), the roughness used, whether "flowing pressure" is at the wellhead, and whether D40 was producing liquid. A 5% gravity difference reproduces the report to 0.3%.
- Ahmed, Reservoir Engineering Handbook, ch. 8 (gas well performance): any example with a printed rate, to give the gas IPR a FETCHED numeric check (the 1422 and D constants themselves are now VERIFIED).
- Firoozabadi and Katz (1979) JPT: identify whose curve fit 2.6e10 k^-1.2 is (the paper itself gives a chart) and its units. Jones and Geertsma are done (Elsanoose et al. 2022, eqs. 7 and 5).
- GPSA Data Book or McCain: ideal-gas cp/cv of natural gas vs gravity and temperature, to replace the constant 1.28.
- Papatzacos (1987), SPE-13956-PA: confirm the pseudo-skin equation as coded in `core/ipr/partial_penetration.py` (the A, B and (A-1)/(B-1) form and the pi/(2 r_D) argument), and a printed example if the paper gives one. Brons and Marting (1961), SPE-1602-G, for the G(b) polynomial used only as a test cross-check.
