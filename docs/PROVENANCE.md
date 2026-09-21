# Provenance of PVT validation values (M1, gate G1)

Every number a PVT unit test compares against is listed here with how it was obtained.
The tags are also used in the test comments.

| Tag | Meaning |
|---|---|
| FETCHED | Read from the named web page or PDF during the M1 session (21 Sep 2026). Secondary source unless the original paper is named. |
| MEMORY | Recalled from a publication. Not verified against that publication this session. |
| COMPUTED | The expected value is the equation evaluated in the test itself, or an internal-consistency or trend check. Confirms the code matches an equation form, not that the form or coefficients are right. |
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
