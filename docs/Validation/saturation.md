# Saturation pressures

## What this page checks

A gas condenses where its partial pressure is above its saturation pressure, the pressure of the gas in balance with its own ice or liquid. VULCAN computes the saturation pressure of each condensable gas from a short formula of the temperature. With a wrong saturation pressure, a wrong amount of gas stays in the atmosphere. Validation means that we compare a formula with data from elsewhere: measurements, published fits or reference tables. Four cases check the formulas for H$_2$S, S$_2$, S$_8$, NH$_3$, C and H$_2$SO$_4$. The last case checks with how much water a run starts above a cold trap, the layer that freezes out the most water; its reference is the pressure over water ice at 190 K. The [overview](index.md) lists all cases.

## H2S has the saturation pressure of the reference data

**Why this check exists.** The laboratory papers of the last century give pressures in cm Hg, mm Hg or atm, and VULCAN works in dyn/cm$^2$. The paper behind the H$_2$S formula uses cm Hg (Giauque & Blue (1936)[^cite-giauque1936], Eqs. 1 and 2). If the code reads cm Hg as mm Hg, the saturation pressure is 10 times too low, and nothing else in the run shows the error.

**What it tests.** The test computes the saturation pressure of H$_2$S at 7 temperatures from 187.66 K, the triple point, to 212.87 K, the boiling point at 1 atm. Each value must be equal to the reference to 1 %. At 4 temperatures of the ice, from 165 to 180 K, each value must be equal to the reference to 3.2 %. A second test, which compares numbers and has no plot, looks at 187.6 K, where the code changes from the law of the ice to that of the liquid. The 2 pressures must be equal to 0.5 %. The heats that follow from the slope of the pressure on the 2 sides must differ by the heat of fusion, to 10 %.

**How we know the right answer.** At the triple point the pressure is 0.232 bar, with an uncertainty of 0.005 bar, and at the boiling point it is 1.01325 bar by definition (Goodwin (1983)[^cite-goodwin1983]). The 5 values between them come from the equation of state in the NIST Chemistry WebBook[^cite-nist]. For the ice, the reference is Eq. (31) of Wu et al. (2026)[^cite-wu2026], with an uncertainty of 3.2 % in this range. The law of the liquid lies 7 to 24 % above it, so the test also fails if the code uses it for the ice. The slope of the pressure gives the heat that turns ice or liquid into gas. The heat for the ice is larger than the heat for the liquid by the heat of fusion, 2381.4 J/mol (Wu et al. (2026)). If the code used the same law on both sides of 187.6 K, the difference would be below 4 J/mol. The formula in VULCAN is the fit of Giauque & Blue (1936)[^cite-giauque1936] to their own measurements.

**Why it matters.** In a run that starts with a [cold trap](../Explanations/condensation.md#h2s-at-the-start-of-a-run), the saturated layer with the smallest ratio of the saturation pressure to the gas pressure sets how much H$_2$S the atmosphere above it holds.

![Saturation pressure of H2S against the temperature: the law in VULCAN, the values of NIST, the ice values of Wu et al. and the same law read in mm Hg](../assets/validation/saturation_h2s.svg#only-light){ width="80%" }
![Saturation pressure of H2S against the temperature: the law in VULCAN, the values of NIST, the ice values of Wu et al. and the same law read in mm Hg](../assets/validation/saturation_h2s_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K, the vertical axis the saturation pressure in bar on a logarithmic scale. The solid line is the law in VULCAN. The circles are the values of the NIST Chemistry WebBook, the squares the triple point and the boiling point, and the triangles the ice; the test asserts all of them. A pass means that they lie on the solid line. The dotted line is the same law with the pressure read in mm Hg, 10 times too low.

**Known limit.** The reference for the ice is not fully independent: the measurements of Giauque & Blue (1936) are among the data that Wu et al. (2026) fitted. The case checks the pressure and not a cloud: VULCAN has no reaction that turns H$_2$S into ice or liquid. The next cases test other gases.

??? info "Test details"
    - Reference: triple point and boiling point of Goodwin (1983)[^cite-goodwin1983]; equation of state of the NIST Chemistry WebBook[^cite-nist] at 190, 195, 200, 205 and 210 K; Eq. (31) of Wu et al. (2026)[^cite-wu2026] at 165, 170, 175 and 180 K
    - Tolerance: `rtol=0.01` for the liquid; `rtol=0.032` for the ice, the uncertainty of the reference; `rel=0.005` between ice and liquid at 187.6 K; `rel=0.1` for the heat of fusion
    - Test ids: `tests/test_build_atm.py::test_h2s_saturates_at_its_triple_and_boiling_points`, `tests/test_build_atm.py::test_h2s_melts_where_the_law_changes_from_ice_to_liquid`
    - Command: `pytest tests/test_build_atm.py -k h2s` (add `--validation-plots` to write the plot pair)

## Sulfur vapour has the pressures over liquid and solid sulfur

**Why this check exists.** Sulfur vapour is a mixture of molecules from S$_2$ to S$_8$. VULCAN has 2 laws for S$_2$ and 2 for S$_8$: below 413 K the law over solid sulfur, above it the law over liquid sulfur. An exchange of the 2 laws or of the 2 gases would move the sulfur clouds.

**What it tests.** The test compares the saturation pressures of S$_8$ and S$_2$ with the reference:

| Sulfur | Temperatures | S$_8$ agrees to | S$_2$ agrees to |
|---|---|---|---|
| liquid | 8 from 420 to 700 K | 5 % | 10 % |
| solid | 8 from 250 to 360 K | 25 % | 25 % |

At 412.9, 413.0 and 413.1 K, around the change of law, both gases must agree with the reference for the liquid to 3 %.

**How we know the right answer.** Lyons (2008)[^cite-lyons2008] gives a fit for each molecule over the liquid. Over the solid, the paper takes the measured total pressure over orthorhombic sulfur and divides it between the molecules in the ratios of the liquid.

**Why it matters.** Sulfur can form haze in cool atmospheres with volcanic gas. The saturation pressure of S$_8$ sets the height at which it condenses.

![Saturation pressure of S8 and S2 against temperature: the laws in VULCAN and the values of Lyons (2008) over liquid and solid sulfur](../assets/validation/saturation_sulfur.svg#only-light){ width="80%" }
![Saturation pressure of S8 and S2 against temperature: the laws in VULCAN and the values of Lyons (2008) over liquid and solid sulfur](../assets/validation/saturation_sulfur_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K, the vertical axis the saturation pressure in bar on a logarithmic scale. The lines are the laws in VULCAN. The circles are the reference over the liquid and the triangles over the solid. A pass means that the symbols lie on the line of their gas. The plot does not show the checks around 413 K.

**Known limit.** The laws in VULCAN are a second fit of Zahnle et al. (2016)[^cite-zahnle2016] to the results of the same paper, so the case checks the transfer and not the measurements. Over the solid, VULCAN is 17 to 21 % too high for S$_8$, and 15 % too low to 10 % too high for S$_2$. The solid is orthorhombic sulfur, which is stable below 368 K. Above this temperature the paper gives another fit for monoclinic sulfur, which this case does not use.

Sulfur melts at 388 K[^cite-janaf], but VULCAN changes from the solid to the liquid at 413 K. No test covers the range between them, because the 2 fits of the paper do not meet there: at 388 K the pressure over the liquid is 2.4 times that over the solid, although both must be equal at the melting point. The paper made the fit for the liquid from data at 473 to 673 K and uses it above 392 K. The other molecules, S$_3$ to S$_7$, are not tested.

??? info "Test details"
    - Reference: Lyons (2008)[^cite-lyons2008], Eq. (2) with Table 1 for the liquid, Eq. (4) for the solid
    - Tolerance: liquid `rtol=0.05` for S$_8$ and `rtol=0.10` for S$_2$; solid `rtol=0.25`; `rtol=0.03` at 412.9, 413.0 and 413.1 K
    - Test id: `tests/test_build_atm.py::test_sulfur_vapour_has_the_pressures_over_liquid_and_solid_sulfur`
    - Command: `pytest tests/test_build_atm.py::test_sulfur_vapour_has_the_pressures_over_liquid_and_solid_sulfur` (add `--validation-plots` to write the plot pair)

## Ammonia and carbon have the pressures of the tables

**Why this check exists.** The laws of NH$_3$ and C are short fits. A wrong unit or a large error in a coefficient gives no error message.

**What it tests.** The test computes the pressure of NH$_3$ at 195.49 K, near its triple point, and at 239.83 K, its boiling point at 1 atm. Both must agree with the reference to 2 %. It computes the pressure of C at 5 temperatures from 1500 to 3500 K, which must agree to 10 %, and the heat of sublimation of C from the slope of its law at 2000 K, which must agree to 1 %.

**How we know the right answer.** The values of NH$_3$ come from the NIST Chemistry WebBook[^cite-nist]. For C, the JANAF tables[^cite-janaf] give the formation constant of the gas of single C atoms from graphite. This constant is equal to the saturation pressure in bar. Their heat of sublimation at 2000 K is 716.6 kJ/mol.

**Why it matters.** NH$_3$ forms clouds in cold atmospheres such as that of Jupiter. Carbon can condense in hot gas that is rich in carbon.

![Saturation pressure of NH3 and C against temperature: the laws in VULCAN and the values of the tables](../assets/validation/saturation_ammonia_carbon.svg#only-light){ width="80%" }
![Saturation pressure of NH3 and C against temperature: the laws in VULCAN and the values of the tables](../assets/validation/saturation_ammonia_carbon_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axes are the temperature in K, the vertical axes the saturation pressure in bar on a logarithmic scale; NH$_3$ is on the left and C on the right. A pass means that the circles lie on the line.

**Known limit.** NH$_3$ is tested at the 2 ends of its liquid range up to 1 atm, not over its ice below 195 K. The law of C counts only single atoms, not C$_2$ or C$_3$.

??? info "Test details"
    - Reference: NIST Chemistry WebBook[^cite-nist] for NH$_3$; JANAF tables[^cite-janaf], C(g), logarithm of the formation constant, for C
    - Tolerance: `rtol=0.02` for NH$_3$ (largest difference 1.4 %); `rtol=0.10` for C (8.1 %); `rel=0.01` for the heat of sublimation
    - Test id: `tests/test_build_atm.py::test_ammonia_and_carbon_have_the_saturation_pressures_of_the_tables`
    - Command: `pytest tests/test_build_atm.py::test_ammonia_and_carbon_have_the_saturation_pressures_of_the_tables` (add `--validation-plots` to write the plot pair)

## Sulfuric acid has the pressure of its heat and entropy

**Why this check exists.** The law of H$_2$SO$_4$ gives a pressure in atm, and VULCAN works in dyn/cm$^2$. Without the conversion, the saturation pressure would be a million times too low.

**What it tests.** The test computes the saturation pressure at 8 temperatures from 338 to 445 K, the range of the measurements. The natural logarithm of the pressure must agree with that of the reference to 0.025, which is 2.5 % in pressure. The heat of vaporisation from the slope must be 84.4 kJ/mol, to 0.1 %.

**How we know the right answer.** Ayers et al. (1980)[^cite-ayers1980] measured the pressure and give the heat of vaporisation, $\Delta H$ = 84.4 kJ/mol, and the entropy of vaporisation, $\Delta S$ = 135.2 J/(K mol). With these, $\ln p = \Delta S/R - \Delta H/(R\,T)$, where $p$ is the pressure in atm, $R$ the gas constant and $T$ the temperature in K.

**Why it matters.** H$_2$SO$_4$ forms the clouds of Venus. Its saturation pressure sets their base.

![Saturation pressure of H2SO4 against temperature: VULCAN and Ayers et al. (1980), and their difference](../assets/validation/saturation_sulfuric_acid.svg#only-light){ width="80%" }
![Saturation pressure of H2SO4 against temperature: VULCAN and Ayers et al. (1980), and their difference](../assets/validation/saturation_sulfuric_acid_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K. The upper panel shows the saturation pressure in bar on a logarithmic scale: the line is the reference and the circles are VULCAN. The lower panel shows the difference in %, with dashed lines at the tolerance. A pass means that all circles lie between the dashed lines.

**Known limit.** The law in VULCAN is Eq. 5 of the same paper, so the case checks the numbers and the unit, not the measurement. Water in the droplets lowers the pressure, which VULCAN does not include.

??? info "Test details"
    - Reference: Ayers et al. (1980)[^cite-ayers1980], heat and entropy of vaporisation
    - Tolerance: `atol=0.025` on the logarithm of the pressure (largest difference 0.017); `rtol=1e-3` on the heat
    - Test id: `tests/test_build_atm.py::test_sulfuric_acid_saturates_with_the_heat_and_entropy_of_ayers_et_al`
    - Command: `pytest tests/test_build_atm.py::test_sulfuric_acid_saturates_with_the_heat_and_entropy_of_ayers_et_al` (add `--validation-plots` to write the plot pair)

## A cold column starts with the water of its cold trap

**Why this check exists.** Water freezes out where its saturation pressure is smallest compared with the pressure of the gas. This place is the cold trap: the layers above can only have the water that passes it. If the start of a run ignores the trap, the upper atmosphere begins with far too much water.

**What it tests.** The test starts a run of VULCAN in a column of H$_2$ that is 190 K everywhere, with 1 % water, 0.5 % CH$_4$ and `use_ini_cold_trap = True`. The saturation pressure is the same in every layer. Its ratio to the total pressure is smallest in the bottom layer, where the pressure is highest, so this layer is the trap. Every layer must start with the same mixing ratio of water: the saturation pressure at 190 K divided by the pressure of the bottom layer, to 5 %.

**How we know the right answer.** Murphy & Koop (2005)[^cite-murphy2005] give the saturation pressure over ice from its heat of sublimation and heat capacity, fitted to measurements. At 190 K it is 0.0324 Pa.

**Why it matters.** Water above the trap is split by the light of the star and gives the hydrogen that escapes.

![Water vapour pressure over ice and liquid water with the initial pressure in the cold trap at 190 K](../assets/validation/water_cold_trap.svg#only-light){ width="80%" }
![Water vapour pressure over ice and liquid water with the initial pressure in the cold trap at 190 K](../assets/validation/water_cold_trap_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The left panel shows saturation pressure in Pa on a logarithmic scale against temperature in K. The solid line is for ice and the dashed line for supercooled water. The dot shows the initial water partial pressure in the bottom layer of VULCAN. The right panel compares the 3 pressures at 190 K on a linear scale. The dot must lie in the shaded band within 5 % of the ice value (square). The pressure over liquid water (triangle) is about twice that over ice.

**Known limit.** VULCAN starts with 3.7 % more water than the reference. Of this, 2.7 % comes from its law, which takes 0 °C as 273.0 K. The remaining 1 % comes from the scaling of the gases to a sum of 1 after the water has left. The case tests one temperature. Supercooled water would give twice the pressure of ice, so the case does find an exchange of the laws for ice and for liquid.

??? info "Test details"
    - Reference: Murphy & Koop (2005)[^cite-murphy2005], Eq. (7) for ice and Eq. (10) for liquid water
    - Tolerance: `rtol=0.05` for the water in every layer. The liquid pressure must lie outside this band. Its ratio to the ice pressure must be 2.0 ± 0.05 (half a unit in the last decimal place).
    - Regression check: with `use_lowT_limit_rates = True` the code gives H + C$_2$H$_4$ + M → C$_2$H$_5$ + M the rate coefficient 3.7 × 10$^{-30}$ cm$^6$/s in every layer at 300 K or below. The test checks every layer of the 190 K column to `rtol=1e-3`
    - Test id: `tests/test_vulcan_smoke.py::test_a_cold_column_starts_with_the_water_of_its_cold_trap`
    - Command: `pytest tests/test_vulcan_smoke.py::test_a_cold_column_starts_with_the_water_of_its_cold_trap --validation-plots`

[^cite-giauque1936]: W. F. Giauque, R. W. Blue, *[Hydrogen Sulfide. The Heat Capacity and Vapor Pressure of Solid and Liquid. The Heat of Vaporization. A Comparison of Thermodynamic and Spectroscopic Values of the Entropy](https://doi.org/10.1021/ja01296a045)*, Journal of the American Chemical Society, 58, 831-837, 1936. [SciX](https://scixplorer.org/abs/1936JAChS..58..831G/abstract).
[^cite-goodwin1983]: R. D. Goodwin, *Hydrogen sulfide provisional thermophysical properties from 188 to 700 K at pressures to 75 MPa*, National Bureau of Standards report NBSIR 83-1694, 1983. Values as listed in the NIST Chemistry WebBook, <https://webbook.nist.gov/cgi/cbook.cgi?ID=C7783064&Mask=4>.
[^cite-nist]: E. W. Lemmon, I. H. Bell, M. L. Huber, M. O. McLinden, *[Thermophysical Properties of Fluid Systems](https://doi.org/10.18434/T4D303)*, in NIST Chemistry WebBook, NIST Standard Reference Database Number 69, P. J. Linstrom, W. G. Mallard (eds.), National Institute of Standards and Technology, read on 24 December 2026.
[^cite-wu2026]: W. Wu, M. T. J. Barwood, P. E. Falloon, X. Xiao, E. F. May, *[An Equation of State for Solid Phase I of H2S](https://doi.org/10.1063/5.0352650)*, Journal of Physical and Chemical Reference Data, 55, 043107, 2026.
[^cite-lyons2008]: J. R. Lyons, *[An estimate of the equilibrium speciation of sulfur vapor over solid sulfur and implications for planetary atmospheres](https://doi.org/10.1080/17415990802195615)*, Journal of Sulfur Chemistry, 29, 269-279, 2008.
[^cite-zahnle2016]: K. Zahnle, M. S. Marley, C. V. Morley, J. I. Moses, *[Photolytic Hazes in the Atmosphere of 51 Eri b](https://doi.org/10.3847/0004-637x/824/2/137)*, The Astrophysical Journal, 824, 137, 2016. [SciX](https://scixplorer.org/abs/2016ApJ...824..137Z/abstract).
[^cite-ayers1980]: G. P. Ayers, R. W. Gillett, J. L. Gras, *[On the vapor pressure of sulfuric acid](https://doi.org/10.1029/GL007i006p00433)*, Geophysical Research Letters, 7, 433-436, 1980. [SciX](https://scixplorer.org/abs/1980GeoRL...7..433A/abstract).
[^cite-janaf]: T. C. Allison, *[NIST-JANAF Thermochemical Tables](https://doi.org/10.18434/T42S31)*, NIST Standard Reference Database 13, National Institute of Standards and Technology, 2013.
[^cite-murphy2005]: D. M. Murphy, T. Koop, *[Review of the vapour pressures of ice and supercooled water for atmospheric applications](https://doi.org/10.1256/qj.04.94)*, Quarterly Journal of the Royal Meteorological Society, 131, 1539-1565, 2005. [SciX](https://scixplorer.org/abs/2005QJRMS.131.1539M/abstract).
