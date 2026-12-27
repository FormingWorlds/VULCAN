# Saturation pressures and cold clouds

## What this page checks

A gas condenses where its partial pressure is above its saturation pressure, the pressure of the gas in balance with its own ice or liquid. For 5 gases VULCAN reads this pressure from [tables](../Explanations/condensation.md#saturation-vapor-pressures) that AGNI, the climate model of PROTEUS, wrote. With a wrong saturation pressure, a wrong amount of gas stays in the atmosphere. This page compares the 5 tables with AGNI, 2 of them also with reference data, and the water of a whole column with that of AGNI. Each case says why the check exists, what it tests, how we know the right answer and why it matters. The [overview](index.md) lists all cases.

## Water has the saturation pressure of the standard

**Why this check exists.** A short formula for the saturation pressure of water is a fit to cool conditions. In the hot steam of a young rocky planet it can be wrong by a third.

**What it tests.** The test compares the pressure in VULCAN at 7 temperatures from 200 to 640 K with the standard, and at 400 temperatures from 190 to 647 K the largest difference. It must stay below 0.5 %.

**How we know the right answer.** The reference is the equation of state of water that the International Association for the Properties of Water and Steam (IAPWS) adopted (Wagner & Pruss (2002)[^cite-wagner2002]). Its authors give 2 short equations for the saturation pressure, Eq. 2.5 for the liquid and Eq. 2.21 for ice. The test calculates them, and VULCAN interpolates its table. So the case finds an error of the unit, of the table and of the interpolation.

**Why it matters.** The water that stays above a cloud follows the saturation pressure at the cloud. This water absorbs heat and light, and its hydrogen can escape.

![Deviation of the saturation pressure of water from the standard, for VULCAN and for a common fit](../assets/validation/saturation_water.svg#only-light){ width="80%" }
![Deviation of the saturation pressure of water from the standard, for VULCAN and for a common fit](../assets/validation/saturation_water_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K, the vertical axis the deviation from the standard in percent. The solid line is VULCAN; a pass means that it stays inside the grey band of 0.5 %. The dotted line is the fit that Ackerman & Marley (2001)[^cite-ackerman2001] give for clouds in giant planets and brown dwarfs. It is good below 350 K. At 500 K it is 7 % too low, and at 640 K 30 %.

??? info "Test details"
    - Reference: Wagner & Pruss (2002)[^cite-wagner2002], Eqs. 2.5 and 2.21
    - Tolerance: `rtol=5e-3`
    - Test id: `tests/test_saturation.py::test_water_has_the_saturation_pressure_of_the_standard`
    - Command: `pytest tests/test_saturation.py::test_water_has_the_saturation_pressure_of_the_standard` (add `--validation-plots` to write the plot pair)
    - Related test: `tests/test_saturation.py::test_steam_without_a_liquid_loses_nothing`: steam at 800, 1,048, 2,000 and 3,000 K keeps all its water

## The tables of 5 gases have the pressures of AGNI

**Why this check exists.** VULCAN interpolates stored tables and does not call AGNI. If AGNI gets a new curve, or if the rows are too far apart where a curve bends, the 2 codes put a cloud at different heights.

**What it tests.** A unit test compares the pressures of H$_2$O, NH$_3$, H$_2$S, S$_2$ and S$_8$ in VULCAN with stored pressures of AGNI, at 210 to 240 temperatures per gas. All but 5 of them lie between the rows, 10 within 0.5 K of each bend. A nightly test writes the tables again with AGNI and compares each row and each of these temperatures.

**How we know the right answer.** The reference is AGNI itself, commit `a0647c83`: the functions `get_Psat` for the pressure and `get_Lv` for the heat of evaporation. The case shows that the 2 codes agree. It does not show that a curve is right; for water and H$_2$S the other cases of this page do.

**Why it matters.** In PROTEUS, AGNI computes the temperature and removes the water of its clouds, and VULCAN computes the chemistry of the same atmosphere.

![Largest difference between the saturation pressures of VULCAN and AGNI against the temperature, for 5 gases](../assets/validation/saturation_agni.svg#only-light){ width="80%" }
![Largest difference between the saturation pressures of VULCAN and AGNI against the temperature, for 5 gases](../assets/validation/saturation_agni_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K, the vertical axis the size of the difference in percent on a logarithmic scale. Each point is the largest difference in a range of 25 K. A pass means that all points lie below the dashed line at 0.1 %. The largest difference is 0.02 %, for water at 273.2 K, where the curve bends from ice to liquid. The lines of S$_2$ and S$_8$ leave the plot at the bottom in cold gas: there the curve is constant, and the difference is below 10$^{-6}$ %.

??? info "Test details"
    - Reference: AGNI, commit `a0647c83`, `tests/validation/data/agni_saturation.csv`, written by `tools/saturation_tables.jl`
    - Tolerance: `rtol=1e-3` for the pressure and for the heat of evaporation
    - Test ids: `tests/test_saturation.py::test_the_tables_have_the_pressures_of_agni`, `tests/test_agni_run.py::test_the_saturation_tables_hold_the_values_of_agni`
    - Command: `pytest tests/test_saturation.py -k agni` (add `--validation-plots` to write the plot pair); the nightly test needs AGNI in the folder `AGNI_SATURATION`

## H2S has the saturation pressure of the reference data

**Why this check exists.** The tables give the pressure in Pa, and VULCAN works in dyn/cm$^2$. If the code forgets the factor of 10 between them, the saturation pressure is 10 times too low, and nothing else in the run shows the error.

**What it tests.** The test computes the saturation pressure of H$_2$S at 7 temperatures from 187.66 K, the triple point, to 212.87 K, the boiling point at 1 atm. Each value must be equal to the reference to 1 %. At 4 temperatures of the ice, from 165 to 180 K, each value must be equal to the reference to 3.2 %. A second test, which compares numbers and has no plot, looks at 187.7 K, where the curve changes from the ice to the liquid. The 2 pressures must be equal to 0.5 %. The heats that follow from the slope of the pressure on the 2 sides must differ by the heat of fusion, to 10 %.

**How we know the right answer.** At the triple point the pressure is 0.232 bar, with an uncertainty of 0.005 bar, and at the boiling point it is 1.01325 bar by definition (Goodwin (1983)[^cite-goodwin1983]). The 5 values between them come from the equation of state in the NIST Chemistry WebBook[^cite-nist]. For the ice, the reference is Eq. (31) of Wu et al. (2026)[^cite-wu2026], with an uncertainty of 3.2 % in this range. The curve of the liquid lies 7 to 24 % above it, so the test also fails if the code uses it for the ice. The slope of the pressure gives the heat that turns ice or liquid into gas. The heat for the ice is larger than the heat for the liquid by the heat of fusion, 2381.4 J/mol (Wu et al. (2026)). If both sides had the same curve, the difference would be below 30 J/mol.

**Why it matters.** In a run that starts with a [cold trap](../Explanations/condensation.md#h2s-at-the-start-of-a-run), the saturated layer with the smallest ratio of the saturation pressure to the gas pressure sets how much H$_2$S the atmosphere above it holds.

![Saturation pressure of H2S against the temperature: the curve in VULCAN, the values of NIST, the ice values of Wu et al. and the curve without the factor of 10](../assets/validation/saturation_h2s.svg#only-light){ width="80%" }
![Saturation pressure of H2S against the temperature: the curve in VULCAN, the values of NIST, the ice values of Wu et al. and the curve without the factor of 10](../assets/validation/saturation_h2s_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K, the vertical axis the saturation pressure in bar on a logarithmic scale. The solid line is VULCAN. The circles are the values of the NIST Chemistry WebBook, the squares the triple point and the boiling point, and the triangles the ice; the test asserts all of them. A pass means that they lie on the solid line. The dotted line is the same curve without the factor of 10 from Pa to dyn/cm$^2$.

**Known limit.** The 5 values of NIST are not independent of VULCAN. NIST and CoolProp, the source of the liquid in AGNI, use the same equation of state (Lemmon & Span (2006)[^cite-lemmon2006]). These values test the table, the unit and the interpolation; the triple point, the boiling point and the ice test the curve. The case checks the pressure and not a cloud: VULCAN has no reaction that turns H$_2$S into ice or liquid.

??? info "Test details"
    - Reference: triple point and boiling point of Goodwin (1983)[^cite-goodwin1983]; equation of state of the NIST Chemistry WebBook[^cite-nist] at 190, 195, 200, 205 and 210 K; Eq. (31) of Wu et al. (2026)[^cite-wu2026] at 165, 170, 175 and 180 K
    - Tolerance: `rtol=0.01` for the liquid; `rtol=0.032` for the ice, the uncertainty of the reference; `rel=0.005` between ice and liquid at 187.7 K; `rel=0.1` for the heat of fusion
    - Test ids: `tests/test_build_atm.py::test_h2s_saturates_at_its_triple_and_boiling_points`, `tests/test_build_atm.py::test_h2s_melts_where_the_curve_changes_from_ice_to_liquid`
    - Command: `pytest tests/test_build_atm.py -k h2s` (add `--validation-plots` to write the plot pair)

## A cold steam column has the water of AGNI

**Why this check exists.** AGNI and VULCAN both decide how much water a cloud leaves in the gas, but in different ways. AGNI removes all water above saturation at once. VULCAN lets drops grow, fall and evaporate while the gas mixes, step by step. In a PROTEUS run both see the same atmosphere, so they must agree.

**What it tests.** A column starts at 200 bar and 600 K with 50 % steam in H$_2$. Its temperature is a power law of the pressure: it falls upwards to 200 K and stays there up to 0.1 bar. A cloud forms from 133 bar up to 0.8 bar. We run VULCAN for 12,000 steps. The column counts as steady after 8,362, but there a rest of the start still raises the water high above the cloud by 0.5 %. The drops relax to saturation (`use_relax`) and fall. The water must be equal to that of AGNI within 5 % in each of the 38 layers. Above the cloud it must be the same in all layers but the lowest to 0.2 %. The run starts with 50 % steam in each layer, so it has to find the values, also above the cloud.

**How we know the right answer.** The reference is the output of AGNI itself, commit `a0647c83`. In the cloud its gas is at saturation. Above the cloud nothing condenses, so the gas keeps the smallest value below it.

**Why it matters.** The coldest layer lets through 2.1 ppm of water (2.1 molecules in 10$^6$), from 50 % at the bottom. This small rest sets how much water the light can split above the cloud, and how much hydrogen can escape.

![Water in a cold steam column in AGNI and in VULCAN, and the difference in each layer](../assets/validation/cold_steam_water.svg#only-light){ width="80%" }
![Water in a cold steam column in AGNI and in VULCAN, and the difference in each layer](../assets/validation/cold_steam_water_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The vertical axis is the pressure in bar, with the bottom of the column at the bottom. The left panel shows the mixing ratio of water: the line is AGNI, the circles are VULCAN, and the dotted line is the start of VULCAN. The right panel shows the difference in percent. A pass means that the line stays between the dashed lines at 5 %. The largest difference, 4.3 %, is just below the cloud of VULCAN: mixing with the drier gas above lowers the water there. Above the cloud VULCAN has 3.4 % more water, because mixing lifts a few drops over the coldest layer, and they evaporate there.

**Known limit.** The 2 codes agree only when the drops take up the vapour faster than the mixing brings it. The test therefore uses slow mixing (an eddy diffusion coefficient $K_{zz}$ of 10$^5$ cm$^2$ s$^{-1}$) and small drops (10 μm). With fast mixing or large drops the gas in VULCAN stays above saturation, which AGNI cannot show. The test also limits the step, see [when to distrust a result](../Explanations/time_steps.md#when-to-distrust-a-result).

??? info "Test details"
    - Reference: AGNI, commit `a0647c83`, `tests/validation/data/agni_cold_steam.csv`, written by `tools/cold_steam_agni.jl`
    - Tolerance: `rtol=0.05` in each layer; `rtol=2e-3` between the layers above the cloud
    - Test id: `tests/test_column_runs.py::test_a_cold_steam_column_has_the_water_of_agni`
    - Command: `pytest tests/test_column_runs.py::test_a_cold_steam_column_has_the_water_of_agni` (slow tier, 3 minutes; add `--validation-plots` to write the plot pair)

[^cite-wagner2002]: W. Wagner, A. Pruß, *[The IAPWS Formulation 1995 for the Thermodynamic Properties of Ordinary Water Substance for General and Scientific Use](https://doi.org/10.1063/1.1461829)*, Journal of Physical and Chemical Reference Data, 31, 387-535, 2002. [SciX](https://scixplorer.org/abs/2002JPCRD..31..387W/abstract).
[^cite-ackerman2001]: A. S. Ackerman, M. S. Marley, *[Precipitating Condensation Clouds in Substellar Atmospheres](https://doi.org/10.1086/321540)*, The Astrophysical Journal, 556, 872-884, 2001. [SciX](https://scixplorer.org/abs/2001ApJ...556..872A/abstract).
[^cite-lemmon2006]: E. W. Lemmon, R. Span, *[Short Fundamental Equations of State for 20 Industrial Fluids](https://doi.org/10.1021/je050186n)*, Journal of Chemical & Engineering Data, 51, 785-850, 2006.
[^cite-goodwin1983]: R. D. Goodwin, *Hydrogen sulfide provisional thermophysical properties from 188 to 700 K at pressures to 75 MPa*, National Bureau of Standards report NBSIR 83-1694, 1983. Values as listed in the NIST Chemistry WebBook, <https://webbook.nist.gov/cgi/cbook.cgi?ID=C7783064&Mask=4>.
[^cite-nist]: E. W. Lemmon, I. H. Bell, M. L. Huber, M. O. McLinden, *[Thermophysical Properties of Fluid Systems](https://doi.org/10.18434/T4D303)*, in NIST Chemistry WebBook, NIST Standard Reference Database Number 69, P. J. Linstrom, W. G. Mallard (eds.), National Institute of Standards and Technology, read on 24 December 2026.
[^cite-wu2026]: W. Wu, M. T. J. Barwood, P. E. Falloon, X. Xiao, E. F. May, *[An Equation of State for Solid Phase I of H2S](https://doi.org/10.1063/5.0352650)*, Journal of Physical and Chemical Reference Data, 55, 043107, 2026.
