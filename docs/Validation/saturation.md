# H2S saturation pressure

## What this page checks

A gas condenses where its partial pressure is above its saturation pressure, the pressure of the gas in balance with its own ice or liquid. VULCAN computes the saturation pressure of each condensable gas from a short formula of the temperature. This page compares one of these formulas, that of H$_2$S, with reference data. With a wrong saturation pressure, a wrong amount of gas stays in the atmosphere. The [overview](index.md) lists all cases.

## H2S has the saturation pressure of the reference data

**Why this check exists.** The laboratory papers of the last century give pressures in cm Hg, mm Hg or atm, and VULCAN works in dyn/cm$^2$. The paper behind the H$_2$S formula uses cm Hg (Giauque & Blue (1936)[^cite-giauque1936], Eqs. 1 and 2). If the code reads cm Hg as mm Hg, the saturation pressure is 10 times too low, and nothing else in the run shows the error.

**What it tests.** The test computes the saturation pressure of H$_2$S at 7 temperatures from 187.66 K, the triple point, to 212.87 K, the boiling point at 1 atm. Each value must be equal to the reference to 1 %. At 4 temperatures of the ice, from 165 to 180 K, each value must be equal to the reference to 3.2 %. A second test, which compares numbers and has no plot, looks at 187.6 K, where the code changes from the law of the ice to that of the liquid. The 2 pressures must be equal to 0.5 %. The heats that follow from the slope of the pressure on the 2 sides must differ by the heat of fusion, to 10 %.

**How we know the right answer.** At the triple point the pressure is 0.232 bar, with an uncertainty of 0.005 bar, and at the boiling point it is 1.01325 bar by definition (Goodwin (1983)[^cite-goodwin1983]). The 5 values between them come from the equation of state in the NIST Chemistry WebBook[^cite-nist]. For the ice, the reference is Eq. (31) of Wu et al. (2026)[^cite-wu2026], with an uncertainty of 3.2 % in this range. The law of the liquid lies 7 to 24 % above it, so the test also fails if the code uses it for the ice. The slope of the pressure gives the heat that turns ice or liquid into gas. The heat for the ice is larger than the heat for the liquid by the heat of fusion, 2381.4 J/mol (Wu et al. (2026)). If the code used the same law on both sides of 187.6 K, the difference would be below 4 J/mol. The formula in VULCAN is the fit of Giauque & Blue (1936)[^cite-giauque1936] to their own measurements.

**Why it matters.** In a run that starts with a [cold trap](../Explanations/condensation.md#h2s-at-the-start-of-a-run), the saturated layer with the smallest ratio of the saturation pressure to the gas pressure sets how much H$_2$S the atmosphere above it holds.

![Saturation pressure of H2S against the temperature: the law in VULCAN, the values of NIST, the ice values of Wu et al. and the same law read in mm Hg](../assets/validation/saturation_h2s.svg#only-light){ width="80%" }
![Saturation pressure of H2S against the temperature: the law in VULCAN, the values of NIST, the ice values of Wu et al. and the same law read in mm Hg](../assets/validation/saturation_h2s_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K, the vertical axis the saturation pressure in bar on a logarithmic scale. The solid line is the law in VULCAN. The circles are the values of the NIST Chemistry WebBook, the squares the triple point and the boiling point, and the triangles the ice; the test asserts all of them. A pass means that they lie on the solid line. The dotted line is the same law with the pressure read in mm Hg, 10 times too low.

**Known limit.** The reference for the ice is not fully independent: the measurements of Giauque & Blue (1936) are among the data that Wu et al. (2026) fitted. The case checks the pressure and not a cloud: VULCAN has no reaction that turns H$_2$S into ice or liquid. It does not test the other condensable gases.

??? info "Test details"
    - Reference: triple point and boiling point of Goodwin (1983)[^cite-goodwin1983]; equation of state of the NIST Chemistry WebBook[^cite-nist] at 190, 195, 200, 205 and 210 K; Eq. (31) of Wu et al. (2026)[^cite-wu2026] at 165, 170, 175 and 180 K
    - Tolerance: `rtol=0.01` for the liquid; `rtol=0.032` for the ice, the uncertainty of the reference; `rel=0.005` between ice and liquid at 187.6 K; `rel=0.1` for the heat of fusion
    - Test ids: `tests/test_build_atm.py::test_h2s_saturates_at_its_triple_and_boiling_points`, `tests/test_build_atm.py::test_h2s_melts_where_the_law_changes_from_ice_to_liquid`
    - Command: `pytest tests/test_build_atm.py -k h2s` (add `--validation-plots` to write the plot pair)

[^cite-giauque1936]: W. F. Giauque, R. W. Blue, *[Hydrogen Sulfide. The Heat Capacity and Vapor Pressure of Solid and Liquid. The Heat of Vaporization. A Comparison of Thermodynamic and Spectroscopic Values of the Entropy](https://doi.org/10.1021/ja01296a045)*, Journal of the American Chemical Society, 58, 831-837, 1936. [SciX](https://scixplorer.org/abs/1936JAChS..58..831G/abstract).
[^cite-goodwin1983]: R. D. Goodwin, *Hydrogen sulfide provisional thermophysical properties from 188 to 700 K at pressures to 75 MPa*, National Bureau of Standards report NBSIR 83-1694, 1983. Values as listed in the NIST Chemistry WebBook, <https://webbook.nist.gov/cgi/cbook.cgi?ID=C7783064&Mask=4>.
[^cite-nist]: E. W. Lemmon, I. H. Bell, M. L. Huber, M. O. McLinden, *[Thermophysical Properties of Fluid Systems](https://doi.org/10.18434/T4D303)*, in NIST Chemistry WebBook, NIST Standard Reference Database Number 69, P. J. Linstrom, W. G. Mallard (eds.), National Institute of Standards and Technology, read on 24 December 2026.
[^cite-wu2026]: W. Wu, M. T. J. Barwood, P. E. Falloon, X. Xiao, E. F. May, *[An Equation of State for Solid Phase I of H2S](https://doi.org/10.1063/5.0352650)*, Journal of Physical and Chemical Reference Data, 55, 043107, 2026.
