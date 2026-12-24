# Gas that condenses

## What this page checks

A gas condenses where its partial pressure is above its saturation pressure, the pressure of the gas in balance with its own ice or liquid. VULCAN computes the saturation pressure of each condensable gas from a short formula of the temperature. This page compares one of these formulas, that of H$_2$S, with reference data. With a wrong saturation pressure, a wrong amount of gas stays in the atmosphere. The [overview](index.md) lists all cases.

## H2S has the saturation pressure of the reference data

**Why this check exists.** The laboratory papers of the last century give pressures in cm Hg, mm Hg or atm, and VULCAN works in dyn/cm$^2$. If the code reads cm Hg as mm Hg, the saturation pressure is 10 times too low, and nothing else in the run shows the error.

**What it tests.** The test computes the saturation pressure of H$_2$S at 7 temperatures from 187.66 K, the triple point, to 212.87 K, the boiling point at 1 atm. Each value must be equal to the reference to 1 %. The laws of the ice and of the liquid must meet at 187.6 K to 0.5 %, and the law of the ice must agree with an older fit at 165 and 170 K to 10 %.

**How we know the right answer.** At the triple point the pressure is 0.232 bar, with an uncertainty of 0.005 bar, and at the boiling point it is 1.01325 bar by definition (Goodwin (1983)[^cite-goodwin1983]). The 5 values between them come from the equation of state in the NIST Chemistry WebBook[^cite-nist]. For the ice, the WebBook gives a fit to the compilation of Stull (1947)[^cite-stull1947]. The law of the liquid lies 23 % or more above this fit, so the test also fails if the code uses it for the ice. The formula in VULCAN is the fit of Giauque & Blue (1936)[^cite-giauque1936] to their own measurements.

**Why it matters.** In a run that starts with a [cold trap](../Explanations/condensation.md#saturation-vapor-pressures), the layer with the smallest ratio of the saturation pressure to the gas pressure sets how much H$_2$S the atmosphere above it holds.

![Saturation pressure of H2S against the temperature: the law in VULCAN, the values of NIST and the same law read in mm Hg](../assets/validation/saturation_h2s.svg#only-light){ width="80%" }
![Saturation pressure of H2S against the temperature: the law in VULCAN, the values of NIST and the same law read in mm Hg](../assets/validation/saturation_h2s_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K, the vertical axis the saturation pressure in bar on a logarithmic scale. The solid line is the law in VULCAN. The circles are the values of the NIST Chemistry WebBook, the squares the triple point and the boiling point; the test asserts all of them. It also asserts 2 points of the ice that the plot leaves out. A pass means that they lie on the solid line. The dotted line is the same law with the pressure read in mm Hg, 10 times too low.

**Known limit.** The reference for the ice is a rough fit, 4 to 5 % below the law in VULCAN. The case checks the pressure and not a cloud: VULCAN has no reaction that turns H$_2$S into ice or liquid. It does not test the other condensable gases.

??? info "Test details"
    - Reference: triple point and boiling point of Goodwin (1983)[^cite-goodwin1983]; equation of state of the NIST Chemistry WebBook[^cite-nist] at 190, 195, 200, 205 and 210 K; fit of the WebBook to Stull (1947)[^cite-stull1947] at 165 and 170 K
    - Tolerance: `rtol=0.01` against the reference; `rel=0.005` between ice and liquid at 187.6 K; `rtol=0.1` for the ice, set by the rough fit
    - Test id: `tests/test_build_atm.py::test_h2s_saturates_at_its_triple_and_boiling_points`
    - Command: `pytest tests/test_build_atm.py::test_h2s_saturates_at_its_triple_and_boiling_points` (add `--validation-plots` to write the plot pair)

[^cite-giauque1936]: W. F. Giauque, R. W. Blue, *[Hydrogen Sulfide. The Heat Capacity and Vapor Pressure of Solid and Liquid. The Heat of Vaporization. A Comparison of Thermodynamic and Spectroscopic Values of the Entropy](https://doi.org/10.1021/ja01296a045)*, Journal of the American Chemical Society, 58, 831-837, 1936. [SciX](https://scixplorer.org/abs/1936JAChS..58..831G/abstract).
[^cite-goodwin1983]: R. D. Goodwin, *Hydrogen sulfide provisional thermophysical properties from 188 to 700 K at pressures to 75 MPa*, National Bureau of Standards report NBSIR 83-1694, 1983. Values as listed in the NIST Chemistry WebBook, <https://webbook.nist.gov/cgi/cbook.cgi?ID=C7783064&Mask=4>.
[^cite-nist]: E. W. Lemmon, I. H. Bell, M. L. Huber, M. O. McLinden, *[Thermophysical Properties of Fluid Systems](https://doi.org/10.18434/T4D303)*, in NIST Chemistry WebBook, NIST Standard Reference Database Number 69, P. J. Linstrom, W. G. Mallard (eds.), National Institute of Standards and Technology, read on 24 December 2026.
[^cite-stull1947]: D. R. Stull, *[Vapor Pressure of Pure Substances. Organic and Inorganic Compounds](https://doi.org/10.1021/ie50448a022)*, Industrial & Engineering Chemistry, 39, 517-540, 1947. Fit as listed in the NIST Chemistry WebBook.
