# Gas that condenses

## What this page checks

A gas condenses where its partial pressure is above its saturation pressure, the pressure of the gas in balance with its own ice or liquid. VULCAN computes the saturation pressure of each condensable gas from a short formula of the temperature. This page compares one of these formulas, that of H$_2$S, with measurements. A wrong saturation pressure puts the cloud base at the wrong height and leaves a wrong amount of gas above it. The [overview](index.md) lists all cases.

## H2S condenses at its measured pressure

**Why this check exists.** The laboratory papers of the last century give pressures in cm Hg, mm Hg or atm, and VULCAN works in dyn/cm$^2$. If the code reads cm Hg as mm Hg, H$_2$S condenses at a 10 times lower pressure, and nothing else in the run shows the error.

**What it tests.** The test computes the saturation pressure of H$_2$S at 7 temperatures from 187.66 K, the triple point, to 212.87 K, the boiling point at 1 atm. Each value must be equal to the reference to 1 %. The laws of the ice and of the liquid must also meet at 187.6 K, to 0.5 %.

**How we know the right answer.** At the triple point the pressure is 0.232 bar, and at the boiling point it is 1.01325 bar by definition (Goodwin (1983)[^cite-goodwin1983]). The 5 values between them come from the equation of state in the NIST Chemistry WebBook[^cite-nist]. The formula in VULCAN is the older fit of Giauque & Blue (1936)[^cite-giauque1936] to their own measurements.

**Why it matters.** In a run that starts with a [cold trap](../Explanations/condensation.md#saturation-vapor-pressures), the saturation pressure at the coldest layer sets how much H$_2$S the atmosphere above it holds.

![Saturation pressure of H2S against the temperature: the law in VULCAN, the values of NIST and the same law read in mm Hg](../assets/validation/saturation_h2s.svg#only-light){ width="80%" }
![Saturation pressure of H2S against the temperature: the law in VULCAN, the values of NIST and the same law read in mm Hg](../assets/validation/saturation_h2s_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K, the vertical axis the saturation pressure in bar on a logarithmic scale. The solid line is the law in VULCAN. The circles are the values of the NIST Chemistry WebBook, the squares the triple point and the boiling point; the test asserts all of them. A pass means that they lie on the solid line. The dotted line is the same law with the pressure read in mm Hg, 10 times too low.

**Known limit.** Below the triple point the test compares nothing with a measurement: it checks only that the law of the ice meets that of the liquid. It does not test the other condensable gases.

??? info "Test details"
    - Reference: triple point and boiling point of Goodwin (1983)[^cite-goodwin1983]; equation of state of the NIST Chemistry WebBook[^cite-nist] at 190, 195, 200, 205 and 210 K
    - Tolerance: `rtol=0.01` against the reference; `rel=0.005` between ice and liquid at 187.6 K
    - Test id: `tests/test_build_atm.py::test_h2s_saturates_at_its_triple_and_boiling_points`
    - Command: `pytest tests/test_build_atm.py::test_h2s_saturates_at_its_triple_and_boiling_points` (add `--validation-plots` to write the plot pair)

[^cite-giauque1936]: W. F. Giauque, R. W. Blue, *[Hydrogen Sulfide. The Heat Capacity and Vapor Pressure of Solid and Liquid. The Heat of Vaporization. A Comparison of Thermodynamic and Spectroscopic Values of the Entropy](https://doi.org/10.1021/ja01296a045)*, Journal of the American Chemical Society, 58, 831-837, 1936. [SciX](https://scixplorer.org/abs/1936JAChS..58..831G/abstract).
[^cite-goodwin1983]: R. D. Goodwin, *Hydrogen sulfide provisional thermophysical properties from 188 to 700 K at pressures to 75 MPa*, National Bureau of Standards report NBSIR 83-1694, 1983. Values as listed in the NIST Chemistry WebBook, <https://webbook.nist.gov/cgi/cbook.cgi?ID=C7783064&Mask=4>.
[^cite-nist]: E. W. Lemmon, I. H. Bell, M. L. Huber, M. O. McLinden, *[Thermophysical Properties of Fluid Systems](https://doi.org/10.18434/T4D303)*, in NIST Chemistry WebBook, NIST Standard Reference Database Number 69, P. J. Linstrom, W. G. Mallard (eds.), National Institute of Standards and Technology, read on 24 December 2026.
