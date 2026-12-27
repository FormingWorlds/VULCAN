# Stellar irradiation

## What this page checks

Light from the star splits molecules, so a wrong amount of light changes every photolysis rate of a run. This page checks 2 steps: the light that enters at the top of the atmosphere, and the light that each layer uses. The [overview](index.md) lists all cases.

## Top-of-atmosphere flux

The flux that enters the top interface of the atmosphere comes from the stellar spectrum in `sflux_file`, given at the stellar surface, diluted by the geometric factor (R_star / a)^2 and interpolated onto the wavelength bins of the model (`build_atm.read_sflux`).

This case is an input-to-output identity of the top boundary on a real run: the flux in the top interface must equal the input spectrum times the dilution. It is not a radiative-transfer benchmark. The test runs the default model on 20 layers with photochemistry (the HD 189733b setup: `sflux-HD189_Moses11.txt`, R_star = 0.805 R_sun, a = 0.03142 au, a dilution of 0.0142). It reads the stellar file with numpy and interpolates it with `np.interp`, independently of the `scipy.interpolate.interp1d` call in VULCAN; the geometric factor is computed in the test from the configuration and the constants of `vulcan.phy_const`.

![Top-of-atmosphere flux against wavelength and its relative difference from the diluted input spectrum](../assets/validation/toa_flux_diluted_stellar_spectrum.svg#only-light){ width="80%" }
![Top-of-atmosphere flux against wavelength and its relative difference from the diluted input spectrum](../assets/validation/toa_flux_diluted_stellar_spectrum_dark.svg#only-dark){ width="80%" }

Top: the diluted input spectrum (line, every 25th of the 2588 bins from 2 to 654 nm) and the flux in the top interface of the run (dots, every 100th bin). Bottom: their relative difference at every 50th bin and the tolerance (dashed); bins that agree exactly are drawn at 1e-18. All bins agree to machine precision, well inside the tolerance.

- Reference: the stellar input file times (R_star / a)^2, interpolated with `np.interp`
- Tolerance: `rtol=1e-12` on every bin
- Test id: `tests/test_integration_quick.py::test_top_of_atmosphere_flux_is_diluted_stellar_spectrum`
- Command: `make` in `fastchem_vulcan/`, then `pytest tests/test_integration_quick.py::test_top_of_atmosphere_flux_is_diluted_stellar_spectrum` (add `--validation-plots` to write the plot pair)

## A layer uses the light that it absorbs

**Why this check exists.** VULCAN computes the light at the edges of the layers, but the gas inside a layer needs 1 value. With the mean of the 2 edges, a thick layer uses more photons than the beam loses in it. The photolysis is then too fast, and it changes with the number of layers. No error message shows this.

**What it tests.** A column of H$_2$ with 0.1 % of water vapour goes from 100 bar to 10$^{-8}$ bar at 1000 K. The water absorbs, and nothing scatters. The star stands 60 degrees from the vertical, and the cross section of the water is $3.2\times10^{-19}$ cm$^2$. The test counts the photons that the water uses in each layer, for 20 to 400 layers, and compares them with the photons that the beam loses.

A second test repeats this with 30, 50 and 100 layers, with the star overhead and at 60 degrees, and for cross sections from 10$^{-30}$ to 10$^{-15}$ cm$^2$. It also has layers without water, which must have the light at their top.

**How we know the right answer.** The law of Beer gives the photons that a beam loses in a layer, for each cm$^2$ of the planet:

$$\mu\,J_\mathrm{top}\,\left(1 - e^{-\Delta\tau/\mu}\right)$$

Here $J_\mathrm{top}$ is the beam at the top of the layer [photons cm$^{-2}$ s$^{-1}$ nm$^{-1}$], $\mu$ is the cosine of the angle between the beam and the vertical, and $\Delta\tau$ is the optical depth of the layer. A gas that only absorbs must use exactly these photons.

**Why it matters.** The photolysis rates set how much H, OH and O the upper atmosphere has. In 3 PROTEUS atmospheres of 41 to 51 layers that are not part of this test, the plain mean of the edges gives up to 42 % more OH and up to 8 % more H, where their volume mixing ratio is above 10$^{-10}$. H$_2$O, CO$_2$, CO and CH$_4$ change by at most 0.01 %. See [light inside a layer](../Explanations/photochemistry.md#light-inside-a-layer).

![Left: share of the light that each layer above 0.01 bar uses, against pressure, for 30 layers. Right: light used in the whole column against the number of layers](../assets/validation/layer_light.svg#only-light){ width="100%" }
![Left: share of the light that each layer above 0.01 bar uses, against pressure, for 30 layers. Right: light used in the whole column against the number of layers](../assets/validation/layer_light_dark.svg#only-dark){ width="100%" }

**How to read the plot.** Left: the horizontal axis is the share of the incoming light that a layer uses, in percent, and the vertical axis is the pressure in bar, for a column of 30 layers. The layers below 0.01 bar are not shown, because no light reaches them. Right: the horizontal axis is the number of layers, and the vertical axis is the light that the whole column uses, in percent of the light that enters. Circles are VULCAN, the solid line is the law of Beer, and the dotted line is what the mean of the 2 edges gives. A pass means that each circle lies on the solid line.

**With scattered light.** The plot has no scattering. Four more tests have it, with the star at 0 to 80 degrees from the vertical:

- The scattered light up and down at each edge of 40 layers is the solution of 1 system of linear equations for the whole column. The test builds this system from the two-stream differential equations, with a matrix exponential for each layer, and not from the formulas in the code. It also has light that scatters mostly forwards or backwards.
- The light that each layer uses is the net flux that it keeps, for a column that scatters up to 95 % of the light, for a dry gas on a wet one, and for a cloud that scatters.
- A thick layer has the mean light of 20 thinner ones.
- The light has no jump where the optical depth or the absorption of a layer goes to 0.

??? info "Test details"
    - Reference: law of Beer, computed in the test from the densities and the cross sections
    - Tolerance: `rtol=1e-10` for the photons of each layer and of the column, also with scattering, with `atol=1e-12` of the incoming light for each layer; `rtol=1e-10` for the light at the edges, with `atol=1e-14` of the incoming beam; `rtol=1e-8` for the mean of 20 thinner layers
    - Test id: `tests/test_layer_light.py::test_the_photons_used_do_not_depend_on_the_number_of_layers`, `tests/test_layer_light.py::test_a_layer_uses_the_photons_that_the_beam_loses`, `tests/test_layer_light.py::test_1_call_solves_the_scattered_light_of_the_whole_column`, `tests/test_layer_light.py::test_a_layer_that_scatters_uses_the_photons_it_absorbs`, `tests/test_layer_light.py::test_the_light_of_a_layer_is_the_mean_of_its_parts`, `tests/test_layer_light.py::test_the_light_has_no_jump_when_the_absorption_goes_to_0`
    - Command: `pytest tests/test_layer_light.py` (add `--validation-plots` to write the plot pair)
    - Related test: `tests/test_layer_light.py::test_the_scattered_share_belongs_to_the_optical_depth` checks to `atol=1e-12` that the scattered share of a layer has the gases and cross sections of its optical depth
