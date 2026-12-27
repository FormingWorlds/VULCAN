# Stellar irradiation

## What this page checks

Light from the star splits molecules, so a wrong amount of light changes every photolysis rate of a run and the abundances that PROTEUS gets. This page checks 3 steps: the light that enters at the top of the atmosphere, the light that each layer uses, and the light that scatters between the layers. The right values come from the spectrum of the star, from the law of Beer, and from a second solution of the equations for scattered light. The [overview](index.md) lists all cases.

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

??? info "Test details"
    - Reference: law of Beer, computed in the test from the densities and the cross sections
    - Tolerance: `rtol=1e-10` for the photons of each layer and of the column
    - Test id: `tests/test_layer_light.py::test_the_photons_used_do_not_depend_on_the_number_of_layers`, `tests/test_layer_light.py::test_a_layer_uses_the_photons_that_the_beam_loses`
    - Command: `pytest tests/test_layer_light.py` (add `--validation-plots` to write the plot pair)

## Light around a cloud

**Why this check exists.** Light that scatters goes up and down between the layers many times, so each layer changes the light of all others. An error in 1 layer reaches the whole column. The formulas can also lose digits where a layer scatters hardly any light, or where it is very thin.

**What it tests.** A column of 40 layers has a dry gas on top and a wet gas below, with a cloud in the dry gas. The star stands 60 degrees from the vertical.

| Layers | Absorption depth of each layer | Scattering depth of each layer |
|---|---|---|
| 12 wet layers | 2 | 0.01 |
| 25 dry layers | 0.01 | 0.01 |
| 3 dry layers with the cloud | 0.01 | 1 |

The test compares the light up and down at each edge and the light that each layer uses with a second calculation. Other tests repeat this with the star at 0 to 80 degrees from the vertical and with 6 more columns:

- absorption and scattering in random amounts, also with light that scatters more forwards or more backwards
- layers in which the beam and the scattered light fade at the same rate
- layers that scatter no light, or hardly any
- layers that absorb hardly any light
- very thin layers

**How we know the right answer.** The second calculation starts from the two-stream equations and does not use the [formulas of VULCAN](../Explanations/photochemistry.md#light-inside-a-layer). A matrix exponential, computed with SciPy, takes the light from the top of a layer to its bottom. It also adds up the light on the way, which gives the mean light of the layer. This mean times the absorption depth is the light that the layer uses. For each wavelength, the 40 layers together give 1 system of linear equations, with no scattered light coming in at the top or the bottom. Its solution is the light at all edges.

Three more tests need no second calculation. The photons that the layers of a thick column use are the net flux that they keep. A thick layer has the mean light of 20 thinner ones. In a thick cloud that absorbs hardly any light, a star at 60 degrees gives the same light as light that comes in from all sides. The equations then have a short solution for the light that leaves the cloud and for the mean light of each layer.

**Why it matters.** In most planet atmospheres the gas scatters a part of the light, and this light reaches layers that the direct beam does not. It splits molecules there. An error in it changes the abundances below a cloud or in a thick gas.

![Left: direct beam and scattered light up and down at the edges of 40 layers, with a cloud in layers 25 to 27. Right: light that each layer uses](../assets/validation/scattered_light.svg#only-light){ width="100%" }
![Left: direct beam and scattered light up and down at the edges of 40 layers, with a cloud in layers 25 to 27. Right: light that each layer uses](../assets/validation/scattered_light_dark.svg#only-dark){ width="100%" }

**How to read the plot.** The vertical axis of both panels counts the layers from the bottom, and the grey band is the cloud. The horizontal axis is the light at an edge between 2 layers (left) and the light that a layer uses (right), both in percent of the light that enters the column. Circles are VULCAN, at some of the layers, and solid lines are the linear system. A pass means that the circles lie on the lines; the allowed difference is too small to see. The dotted line is what the mean of the 2 edges gives: in the first wet layer it is 2.1 times too large.

??? info "Test details"
    - Reference: the two-stream equations with the direct beam, solved in the test with `scipy.linalg.expm` and 1 linear system for each column and wavelength
    - Tolerance: `rtol=1e-10` for the light at each edge (with `atol` of 1e-14 of the light that enters for the plotted cloud, and of 1e-13 of the brightest edge plus 1e-16 of the light that enters in the test of all columns), for the mean light of each layer and for the thick cloud; `rtol=1e-10` with `atol=1e-12` for the photons of a layer in thick columns; `rtol=1e-8` for the mean of 20 thinner layers
    - Test id: `tests/test_layer_light.py::test_the_light_around_a_cloud`, `tests/test_layer_light.py::test_1_call_solves_the_scattered_light_of_the_whole_column`, `tests/test_layer_light.py::test_a_layer_that_scatters_uses_the_photons_it_absorbs`, `tests/test_layer_light.py::test_the_light_of_a_layer_is_the_mean_of_its_parts`, `tests/test_layer_light.py::test_a_thick_cloud_that_absorbs_hardly_any_light`
    - Command: `pytest tests/test_layer_light.py` (add `--validation-plots` to write the plot pair)
    - Related test: `tests/test_layer_light.py::test_the_scattered_share_belongs_to_the_optical_depth` checks to `atol=1e-12` that the scattered share of a layer has the gases and cross sections of its optical depth
