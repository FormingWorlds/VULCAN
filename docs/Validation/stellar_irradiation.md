# Stellar irradiation

## What this page checks

Light from the star drives the photochemistry and heats the atmosphere. VULCAN reads the spectrum at the surface of the star from the file `sflux_file` and dilutes it by the factor $(R_\star/a)^2$, where $R_\star$ is the radius of the star and $a$ the distance of the planet. A wrong factor gives every run too much or too little light. The first case checks the light that enters the top of the atmosphere in a run of VULCAN. The second checks the energy flux that VULCAN gives to the climate model AGNI. The [overview](index.md) lists all cases.

## Top-of-atmosphere flux

**Why this check exists.** VULCAN puts the spectrum on its own wavelength bins before it computes the photolysis rates. A mistake in the dilution or in this step gives no error message.

**What it tests.** The test runs the default model on 20 layers with photochemistry. This is the set-up of the planet HD 189733b, with the spectrum `sflux-HD189_Moses11.txt`, $R_\star$ = 0.805 solar radii and $a$ = 0.03142 au, so the dilution is 0.0142. The flux in the top interface (from `build_atm.Atm.read_sflux`) must be equal to the spectrum times the dilution in every bin.

**How we know the right answer.** The test reads the file of the star itself and interpolates it with `np.interp`, while VULCAN uses `scipy.interpolate.interp1d`. It computes the dilution from the configuration and the constants of `vulcan.phy_const`.

**Why it matters.** Every [photolysis rate](../Explanations/photochemistry.md) is proportional to this flux.

![Top-of-atmosphere flux against wavelength and its relative difference from the diluted input spectrum](../assets/validation/toa_flux_diluted_stellar_spectrum.svg#only-light){ width="80%" }
![Top-of-atmosphere flux against wavelength and its relative difference from the diluted input spectrum](../assets/validation/toa_flux_diluted_stellar_spectrum_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the wavelength in nm. The upper panel shows the flux in erg cm$^{-2}$ s$^{-1}$ nm$^{-1}$ on a logarithmic scale. The line is the diluted spectrum and the dots are the flux in the top interface of the run. The lower panel shows their relative difference, with the tolerance as a dashed line; bins that agree exactly are drawn at 1e-18. The test compares all 2588 bins from 2 to 654 nm. The plot shows every 25th bin as the line, every 100th as a dot and every 50th difference. A pass means that all points lie below the dashed line.

**Known limit.** The case compares the final saved spectrum of the photochemical run with the diluted input spectrum. It does not test how the light is absorbed and scattered below the top interface.

??? info "Test details"
    - Reference: the input file of the star times $(R_\star/a)^2$, interpolated with `np.interp`
    - Tolerance: `rtol=1e-12` on every bin and `rtol=1e-5` on the dilution of 0.0141962
    - Test id: `tests/test_integration_quick.py::test_top_of_atmosphere_flux_is_diluted_stellar_spectrum`
    - Command: `make` in `fastchem_vulcan/`, then `pytest tests/test_integration_quick.py::test_top_of_atmosphere_flux_is_diluted_stellar_spectrum` (add `--validation-plots` to write the plot pair)

## The Sun gives the solar constant

**Why this check exists.** VULCAN gives AGNI the total energy flux of the star at the distance of the planet, beside the file with the shape of the spectrum. VULCAN computes the flux from a spectrum in erg cm$^{-2}$ s$^{-1}$ nm$^{-1}$, and AGNI needs W m$^{-2}$. A mistake in the unit or in the dilution would heat the atmosphere with too much or too little light.

**What it tests.** The test takes the spectrum of the Sun in `atm/stellar_flux/Gueymard_solar.txt`, a composite of several data sets. For a star of 1 solar radius at a distance of 1 au the flux must be 1360.8 W m$^{-2}$ within 1 %. At 2 au the flux must be 1/4 of the value that the code gives at 1 au. For a star of 3 solar radii at 2 au it must be 9/4 of that value.

**How we know the right answer.** Kopp & Lean (2011)[^cite-kopp2011] give the total solar irradiance from satellite data. It is the energy flux of the Sun over all wavelengths at 1 au.

**Why it matters.** The flux sets the temperature of the atmosphere in a run with AGNI.

![Solar flux with distance and the satellite measurement at 1 au](../assets/validation/solar_constant.svg#only-light){ width="80%" }
![Solar flux with distance and the satellite measurement at 1 au](../assets/validation/solar_constant_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The line shows the flux in W m$^{-2}$ from the VULCAN solar spectrum, scaled with the inverse square of distance in au. The dots mark the VULCAN results at 1 and 2 au. The right panel shows the 1 au result beside the satellite measurement (square). The shaded band spans 1 % above and below the square and must contain the dot. At 2 au the flux must fall to a quarter of its value at 1 au.

**Known limit.** The flux from the spectrum in the file is 0.4 % higher than the reference. The case does not test the shape of the spectrum.

??? info "Test details"
    - Reference: Kopp & Lean (2011)[^cite-kopp2011], 1360.8 W m$^{-2}$
    - Tolerance: `rel=0.01` at 1 au; `rel=1e-12` for the ratios of the distances and radii
    - Test id: `tests/test_agni.py::test_the_solar_spectrum_gives_the_solar_constant`
    - Command: `pytest tests/test_agni.py::test_the_solar_spectrum_gives_the_solar_constant --validation-plots`

[^cite-kopp2011]: G. Kopp, J. L. Lean, *[A new, lower value of total solar irradiance: Evidence and climate significance](https://doi.org/10.1029/2010GL045777)*, Geophysical Research Letters, 38, L01706, 2011. [SciX](https://scixplorer.org/abs/2011GeoRL..38.1706K/abstract).
