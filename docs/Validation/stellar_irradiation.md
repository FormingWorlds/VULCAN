# Stellar irradiation

The flux that enters the top interface of the atmosphere comes from the stellar spectrum in `sflux_file`, given at the stellar surface, diluted by the geometric factor (R_star / a)^2 and interpolated onto the wavelength bins of the model (`build_atm.Atm.read_sflux`). The [overview](index.md) lists every case of the tab.

## Top-of-atmosphere flux

This case is an input-to-output identity of the top boundary on a real run: the flux in the top interface must equal the input spectrum times the dilution. It is not a radiative-transfer benchmark. The test runs the default model on 20 layers with photochemistry (the HD 189733b setup: `sflux-HD189_Moses11.txt`, R_star = 0.805 R_sun, a = 0.03142 au, a dilution of 0.0142). It reads the stellar file with numpy and interpolates it with `np.interp`, independently of the `scipy.interpolate.interp1d` call in VULCAN; the geometric factor is computed in the test from the configuration and the constants of `vulcan.phy_const`.

![Top-of-atmosphere flux against wavelength and its relative difference from the diluted input spectrum](../assets/validation/toa_flux_diluted_stellar_spectrum.svg#only-light){ width="80%" }
![Top-of-atmosphere flux against wavelength and its relative difference from the diluted input spectrum](../assets/validation/toa_flux_diluted_stellar_spectrum_dark.svg#only-dark){ width="80%" }

Top: the diluted input spectrum (line, every 25th of the 2588 bins from 2 to 654 nm) and the flux in the top interface of the run (dots, every 100th bin). Bottom: their relative difference at every 50th bin and the tolerance (dashed); bins that agree exactly are drawn at 1e-18. All bins agree to machine precision, well inside the tolerance.

- Reference: the stellar input file times (R_star / a)^2, interpolated with `np.interp`
- Tolerance: `rtol=1e-12` on every bin
- Test id: `tests/test_integration_quick.py::test_top_of_atmosphere_flux_is_diluted_stellar_spectrum`
- Command: `make` in `fastchem_vulcan/`, then `pytest tests/test_integration_quick.py::test_top_of_atmosphere_flux_is_diluted_stellar_spectrum` (add `--validation-plots` to write the plot pair)

## The Sun gives the solar constant

**Why this check exists.** AGNI receives one number for the light of the star, the energy flux at the distance of the planet. VULCAN computes it from the spectrum in the unit erg cm$^{-2}$ s$^{-1}$ nm$^{-1}$, and AGNI needs W m$^{-2}$.

**What it tests.** With the measured spectrum of the Sun (`atm/stellar_flux/Gueymard_solar.txt`), a star of 1 solar radius and a distance of 1 au, the flux must be 1360.8 W m$^{-2}$ to 1 %. At 2 au it must be a quarter of the value at 1 au.

**How we know the right answer.** Kopp & Lean (2011)[^cite-kopp2011] give the total solar irradiance from satellite data.

**Why it matters.** The flux sets the temperature of the atmosphere in a run with AGNI.

This case compares one number, so it has no plot.

**Known limit.** The spectrum in the file adds up to 0.4 % more than the reference. The case does not test the shape of the spectrum.

??? info "Test details"
    - Reference: Kopp & Lean (2011)[^cite-kopp2011], 1360.8 W m$^{-2}$
    - Tolerance: `rel=0.01` at 1 au; `rel=1e-12` for the ratio of the 2 distances
    - Test id: `tests/test_agni.py::test_the_measured_solar_spectrum_gives_the_solar_constant`
    - Command: `pytest tests/test_agni.py::test_the_measured_solar_spectrum_gives_the_solar_constant`

[^cite-kopp2011]: G. Kopp, J. L. Lean, *[A new, lower value of total solar irradiance: Evidence and climate significance](https://doi.org/10.1029/2010GL045777)*, Geophysical Research Letters, 38, L01706, 2011. [SciX](https://scixplorer.org/abs/2011GeoRL..38.1706K/abstract).
