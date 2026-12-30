# Falling particles and escaping gas

## What this page checks

Two processes carry matter in one direction only. Particles that condense in the atmosphere fall, and light gas escapes from its top. VULCAN computes the fall velocity and the escape flux from 2 short formulas. This page compares both with values worked out by hand from an analytical law, and the viscosities of 4 gases with the values of international reference data. A wrong value moves clouds to the wrong height or removes hydrogen at the wrong rate. The [overview](index.md) lists all cases.

## A drop falls at the velocity of Stokes

**Why this check exists.** A wrong sign lets particles rise, and a diameter in place of the radius makes them fall 4 times too fast. Neither gives an error message.

**What it tests.** A water drop with a radius $r$ of 10 µm and a density $\rho$ of 1 g/cm$^3$ falls through H$_2$ at 300 K. The gravity $g$ differs between the layers, and its mean over each pair of layers is 1000 cm/s². The velocity at every interface must be 2.5 cm/s downward, and no other species may get a velocity.

**How we know the right answer.** The law of Stokes gives the velocity at which the drag of the gas balances the weight of a small sphere:

$$v = \frac{2\,\rho\,g\,r^2}{9\,\mu}.$$

The viscosity $\mu$ of H$_2$ at 300 K and 1 bar is $8.938\times10^{-5}$ g/(cm s) in the NIST Chemistry WebBook[^cite-nist]. VULCAN uses the fit of Cloutman (2000)[^cite-cloutman2000], which gives a value 0.4 % lower.

**Why it matters.** The fall velocity against the vertical mixing sets how high a cloud reaches. See [particle settling](../Explanations/condensation.md#particle-settling).

This case compares one number, so it has no plot.

**Known limit.** The case does not test particles that are small against the mean free path of the gas (a large Knudsen number), which fall faster than this law, nor the viscosity at other temperatures. The next 2 cases test it in steam and in N$_2$, O$_2$ and CO$_2$.

??? info "Test details"
    - Reference: the law of Stokes with the viscosity of H$_2$ from the NIST Chemistry WebBook[^cite-nist]
    - Tolerance: `rtol=0.01`; the 2 viscosities differ by 0.4 %
    - Test id: `tests/test_op.py::test_a_particle_falls_at_the_stokes_velocity`
    - Command: `pytest tests/test_op.py::test_a_particle_falls_at_the_stokes_velocity`

## Particles fall through steam at the speed of the standard viscosity

**Why this check exists.** The viscosity of steam rises almost in proportion to the temperature. The simple law $\mu = 1.6\times10^{-5}\,T^{1/2}$ g/(cm s), which is the entry for H$_2$O in the table of Cloutman (2000)[^cite-cloutman2000], is 2.3 times too high at 433 K. The fall velocity would then be 2.3 times too low.

**What it tests.** A test particle with a radius of 10 µm and a density of 1 g/cm$^3$ falls through steam at 433.15, 873.15 and 1173.15 K, with a gravity of 1000 cm/s². The particle is only a means to read the viscosity: real drops of water cannot exist above 647 K. The test takes the fall velocity that VULCAN computes and solves the law of Stokes for the viscosity $\mu$. It must be equal to the reference to 1 %. A separate test checks that VULCAN refuses to compute a fall velocity in a layer colder than 250 K, because the formula gives a negative viscosity below 134 K.

**How we know the right answer.** The International Association for the Properties of Water and Steam (IAPWS) publishes the standard for the viscosity of water. Table 4 of its release R12-08[^cite-iapws2008] gives values for checking a computer program, among them the 3 points of this test at a density of 1 kg/m$^3$. VULCAN uses Eq. 11 of the release, the limit of zero density. The density of the table changes the viscosity by up to 0.74 %.

**Why it matters.** The fall velocity against the vertical mixing sets how high a cloud reaches. See [particle settling](../Explanations/condensation.md#particle-settling).

![Viscosity of steam against the temperature: the law in VULCAN, the points of the IAPWS table and the square-root law](../assets/validation/viscosity_steam.svg#only-light){ width="80%" }
![Viscosity of steam against the temperature: the law in VULCAN, the points of the IAPWS table and the square-root law](../assets/validation/viscosity_steam_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K, the vertical axis the viscosity in $10^{-4}$ g/(cm s). The solid line is the viscosity in VULCAN. The circles are the points of the IAPWS table that the test asserts; a pass means that they lie on the solid line. The dotted line is the square-root law, for comparison.

**Known limit.** The case does not test steam below 433 K, above 1173 K or at high density. It tests the velocity and not the motion of the particles: the solver cannot let them fall in a background of steam, because VULCAN has [no molecular diffusion coefficients for it](../Explanations/condensation.md#particle-settling).

??? info "Test details"
    - Reference: IAPWS release R12-08[^cite-iapws2008], Table 4 (14.538324, 32.619287 and 44.217245 µPa s)
    - Tolerance: `rtol=0.01`, set by the density of the table
    - Test id: `tests/test_build_atm.py::test_steam_has_the_viscosity_of_the_iapws_release`
    - Command: `pytest tests/test_build_atm.py::test_steam_has_the_viscosity_of_the_iapws_release` (add `--validation-plots` to write the plot pair)

## Particles fall through N2, O2 and CO2 at the speed of their viscosity

**Why this check exists.** VULCAN has viscosity laws for H$_2$, N$_2$, O$_2$ and steam, but none for CO$_2$, where it uses the law of N$_2$. In air or CO$_2$ a wrong law lets every cloud particle fall too fast or too slowly.

**What it tests.** A test particle with a radius of 20 µm and a density of 3 g/cm$^3$ falls through N$_2$, O$_2$ and CO$_2$ at 300, 500, 700 and 1000 K, with a gravity of 1000 cm/s$^2$. The test solves the law of Stokes for the viscosity. It must agree with the reference within 5 % in N$_2$ and O$_2$ and within 20 % in CO$_2$, and it must rise with the temperature. In CO$_2$ it must be that of N$_2$, with a message in the log.

**How we know the right answer.** The reference is the viscosity at 1 bar from the equations in the NIST Chemistry WebBook[^cite-nist].

**Why it matters.** The fall velocity against the vertical mixing sets how high a cloud reaches. See [particle settling](../Explanations/condensation.md#particle-settling).

![Viscosity of N2, O2 and CO2 against temperature: the laws in VULCAN and the values of NIST](../assets/validation/viscosity_background_gases.svg#only-light){ width="80%" }
![Viscosity of N2, O2 and CO2 against temperature: the laws in VULCAN and the values of NIST](../assets/validation/viscosity_background_gases_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K and the vertical axis the viscosity in µPa s (1 µPa s is $10^{-5}$ g/(cm s)). The solid line is the law of N$_2$, which VULCAN also uses for CO$_2$, and the dashed line the law of O$_2$. The circles, squares and triangles are the NIST values for N$_2$, O$_2$ and CO$_2$. A pass means that the circles and squares lie within 5 % of their line and the triangles within 20 % of the solid line.

**Known limit.** The tolerance of 20 % for CO$_2$ is the known error of the missing law, not an agreement: the viscosity is 19 % too high at 300 K, 1 % too high at 700 K and 4 % too low at 1000 K. Particles in cold CO$_2$ therefore fall up to 16 % too slowly in the range of the test.

??? info "Test details"
    - Reference: viscosity at 1 bar from the NIST Chemistry WebBook[^cite-nist]
    - Tolerance: `rtol=0.05` for N$_2$ and O$_2$ (largest difference 4.6 % and 3.8 %), `rtol=0.20` for CO$_2$ (19.1 %)
    - Test id: `tests/test_build_atm.py::test_particles_fall_through_each_gas_at_the_speed_of_its_viscosity`
    - Command: `pytest tests/test_build_atm.py::test_particles_fall_through_each_gas_at_the_speed_of_its_viscosity` (add `--validation-plots` to write the plot pair)

## Hydrogen escapes as fast as it can diffuse

**Why this check exists.** The escape flux must use the values of the top layer. If the code took them from another layer, or left out the weight of the escaping gas, the planet would lose hydrogen at a wrong rate.

**What it tests.** The test prescribes the top layer: atomic H with a density $n = 2\times10^8$ cm$^{-3}$ and a diffusion coefficient $D = 10^{10}$ cm$^2$/s, a pressure scale height $H = 3\times10^7$ cm, a gravity $g$ = 1000 cm/s² and a temperature $T$ = 850 K. All other layers hold 7 times these values. The flux at the top must be $3.814\times10^{10}$ cm$^{-2}$ s$^{-1}$ out of the atmosphere, and zero for every other species. With the limit `max_flux` at $10^{10}$ cm$^{-2}$ s$^{-1}$, the flux must be equal to this limit.

**How we know the right answer.** Hunten (1973)[^cite-hunten1973] derived the limiting flux: what diffusion carries to the top of the atmosphere when the escape itself is easy. Without thermal diffusion it is

$$\Phi = D\,n\left(\frac{1}{H} - \frac{m\,g}{R\,T}\right),$$

where $m$ is the molar mass of H in g/mol and $R$ the gas constant in erg/(mol K). Hunten takes $H$ of the background gas and VULCAN that of the whole gas; the 2 agree when the escaping gas is rare. Without the weight term $m g/(R T)$ the flux would be 1.75 times as large. Tsai et al. (2021)[^cite-tsai2021] use the same flux in VULCAN.

**Why it matters.** Escape of hydrogen leaves the upper atmosphere more oxidised. See [diffusion-limited escape](../Explanations/boundary_conditions.md#diffusion-limited-escape).

This case compares one number, so it has no plot.

**Known limit.** The case tests the formula for one gas in a prescribed top layer; it does not show that escape is limited by diffusion on a real planet, or that a model run brings the right amount of H to the top.

??? info "Test details"
    - Reference: Hunten (1973)[^cite-hunten1973], Eq. 12, without the thermal diffusion term
    - Tolerance: `rel=1e-3` for the flux, the rounding of the value worked out by hand; `rel=1e-12` for the limited flux
    - Test id: `tests/test_op.py::test_diffusion_limited_escape_takes_the_values_of_the_top_layer`
    - Command: `pytest tests/test_op.py::test_diffusion_limited_escape_takes_the_values_of_the_top_layer`

[^cite-cloutman2000]: L. D. Cloutman, *[A Selected Library of Transport Coefficients for Combustion and Plasma Physics Applications](https://doi.org/10.2172/793685)*, Lawrence Livermore National Laboratory report UCRL-ID-139893, 2000.
[^cite-iapws2008]: International Association for the Properties of Water and Steam, *[Release on the IAPWS Formulation 2008 for the Viscosity of Ordinary Water Substance](https://iapws.org/relguide/viscosity.html)*, IAPWS R12-08, 2008.
[^cite-hunten1973]: D. M. Hunten, *[The Escape of Light Gases from Planetary Atmospheres](https://doi.org/10.1175/1520-0469%281973%29030%3C1481%3ATEOLGF%3E2.0.CO%3B2)*, Journal of the Atmospheric Sciences, 30, 1481-1494, 1973. [SciX](https://scixplorer.org/abs/1973JAtS...30.1481H/abstract).
[^cite-nist]: E. W. Lemmon, I. H. Bell, M. L. Huber, M. O. McLinden, *[Thermophysical Properties of Fluid Systems](https://doi.org/10.18434/T4D303)*, in NIST Chemistry WebBook, NIST Standard Reference Database Number 69, P. J. Linstrom, W. G. Mallard (eds.), National Institute of Standards and Technology, read on 24 December 2026.
[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
