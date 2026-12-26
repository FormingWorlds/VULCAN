# Falling particles and escaping gas

## What this page checks

Two processes carry matter in one direction only. Particles that condense in the atmosphere fall, and light gas escapes from its top. VULCAN computes the fall velocity and the escape flux from 2 short formulas. This page compares both with values worked out by hand from an analytical law. A wrong value moves clouds to the wrong height or removes hydrogen at the wrong rate. The [overview](index.md) lists all cases.

## A drop falls at the velocity of Stokes

**Why this check exists.** A wrong sign lets particles rise, and a diameter in place of the radius makes them fall 4 times too fast. Neither gives an error message.

**What it tests.** A water drop with a radius $r$ of 10 µm and a density $\rho$ of 1 g/cm$^3$ falls through H$_2$ at 300 K. The gravity $g$ differs between the layers, and its mean over each pair of layers is 1000 cm/s². The velocity at every interface must be 2.5 cm/s downward, and no other species may get a velocity.

**How we know the right answer.** The law of Stokes gives the velocity at which the drag of the gas balances the weight of a small sphere:

$$v = \frac{2\,\rho\,g\,r^2}{9\,\mu}.$$

The viscosity $\mu$ of H$_2$ at 300 K and 1 bar is $8.938\times10^{-5}$ g/(cm s) in the NIST Chemistry WebBook[^cite-nist]. VULCAN uses its own fit, which gives a value 1.8 % lower.

**Why it matters.** The fall velocity against the vertical mixing sets how high a cloud reaches. See [particle settling](../Explanations/condensation.md#particle-settling).

This case compares one number, so it has no plot.

**Known limit.** The case does not test particles that are small against the mean free path of the gas (a large Knudsen number), which fall faster than this law, nor the viscosity at other temperatures or in other gases.

??? info "Test details"
    - Reference: the law of Stokes with the viscosity of H$_2$ from the NIST Chemistry WebBook[^cite-nist]
    - Tolerance: `rtol=0.02`, set by the 1.8 % between the 2 viscosities
    - Test id: `tests/test_op.py::test_a_particle_falls_at_the_stokes_velocity`
    - Command: `pytest tests/test_op.py::test_a_particle_falls_at_the_stokes_velocity`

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

[^cite-hunten1973]: D. M. Hunten, *[The Escape of Light Gases from Planetary Atmospheres](https://doi.org/10.1175/1520-0469%281973%29030%3C1481%3ATEOLGF%3E2.0.CO%3B2)*, Journal of the Atmospheric Sciences, 30, 1481-1494, 1973. [SciX](https://scixplorer.org/abs/1973JAtS...30.1481H/abstract).
[^cite-nist]: E. W. Lemmon, I. H. Bell, M. L. Huber, M. O. McLinden, *[Thermophysical Properties of Fluid Systems](https://doi.org/10.18434/T4D303)*, in NIST Chemistry WebBook, NIST Standard Reference Database Number 69, P. J. Linstrom, W. G. Mallard (eds.), National Institute of Standards and Technology, read on 24 December 2026.
[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
