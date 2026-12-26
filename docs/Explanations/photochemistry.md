# Computing photochemistry

Stellar radiation drives disequilibrium chemistry through photodissociation. VULCAN computes
the wavelength-dependent radiation field, then integrates it against absorption cross sections
to obtain photolysis rates (Section 2.4 of Tsai et al. (2021)[^cite-tsai2021]).

## Photodissociation

A photolysis reaction is written schematically as the unimolecular process

$$A + h\nu \rightarrow B + C \tag{15}$$

producing reactive radicals that initiate chains essential to atmospheric chemistry (the
ozone cycle on Earth, organic-haze formation on Titan).

## Actinic flux

The radiation field is described by the **actinic flux** $J(z,\lambda)$: photons per unit
time, area, and wavelength from all directions. It has a direct-beam and a diffuse component:

$$J(z,\lambda) = J_\infty(\lambda)\,e^{-\tau(z,\lambda)/\mu} + J_\mathrm{diff}(z,\lambda) \tag{16}$$

with $\mu = \cos\theta$ for stellar zenith angle $\theta$. The direct term has no cosine
prefactor (unlike radiative heating) because the number of intercepted molecules is
independent of beam direction.

The optical depth includes absorption and scattering,

$$\tau(z,\lambda) = \int \sum_\text{i} \big[\sigma_{\text{a},\text{i}}(\lambda) + \sigma_{\text{s},\text{i}}(\lambda)\big]\,n_\text{i}\,\mathrm{d}z \tag{17}$$

where the absorption cross section $\sigma_{\text{a},\text{i}}$ can differ from the photodissociation cross
section (absorption is not always followed by dissociation).

The diffuse flux is obtained with the two-stream approximation of Malik et al. (2019)[^cite-malik2019]
and converted to total intensity using the first Eddington coefficient $\bar\epsilon$
(Heng et al. (2018)[^cite-heng2018]):

$$J_\mathrm{diff}(z,\lambda) = \frac{F_\mathrm{diff}(z,\lambda)}{\bar\epsilon}, \qquad \bar\epsilon = 0.5 \tag{18}$$

Multiple scattering is handled iteratively; the converged state is typically reached within
~200 iterations for a strongly irradiated hot Jupiter.

A layer scatters one part of the light and absorbs the rest. The scattered share is the single-scattering albedo. VULCAN computes it from the same gases and cross sections as the optical depth. Gases that light only ionises count in both, and so does the change of a cross section with temperature (`T_cross_sp`).

### Light inside a layer

How much light does the gas of a layer get, when the light at its top is stronger than at its bottom? VULCAN computes the light at the edges of the layers, and the photolysis rates need 1 value for each layer. For the direct beam, VULCAN takes the mean over the layer. The gas then uses the photons that the beam loses there, whatever the number of layers. The beam falls by the factor $e^{-s}$ in the layer, so its mean is

$$\bar J = J_\mathrm{top}\,\frac{1 - e^{-s}}{s}, \qquad s = \frac{\Delta\tau}{\mu}$$

Here $J_\mathrm{top}$ is the direct beam at the top of the layer [photons cm$^{-2}$ s$^{-1}$ nm$^{-1}$], $\Delta\tau$ is the optical depth of the layer, and $s$ is the optical depth along the beam.

The plain mean of the 2 edges is larger by the factor $(s/2)\coth(s/2)$. This is 1.007 for $s = 0.3$, 1.08 for $s = 1$ and 5 for $s = 10$. With it, the column of the test below, with 30 layers, would use 10 % more light than it absorbs.

**Known limit.** The diffuse light in a layer is the plain mean of its 2 edges. A thick layer that gets diffuse light at its top then uses too many photons, and this error has no upper limit:

- A column of constant composition that scatters 95 % of the light uses 9 % too many photons with 30 layers in 10 decades of pressure, and 0.8 % with 100 layers. Single layers use up to 2.2 times the light that they absorb with 30 layers, and 1.2 times with 100. This holds while the top layer is thin.
- Where a dry gas lies on a wet one, the first wet layer is thick. With 10$^{-6}$ of water above 0.1 bar, 1 % below, a cross section of $8\times10^{-21}$ cm$^2$ and 30 layers, the column uses 340 times the light that enters it. With 400 layers it still uses 18 times that light.

More layers make the error smaller. In a column with such a step, do not trust the photolysis rates of the first layers below it.

In PROTEUS, AGNI computes the heat that a layer gets from the difference of the fluxes at its 2 edges, so the heat is also the light that the layer absorbs. JANUS takes the heating rates that its radiation code SOCRATES returns. The light of VULCAN drives the chemistry only and does not heat the gas.

**Where this is checked.** [A layer uses the light that it absorbs](../Validation/stellar_irradiation.md#a-layer-uses-the-light-that-it-absorbs).

## Photolysis rates

The photolysis rate coefficient integrates the actinic flux and absorption cross section over
wavelength,

$$k = \int \sigma_\text{a}(\lambda)\,q(\lambda)\,J(z,\lambda)\,\mathrm{d}\lambda \tag{19}$$

with $q(\lambda)$ the quantum yield (probability of a given branch per absorbed photon), and
the photolysis rate of the reaction is $\mathrm{d}n_A/\mathrm{d}t = -k\,n_A$. Cross sections
are taken from the Leiden Observatory database (Heays et al. (2017)[^cite-heays2017]) where available.

## Implementation in VULCAN

The radiative-transfer and photolysis routines live in [`op.ODESolver`](../Reference/api/op.md#vulcan.op.ODESolver):

| Step | Routine | Notes |
|---|---|---|
| Optical depth, Eq. (17) | `compute_tau` | accumulates `y·dz·cross` (and scattering `cross_scat`) downward; uses `cross_T` for T-dependent species |
| Radiation field, Eqs. (16), (18) | `compute_flux` | two-stream with $\zeta_\pm$, transmission `tran`, Eddington `edd`; direct beam by Beer's law `sflux_top·exp(-tau/cos(sl_angle))` at the edges, with its [mean over each layer](#light-inside-a-layer) |
| Photolysis rates, Eq. (19) | `compute_J` | trapezoidal sum over the two-resolution bin grid; writes `k[pho_rate_index]` |
| Photoionization rates | `compute_Jion` | only when `use_ion = True` |

The stellar spectrum is read and scaled to the planet in [`build_atm.Atm.read_sflux`](../Reference/api/build_atm.md#vulcan.build_atm.Atm.read_sflux), by the
factor $(R_\star R_\odot / a\,\mathrm{au})^2$, and interpolated onto the bin grid with an
energy-conservation check logged as a percentage. The wavelength grid is built in
[`ReadRate.make_bins_read_cross`](../Reference/api/op.md#vulcan.op.ReadRate.make_bins_read_cross) using two uniform resolutions, `dbin1` below `dbin_12trans`
and `dbin2` above, so that the fine structure in the (X)UV is resolved without oversampling
the longer wavelengths (Appendix B of Tsai et al. (2021) gives the resolution errors).

Each computed branch rate is multiplied by `f_diurnal`, the diurnal-averaging factor
(`1.0` for a tidally locked planet, `0.5` for a rotating planet such as Earth). The actinic
flux is recomputed every `ini_update_photo_frq` steps, and every `final_update_photo_frq` steps
once the solution is near convergence. Both are 1: with fewer updates the run can end in a state
that belongs to old light, see [time steps](time_steps.md#light-and-layer-heights).

### Relevant parameters

| Parameter | Meaning |
|---|---|
| `sl_angle` | stellar zenith angle $\theta$ (radians); dayside-average values |
| `edd` | first Eddington coefficient $\bar\epsilon$ (0.5) |
| `f_diurnal` | diurnal-averaging factor |
| `dbin1`, `dbin2`, `dbin_12trans` | bin widths (nm) and the switch wavelength |
| `scat_sp` | species included in Rayleigh scattering (e.g. H$_2$, He) |
| `r_star`, `orbit_radius` | stellar radius and orbital distance for flux scaling |

[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
[^cite-malik2019]: M. Malik, D. Kitzmann, J. M. Mendonça, S. L. Grimm, G.-D. Marleau, E. F. Linder, S.-M. Tsai, K. Heng, *[Self-luminous and Irradiated Exoplanetary Atmospheres Explored with HELIOS](https://doi.org/10.3847/1538-3881/ab1084)*, The Astronomical Journal, 157, 170, 2019. [SciX](https://scixplorer.org/abs/2019AJ....157..170M/abstract).
[^cite-heng2018]: K. Heng, M. Malik, D. Kitzmann, *[Analytical Models of Exoplanetary Atmospheres. VI. Full Solutions for Improved Two-stream Radiative Transfer, Including Direct Stellar Beam](https://doi.org/10.3847/1538-4365/aad199)*, The Astrophysical Journal Supplement Series, 237, 29, 2018. [SciX](https://scixplorer.org/abs/2018ApJS..237...29H/abstract).
[^cite-heays2017]: A. N. Heays, A. D. Bosman, E. F. van Dishoeck, *[Photodissociation and photoionisation of atoms and molecules of astrophysical interest](https://doi.org/10.1051/0004-6361/201628742)*, Astronomy & Astrophysics, 602, A105, 2017. [SciX](https://scixplorer.org/abs/2017A%26A...602A.105H/abstract).
