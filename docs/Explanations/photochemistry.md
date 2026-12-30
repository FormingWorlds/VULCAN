# Computing photochemistry

Starlight splits molecules, and this drives the atmosphere away from chemical equilibrium. The splitting is called photolysis, or photodissociation. VULCAN computes
the wavelength-dependent radiation field, then integrates it against photodissociation cross sections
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

Multiple scattering couples the upward and the downward diffuse flux. The code does not iterate them to
convergence in one call: each call of `compute_flux` makes one sweep down and one sweep up and starts from the
fluxes of the call before. The diffuse flux therefore converges only after several updates of the radiation field during a run. Tsai et al. (2021)
report convergence within 200 iterations for a strongly irradiated hot Jupiter.

## Photolysis rates

The photolysis rate coefficient integrates the actinic flux and the cross section over
wavelength,

$$k = \int \sigma_\text{a}(\lambda)\,q(\lambda)\,J(z,\lambda)\,\mathrm{d}\lambda \tag{19}$$

with $q(\lambda)$ the quantum yield (probability of a given branch per absorbed photon). The data files split
$\sigma_\text{a}\,q$ into the photodissociation cross section and the branching ratio of each reaction, and
the photolysis rate of the reaction is $\mathrm{d}n_A/\mathrm{d}t = -k\,n_A$. Cross sections
are taken from the Leiden Observatory database (Heays et al. (2017)[^cite-heays2017]) where available.

## Implementation in VULCAN

The radiative-transfer and photolysis routines live in [`op.ODESolver`](../Reference/api/op.md#vulcan.op.ODESolver):

| Step | Routine | Notes |
|---|---|---|
| Optical depth, Eq. (17) | `compute_tau` | accumulates `y·dz·cross` (and scattering `cross_scat`) downward; uses `cross_T` for T-dependent species |
| Radiation field, Eqs. (16), (18) | `compute_flux` | two-stream with $\zeta_\pm$, transmission `tran`, Eddington `edd`; direct beam by Beer's law `sflux_top·exp(-tau/cos(sl_angle))` |
| Photolysis rates, Eq. (19) | `compute_J` | trapezoidal sum over the `dbin1` part and over the `dbin2` part of the bin grid (see below), without the interval between the 2 parts; writes `k[pho_rate_index]` |
| Photoionization rates | `compute_Jion` | only when `use_ion = True` |

[`build_atm.Atm.read_sflux`](../Reference/api/build_atm.md#vulcan.build_atm.Atm.read_sflux) reads the stellar spectrum, multiplies it by the
factor $(R_\star R_\odot / a\,\mathrm{au})^2$ and interpolates it onto the bin grid. With `log_level = 'DEBUG'` the log
estimates the energy on the bin grid as a percentage of the input energy over the grid's wavelength range.
The energy estimate depends on where `dbin_12trans` falls on the wavelength grid.

- At any grid point after the first, the sum omits the interval immediately below `dbin_12trans`, even when `dbin1 == dbin2`.
- If no grid point equals `dbin_12trans`, the sum omits the last interval.
- At the first grid point, the sum includes all intervals but subtracts an extra term, `dbin1` times the mean of the first and last flux densities.

[`ReadRate.make_bins_read_cross`](../Reference/api/op.md#vulcan.op.ReadRate.make_bins_read_cross) builds the wavelength grid with 2 bin widths:
`dbin1` below the wavelength `dbin_12trans` and `dbin2` above it. This resolves the fine structure in the (X)UV without
oversampling the longer wavelengths (Appendix B of Tsai et al. (2021) gives the resolution errors). If `dbin_12trans`
lies outside the grid, the width is `dbin1` everywhere, and the photolysis sum leaves out the last interval.

The rate coefficient of each branch is `f_diurnal` times the integral of Eq. (19). `f_diurnal` is the diurnal-averaging factor
(`1.0` for a tidally locked planet, `0.5` for a rotating planet such as Earth). The actinic
flux is recomputed periodically rather than every step: every `ini_update_photo_frq` steps
initially, switching to `final_update_photo_frq` once the solution is near convergence.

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
