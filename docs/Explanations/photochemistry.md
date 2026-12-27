# Computing photochemistry

How does starlight change the gas of an atmosphere? When a molecule absorbs a photon, it can split. This is photodissociation, and it drives the gas away from chemical equilibrium. VULCAN computes how much light of each wavelength reaches each layer. With the absorption cross sections of the gases, this gives the photolysis rates (Section 2.4 of Tsai et al. (2021)[^cite-tsai2021]).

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

Here $F_\mathrm{diff}$ is the sum of the scattered light up and down through a horizontal surface. VULCAN computes all light as energy [erg cm$^{-2}$ s$^{-1}$ nm$^{-1}$] and takes the mean over each layer. At the end it divides this mean by the energy $hc/\lambda$ of 1 photon, which gives $J$ in photons.

### Light that scatters many times

How does VULCAN follow light that scatters many times? The layers below an edge send a part of the light back up, and the layers above scatter some of it down again. So the light at 1 height depends on all layers. The two-stream equations are linear, and VULCAN uses this. At each edge between 2 layers, the scattered light that goes up is a fixed share of the light that comes down, plus a part that does not depend on it:

$$F_\uparrow = R\,F_\downarrow + S$$

Here $F_\uparrow$ and $F_\downarrow$ are the scattered light up and down [erg cm$^{-2}$ s$^{-1}$ nm$^{-1}$], $R$ is the share that all layers below the edge send back, and $S$ [erg cm$^{-2}$ s$^{-1}$ nm$^{-1}$] is what these layers send up from the direct beam. VULCAN finds $R$ and $S$ from the bottom to the top. At the top no scattered light comes in, and from there VULCAN finds $F_\downarrow$ down to the bottom. So each update gives the exact solution of the two-stream equations for all layers together.

A layer scatters one part of the light and absorbs the rest. The scattered share is the single-scattering albedo. VULCAN computes it from the same gases and cross sections as the optical depth. Gases that light only ionises count in both, and so does the change of a cross section with temperature (`T_cross_sp`).

### Light inside a layer

How much light does the gas of a layer get, when the light at its top is stronger than at its bottom? VULCAN computes the light at the edges of the layers, and the photolysis rates need 1 value for each layer. VULCAN takes the mean of all light over the layer, the direct beam and the scattered light. The gas then uses the light that enters the layer and does not leave it, whatever the number of layers:

$$(1 - \omega)\,\Delta\tau\,\bar J = F_\mathrm{top} - F_\mathrm{bottom}$$

Here $\bar J$ is the mean light in the layer [photons cm$^{-2}$ s$^{-1}$ nm$^{-1}$], $\Delta\tau$ is the optical depth of the layer, and $\omega$ is the scattered share. $F_\mathrm{top}$ and $F_\mathrm{bottom}$ are the net downward flux of all light at the 2 edges, in the same unit, for each cm$^2$ of the planet.

A layer that only absorbs shows how the mean works. The direct beam falls by the factor $e^{-s}$ in the layer, so its mean is

$$\bar J = J_\mathrm{top}\,\frac{1 - e^{-s}}{s}, \qquad s = \frac{\Delta\tau}{\mu}$$

with $J_\mathrm{top}$ the beam at the top of the layer and $s$ the optical depth along the beam. A layer that also scatters gets light from all sides. The two-stream equations give the mean of this light in the same way, as the box shows.

??? info "The formulas for a layer that scatters"
    Let $t$ be the optical depth below the top of the layer, $F_\mathrm{b} = F_\mathrm{b,top}\,e^{-t/\mu}$ the direct beam through a horizontal surface, and $\omega$ the scattered share. Half of the scattered light goes up and half goes down. The two-stream equations are then

    $$\frac{\mathrm{d}(F_\uparrow + F_\downarrow)}{\mathrm{d}t} = \frac{F_\uparrow - F_\downarrow}{\bar\epsilon}, \qquad \frac{\mathrm{d}(F_\uparrow - F_\downarrow)}{\mathrm{d}t} = \frac{(1-\omega)(F_\uparrow + F_\downarrow)}{\bar\epsilon} - \frac{\omega F_\mathrm{b}}{\mu}$$

    **Without the beam.** Scattered light fades as $e^{-kt}$ with $k = \sqrt{1-\omega}/\bar\epsilon$. With $x = k\,\Delta\tau$, $T = e^{-x}$, $\zeta_\pm = (1 \pm \sqrt{1-\omega})/2$ and $N = \zeta_+^2 - \zeta_-^2 T^2$, the layer sends back the share $r$ of the scattered light that enters it, and lets the share $p$ through:

    $$r = \frac{\zeta_+\zeta_-(1 - T^2)}{N}, \qquad p = \frac{(\zeta_+^2 - \zeta_-^2)\,T}{N}$$

    **Light from the beam.** At the depth $t$ the beam scatters the light $\omega F_\mathrm{b}\,\mathrm{d}t/\mu$. How much of it leaves at the top? The way of the light can be reversed. When 1 unit of scattered light enters at the top, the light at $t$, up and down together, is

    $$h(t) = \frac{\zeta_+ e^{-kt} - \zeta_- T\,e^{-k(\Delta\tau-t)}}{N}$$

    So, of the light that scatters at $t$, the share $h(t)/2$ leaves at the top; the half comes from the 2 directions in which it can start. The sum over the layer gives the light $S_\uparrow$ that leaves at the top, and in the same way $S_\downarrow$ at the bottom:

    $$S_\uparrow = \frac{\omega\,\Delta\tau\,F_\mathrm{b,top}}{2\mu N}\,(\zeta_+ a - \zeta_- T\,b), \qquad S_\downarrow = \frac{\omega\,\Delta\tau\,F_\mathrm{b,top}}{2\mu N}\,(\zeta_+ b - \zeta_- T\,a)$$

    $$a = m(x+s), \qquad b = e^{-\min(x,s)}\,m(|x-s|), \qquad m(y) = \frac{1-e^{-y}}{y}, \qquad m(0) = 1$$

    **The mean light.** The mean has 3 parts: the beam, the scattered light that enters the layer, and the light $I$ that the beam scatters in the layer itself. As energy it is

    $$\bar J = \frac{F_\mathrm{b,top}}{\mu}\,m(s) + \frac{m(x)\,(F_{\downarrow,\mathrm{top}} + F_{\uparrow,\mathrm{bottom}}) + I}{\bar\epsilon\,(\zeta_+ + \zeta_- T)}$$

    $$I = \frac{\omega\,\Delta\tau\,F_\mathrm{b,top}}{2}\left[\frac{m(s)\,m(x)}{\mu} + \frac{(1 + e^{-s})\,m(x) - 2b}{\bar\epsilon\,(x+s)}\right]$$

    **Why this form.** The solution is often written with the factor $1/(1 - (1-\omega)\mu^2/\bar\epsilon^2)$. This factor has no limit where the beam and the scattered light fade at the same rate, $x = s$. For a star 60 degrees from the vertical, each gas that scatters little is close to this point, and a computer then loses digits. The mean $b$ has no such point: it is $e^{-s}$ there. A layer without gas has $x + s = 0$, and $I$ is 0. Gases scatter as much forwards as backwards. For an asymmetry factor other than 0 (`ag0` in `phy_const.py`), `compute_flux` has 1 more term in $S_\uparrow$, $S_\downarrow$ and $I$, but the two-stream equations can then give light below 0.

### Why not the mean of the 2 edges?

For the direct beam, the mean of the 2 edges is too large by the factor $(s/2)\coth(s/2)$. This is 1.007 for $s = 0.3$, 1.08 for $s = 1$ and 5 for $s = 10$. Where a dry gas lies on a wet one, the first wet layer is thick, and the gas would use more light than enters the layer.

For scattered light, the mean of the 2 edges can also be too small. With the star overhead, the light in a cloud is strongest below its top, where it has scattered many times. A layer with an absorption depth of 0.04 and a scattering depth of 4 then gets 1.48 times the mean of its 2 edges.

In PROTEUS, AGNI computes the heat that a layer gets from the difference of the fluxes at its 2 edges, so the heat is also the light that the layer absorbs. JANUS takes the heating rates that its radiation code SOCRATES returns. The light of VULCAN drives the chemistry only and does not heat the gas.

**Where this is checked.** [A layer uses the light that it absorbs](../Validation/stellar_irradiation.md#a-layer-uses-the-light-that-it-absorbs) and [light around a cloud](../Validation/stellar_irradiation.md#light-around-a-cloud).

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
| Radiation field, Eqs. (16), (18) | `compute_flux` | two-stream with $\zeta_\pm$, transmission `tran`, Eddington `edd`, solved for all layers together; direct beam by Beer's law `sflux_top·exp(-tau/cos(sl_angle))` at the edges, with its [mean over each layer](#light-inside-a-layer) |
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
