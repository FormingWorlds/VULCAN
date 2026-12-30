# Temperature-dependent UV cross sections

Most laboratory UV cross sections are measured at or below room temperature, which raises
reliability concerns for hot atmospheres. VULCAN can interpolate photoabsorption cross
sections in temperature, layer by layer (Section 2.5 of Tsai et al. (2021)[^cite-tsai2021]).

## Motivation

Heays et al. (2017)[^cite-heays2017] noted that for many molecules a temperature increase of a few
hundred kelvin only broadens the cross section slightly and leaves its wavelength integral
unchanged. However, for molecules with prominent transitions between excited vibrational
states (CO$_2$ in particular) both the absorption threshold and the cross section depend
strongly on temperature, which in turn affects the photolysis rate and the shielding of other
species.

## Available data

Temperature-dependent photoabsorption cross sections are included for:

| Species | Temperature (K) | Source |
|---|---|---|
| H$_2$O | 423, 573, 1630, 1773 | measurements of A. Fateev in the ExoMol database |
| | 1540, 1820, 2010, 2360 | Schulz et al. (2002)[^cite-schulz2002] |
| CO$_2$ | 150 to 800, 9 files | Venot et al. (2018)[^cite-venot2018] |
| | 1160 | A. Fateev, ExoMol; below 123.6 nm the 800 K data of Venot et al. |
| NH$_3$ | 175 | label in the file: `Chen(1999)` |
| | 562 | A. Fateev, ExoMol |
| O$_2$ | 200, 250 | Frederick & Mentall (1982)[^cite-frederick1982] |
| | 873, 1073 | Vattulainen et al. (1997)[^cite-vattulainen1997] |
| SH | 500 to 3000, 10 files | Gorman et al. (2019)[^cite-gorman2019], 272 to 800 nm |
| H$_2$S, OCS (`COS` in VULCAN), CS$_2$ | 423, 573, 773 | Grosch et al. (2015)[^cite-grosch2015] |
| H$_2$O$_2$ | 355, 381 | Nicovich & Wine (1988)[^cite-nicovich1988] |
| | 873, 1373 | label in the files: `Troe(1969)` |
| N$_2$O | 714 to 2000, 6 files | Zuev & Starikovskii (1990)[^cite-zuev1990] |
| SO$_2$ | 800 | label in the file: `Hippler(1988)` |

The room-temperature file of H$_2$O follows the measurement of Ranjan et al. (2020)[^cite-ranjan2020] in the near UV, and that of SH takes the ExoMol data above 314 nm.

## Limits of the data

- **Noisy H$_2$O data.** Tsai et al. (2021) state that the measured cross sections at 423 and 573 K are noisy beyond 216 nm, and replace the noisy part with a log-linear fit as a conservative estimate. The data files at 423 and 573 K use the fit over a wider range, from 190.01 nm on. At 195 nm and 423 K the fit is 2.2 times below the measured value in `H2O_cross_423K_raw.csv`, and at 205 nm 3.4 times above it.
- **Sources that we did not read.** Tsai et al. (2021) do not discuss the hot data of H$_2$O$_2$, N$_2$O and SO$_2$. The table names their sources as the data files do.
- **H$_2$S, COS and CS$_2$.** The headers of the files at 423, 573 and 773 K name Grosch et al. (2015). The room-temperature files of H$_2$S and COS name no source. In Section 2.5, Tsai et al. (2021) cite Gorman et al. (2019) for these 3 species; that work is a line list of SH and its isotopologues.

## Interpolation scheme

The cross section of a given species is allowed to vary across the atmosphere with the local
temperature. Interpolation is **linear in temperature** and **logarithmic in the cross
section**. Because data are sparse, linear-in-$T$ interpolation tends to *under*estimate the
cross section, so the implementation is a conservative lower bound on how strongly photolysis
increases with temperature.

## Implementation in VULCAN

Temperature dependence is activated by listing species in [`config.T_cross_sp`](../Reference/config.md#photochemistry-radiation) (empty by
default). In [`op.ReadRate.make_bins_read_cross`](../Reference/api/op.md#vulcan.op.ReadRate.make_bins_read_cross):

- For each such species, per-temperature files `<sp>_cross_<T>K.csv` are read from
  `thermo/photo_cross/<sp>/`, and the room-temperature file is registered as the 300 K entry.
- The files of one gas cover different wavelengths. For every layer and wavelength, the routine takes the nearest
  temperatures $T_\mathrm{low}$ and $T_\mathrm{high}$ around the local $T_z$ whose files cover this wavelength,
  interpolates $\log_{10}\sigma$ linearly between them, and stores the result in
  `cross_T[sp]` (shape $n_z \times n_\mathrm{bin}$) and the per-branch `cross_J_T[(sp, i)]`.
- The room-temperature file counts at every wavelength, with practically zero (10$^{-100}$ cm$^2$) outside its range. Absorption that was
  measured only in hot gas is therefore not given to cold gas. Below the lowest and above the highest temperature with
  data at a wavelength, the nearest one holds.

These layer-resolved arrays then feed `compute_tau` (optical depth) and `compute_J`
(photolysis rates), where the T-dependent branch is taken for any species in `T_cross_sp`.

!!! note "Caveat"
    Above 1000 K, only the files of CO$_2$ at 1160 K and of H$_2$O at 1630 K reach the far UV (from about 116 nm). All others
    start at 182 nm or at a longer wavelength, so most of the effect of temperature in the far UV is not captured and
    may be larger than the current model implies. The CO$_2$ shielding effect on other species
    is real but, in the cases studied, was found to be masked once sulfur species are included.

[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
[^cite-heays2017]: A. N. Heays, A. D. Bosman, E. F. van Dishoeck, *[Photodissociation and photoionisation of atoms and molecules of astrophysical interest](https://doi.org/10.1051/0004-6361/201628742)*, Astronomy & Astrophysics, 602, A105, 2017. [SciX](https://scixplorer.org/abs/2017A%26A...602A.105H/abstract).
[^cite-ranjan2020]: S. Ranjan, E. W. Schwieterman, C. Harman, A. Fateev, C. Sousa-Silva, S. Seager, R. Hu, *[Photochemistry of Anoxic Abiotic Habitable Planet Atmospheres: Impact of New H₂O Cross Sections](https://doi.org/10.3847/1538-4357/ab9363)*, The Astrophysical Journal, 896, 148, 2020. [SciX](https://scixplorer.org/abs/2020ApJ...896..148R/abstract).
[^cite-schulz2002]: C. Schulz, J. D. Koch, D. F. Davidson, J. B. Jeffries, R. K. Hanson, *[Ultraviolet absorption spectra of shock-heated carbon dioxide and water between 900 and 3050 K](https://doi.org/10.1016/s0009-2614(02)00190-2)*, Chemical Physics Letters, 355, 82-88, 2002. [SciX](https://scixplorer.org/abs/2002CPL...355...82S/abstract).
[^cite-venot2018]: O. Venot, Y. Bénilan, N. Fray, M. C. Gazeau, F. Lefèvre, E. Es-sebbar, E. Hébrard, M. Schwell, C. Bahrini, F. Montmessin, M. Lefèvre, I. P. Waldmann, *[VUV-absorption cross section of carbon dioxide from 150 to 800 K and applications to warm exoplanetary atmospheres](https://doi.org/10.1051/0004-6361/201731295)*, Astronomy & Astrophysics, 609, A34, 2018. [SciX](https://scixplorer.org/abs/2018A%26A...609A..34V/abstract).
[^cite-frederick1982]: J. E. Frederick, J. E. Mentall, *[Solar irradiance in the stratosphere: Implications for the Herzberg continuum absorption of O₂](https://doi.org/10.1029/gl009i004p00461)*, Geophysical Research Letters, 9, 461-464, 1982. [SciX](https://scixplorer.org/abs/1982GeoRL...9..461F/abstract).
[^cite-vattulainen1997]: J. Vattulainen, L. Wallenius, J. Stenberg, R. Hernberg, V. Linna, *[Experimental Determination of SO₂, C₂H₂, and O₂ UV Absorption Cross Sections at Elevated Temperatures and Pressures](https://doi.org/10.1366/0003702971942312)*, Applied Spectroscopy, 51, 1311-1315, 1997. [SciX](https://scixplorer.org/abs/1997ApSpe..51.1311V/abstract).
[^cite-gorman2019]: M. N. Gorman, S. N. Yurchenko, J. Tennyson, *[ExoMol molecular line lists XXXVI: X²Π-X²Π and A²Σ⁺-X²Π transitions of SH](https://doi.org/10.1093/mnras/stz2517)*, Monthly Notices of the Royal Astronomical Society, 490, 1652-1665, 2019. [SciX](https://scixplorer.org/abs/2019MNRAS.490.1652G/abstract).
[^cite-grosch2015]: H. Grosch, A. Fateev, S. Clausen, *[UV absorption cross-sections of selected sulfur-containing compounds at temperatures up to 500 °C](https://doi.org/10.1016/j.jqsrt.2014.11.020)*, Journal of Quantitative Spectroscopy and Radiative Transfer, 154, 28-34, 2015. [SciX](https://scixplorer.org/abs/2015JQSRT.154...28G/abstract).
[^cite-nicovich1988]: J. M. Nicovich, P. H. Wine, *[Temperature-dependent absorption cross sections for hydrogen peroxide vapor](https://doi.org/10.1029/JD093iD03p02417)*, Journal of Geophysical Research: Atmospheres, 93, 2417-2421, 1988. [SciX](https://scixplorer.org/abs/1988JGR....93.2417N/abstract).
[^cite-zuev1990]: A. P. Zuev, A. Yu. Starikovskii, *[UV absorption cross section of the molecules O2, NO, N2O, CO2, H2O, and NO2](https://doi.org/10.1007/BF00665356)*, Journal of Applied Spectroscopy, 52, 304-313, 1990.
