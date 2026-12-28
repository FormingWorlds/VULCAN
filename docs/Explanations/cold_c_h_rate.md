# The rate of C + H + M in cold gas

How fast do a carbon and a hydrogen atom join in cold gas? We know of no measurement, so VULCAN uses an estimate. The 15 network files with C + H + M → CH + M, where M is any collision partner, give it the rate coefficient

$$k = \frac{1.411 \times 10^{-29}}{T}\ \mathrm{cm^6\,s^{-1}},$$

with the temperature $T$ in K. It has no barrier. VULCAN computes the opposite direction, the break-up of CH, from this rate and the equilibrium constant.

## Where the number comes from

Dean & Hanson (1992)[^cite-dean1992] studied the break-up of CH in argon at 2500 to 3800 K and 0.5 to 1.3 atm. Their prefactor (Table I, reaction 7) is $1.9 \times 10^{14}$ cm$^3$ mol$^{-1}$ s$^{-1}$. Divided by the Avogadro constant, their fit is $3.16 \times 10^{-10} \exp(-33700\,\mathrm{K}/T)$ cm$^3$ s$^{-1}$. We chose the factor $1.411 \times 10^{-29}$ so that the break-up of CH equals this fit at 3150 K, the middle of the measured range.

## Why the rate falls as 1/T

The $1/T$ is a choice. The 2 atoms fly apart again unless M takes some of their energy. Slow atoms stay together longer, so we assume that they join more often in cold gas. The measured rate of H + H + Ar → H$_2$ + Ar falls in a similar way, as $T^{-0.8}$ between 77 and 298 K (Trainor et al. (1973)[^cite-trainor1973], values of the NIST Chemical Kinetics Database).

## Why the files list C and H joining, not CH breaking up

The barrier of the fit (33,700 K) is lower than the energy of the bond (40,570 K at 298 K). If VULCAN reversed the fit with the equilibrium constant, C and H would join ever faster as the gas cools. Take $k\,[M]$, the rate coefficient for C and H as 2 bodies in a gas of density $[M]$. At 200 K and 1 bar the reversed fit gives 5 cm$^3$ s$^{-1}$. Agúndez (2025)[^cite-agundez2025] sets a limit of 2 × 10$^{-9}$ cm$^3$ s$^{-1}$ for 2 neutral gases, at the upper end of their collision rates.

## Known limits of the rate

- Nobody has tested the rate with a partner other than argon, as far as we know.
- The rate has no limit at high density. At 100 K, $k\,[M]$ stays below 2 × 10$^{-9}$ cm$^3$ s$^{-1}$ up to about 200 bar.

**Where this is checked.** [CH breaks up at the measured rate](../Validation/chemical_rates.md#ch-breaks-up-at-the-measured-rate) and [C and H join more slowly than they collide](../Validation/chemical_rates.md#c-and-h-join-more-slowly-than-they-collide).

## What the rate changes

Which gases does this rate change? We compared it with the reverse of the fit in 3 atmospheres of PROTEUS, with `SNCHO_photo_network_2025.txt`. In the 2 atmospheres that are colder than about 240 K above 1 mbar, CS$_2$ rises at all 3 pressures of the table, and CS rises at 0.01 mbar and 1 microbar. Each entry of the table is the mixing ratio with the reverse of the fit → with the rate of the file, interpolated between the layers:

| Atmosphere | Pressure | CS | CS$_2$ | H$_2$CS | H$_2$CO |
|---|---|---|---|---|---|
| surface at 1688 K and 105 bar | 1 mbar, 183 K | 3.0 × 10$^{-17}$ → 2.6 × 10$^{-17}$ | 7.5 × 10$^{-9}$ → 7.7 × 10$^{-9}$ | 6.0 × 10$^{-11}$ → 5.0 × 10$^{-11}$ | 3.9 × 10$^{-9}$ → 3.7 × 10$^{-9}$ |
|  | 0.01 mbar, 180 K | 1.2 × 10$^{-12}$ → 1.9 × 10$^{-12}$ | 7.5 × 10$^{-9}$ → 1.2 × 10$^{-8}$ | 2.2 × 10$^{-10}$ → 4.9 × 10$^{-11}$ | 6.8 × 10$^{-9}$ → 3.4 × 10$^{-9}$ |
|  | 1 microbar, 180 K | 5.0 × 10$^{-11}$ → 9.0 × 10$^{-10}$ | 7.8 × 10$^{-9}$ → 2.3 × 10$^{-8}$ | 7.7 × 10$^{-10}$ → 5.5 × 10$^{-11}$ | 1.7 × 10$^{-8}$ → 3.4 × 10$^{-9}$ |
| surface at 1987 K and 105 bar | 1 mbar, 206 K | 8.7 × 10$^{-14}$ → 9.7 × 10$^{-14}$ | 6.9 × 10$^{-11}$ → 1.3 × 10$^{-10}$ | 2.2 × 10$^{-10}$ in both | 3.7 × 10$^{-8}$ in both |
|  | 0.01 mbar, 236 K | 1.1 × 10$^{-10}$ → 7.1 × 10$^{-10}$ | 1.6 × 10$^{-10}$ → 5.6 × 10$^{-10}$ | 3.2 × 10$^{-9}$ in both | 3.6 × 10$^{-8}$ in both |
|  | 1 microbar, 225 K | 2.7 × 10$^{-10}$ → 3.6 × 10$^{-9}$ | 1.8 × 10$^{-10}$ → 6.5 × 10$^{-10}$ | 5.6 × 10$^{-9}$ in both | 3.7 × 10$^{-8}$ → 3.6 × 10$^{-8}$ |
| surface at 1424 K and 281 bar | 1 microbar, 285 K | 3.2 × 10$^{-10}$ in both | 1.3 × 10$^{-6}$ in both | 1.3 × 10$^{-7}$ in both | 1.2 × 10$^{-8}$ in both |

### Other gases

With the surface at 1987 K, CS$_2$ rises by 28 % even at 1 bar. At 1 microbar C$_2$H$_4$ falls from 5.0 × 10$^{-9}$ to 2.1 × 10$^{-9}$ and CH$_2$ from 1.0 × 10$^{-9}$ to 7.9 × 10$^{-10}$. With the surface at 1424 K, where every layer has 285 K or more, no gas above a mixing ratio of 10$^{-10}$ changes by more than 0.1 %.

### Main gases

Where they are above 10$^{-6}$, CO, H$_2$O, CO$_2$, CH$_4$, H$_2$, N$_2$ and HCN change by less than 0.01 % in the 2 colder atmospheres, and H$_2$S and COS by less than 0.04 %. With the surface at 1688 K, NH$_3$ rises by 0.1 % near 0.015 microbar. This is within the error of the time steps. With shorter steps the new rate changes no main gas of this atmosphere by more than 0.03 %. And 6 runs with the rate of the file, from initial densities that differ by up to 10$^{-12}$ of their values, differ by up to 0.13 % in NH$_3$.

## Why the CS abundance rises

Near the top, light splits CO into C and O, and mixing carries the carbon atoms down. With the reverse of the fit, nearly all of them join with H on the way. With the rate of the file they react with H$_2$S and COS instead, which makes CS.

## Limits of the comparison

- **Other forms.** We tried 3 other forms of the rate in the atmospheres with the surface at 1688 K and 1987 K. They give 1.1 × 10$^{-33}$ to 5.8 × 10$^{-31}$ cm$^6$ s$^{-1}$ at 180 K, against 7.8 × 10$^{-32}$ here. No gas above a mixing ratio of 10$^{-10}$ changed by more than 0.0001 %.
- **C and H can join without M and send out light.** Millar et al. (2024)[^cite-millar2024] give 10$^{-17}$ cm$^3$ s$^{-1}$ for this from 10 to 300 K (reaction 8650). At 180 K it is faster than C + H + M below about 3 microbar. The network files do not have it. In the same 2 atmospheres, C + H + M takes less than 0.01 % of the C atoms that react, in every layer. We estimate the same limit for the reaction with light, in every layer up to 300 K.
- **Sulfur.** All 3 atmospheres contain sulfur. We did not test one without it, where the carbon atoms cannot make CS.

[^cite-dean1992]: A. J. Dean, R. K. Hanson, *[CH and C-atom time histories in dilute hydrocarbon pyrolysis: Measurements and kinetics calculations](https://doi.org/10.1002/kin.550240602)*, International Journal of Chemical Kinetics, 24, 517-532, 1992.
[^cite-trainor1973]: D. W. Trainor, D. O. Ham, F. Kaufman, *[Gas phase recombination of hydrogen and deuterium atoms](https://doi.org/10.1063/1.1679024)*, The Journal of Chemical Physics, 58, 4599-4609, 1973. Values at [77 K](https://kinetics.nist.gov/kinetics/Detail?id=1973TRA%2FHAM4599%3A6) and [298 K](https://kinetics.nist.gov/kinetics/Detail?id=1973TRA%2FHAM4599%3A3).
[^cite-agundez2025]: M. Agúndez, *[The mutual influence of disequilibrium composition and temperature in exoplanet atmospheres](https://doi.org/10.1051/0004-6361/202554732)*, Astronomy & Astrophysics, 699, A306, 2025. [SciX](https://scixplorer.org/abs/2025A%26A...699A.306A/abstract). The limit is in Sect. 2.1.1.
[^cite-millar2024]: T. J. Millar, C. Walsh, M. Van de Sande, A. J. Markwick, *[The UMIST Database for Astrochemistry 2022](https://doi.org/10.1051/0004-6361/202346908)*, Astronomy & Astrophysics, 682, A109, 2024. [SciX](https://scixplorer.org/abs/2024A%26A...682A.109M/abstract).
