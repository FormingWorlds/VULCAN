# How 3 rates change an atmosphere

Which gases depend on the rates of CN + CO$_2$, S + O$_2$ and HCN + O? Mostly HCN, NH$_3$ and NCO, through CN + CO$_2$. S + O$_2$ sets the little O$_2$ that is left high in a hot atmosphere.

To find this, we ran the same atmosphere twice, once with the rate in the network file and once with another value from the literature. The table in [Three rates that need care](chemical_networks.md#three-rates-that-need-care) gives the rates in the files. The other values are:

| Reaction | Other value (cm$^3$ s$^{-1}$) | What it is |
|---|---|---|
| CN + CO$_2$ → CO + NCO | $6.14\times10^{-12}$ in the hot atmospheres | measured in a flame, listed by Wang et al. (1991)[^cite-wang1991] |
| CN + CO$_2$ → CO + NCO | $2.31\times10^{-14}$ on Earth and Venus | measured at 300 K, perhaps raised by impurities, listed by Wang et al. (1991)[^cite-wang1991] |
| S + O$_2$ → SO + O | $2.19\times10^{-11}\exp(-84/T)$ | the rate of O + S$_2$, a different reaction |
| HCN + O → NCO + H | $4.50\times10^{-15}\,T^{1.58}\exp(-13400/T)$ | the rate of the channel to OH + CN |

$T$ is the temperature in K. "Rises" and "falls" below mean the change from the other value to the rate in the file.

## Two hot atmospheres: HCN rises and NH3 falls

What does CN + CO$_2$ do in hot gas? The flame value is 65 times the rate in the file at 2000 K. It uses up CN, from which HCN forms. The table gives the largest change of the mixing ratio in any layer where the gas exceeds 1 ppm in either run, with the 2025 network.

| Surface of the atmosphere | HCN rises by | NH$_3$ falls by |
|---|---|---|
| 1987 K, 105 bar | 31 % | 12 % |
| 1424 K, 281 bar | 25 % | 11 % |

The change starts between 980 and 1450 K, and mixing carries it up.

In the same 2 atmospheres, S + O$_2$ or HCN + O alone changes no main gas above 1 ppm by more than 0.13 %. A stricter solver changes these gases by up to 0.13 % too, so the runs show no effect. The main gases here are H$_2$, H$_2$O, CO, CO$_2$, CH$_4$, N$_2$, NH$_3$, HCN, H$_2$S, SO$_2$ and COS.

**Known limits.**

- Read the table to about 1 percentage point. A repeat at 1424 K, 2,500 times longer in model time, gives 26 % and 10 %. In that repeat the ratios of O, C, N and S atoms to H atoms in the column drift by up to 1.5 %. In the runs of the table they stay within 0.4 % of their start.
- We did not test an atmosphere rich in oxygen atoms or sulfur atoms.

## A surface at 1688 K: only trace gases change

Do all 3 rates together change a third hot atmosphere, with 1688 K and 105 bar at the surface? Only 2 trace gases change:

- HCN rises by up to 46 %, to 1.1 × 10$^{-7}$.
- O$_2$ rises from 4.3 × 10$^{-11}$ to 1.4 × 10$^{-10}$ near 6 microbar. There S + O$_2$ uses almost all the O$_2$. At the 180 K of this layer its rate coefficient in the file is 4.6 times smaller than the other value.

In this atmosphere 2 runs with the same rates can end up to 10 % apart. We therefore ran each set of rates 5 times, with start values that differ by up to 10$^{-12}$ of themselves. A gas counts as changed in a layer if the gap between the 5 old and the 5 new values is wider than the spread of either set. The numbers above compare the medians.

No gas above 1 ppm changes in any layer by this rule. We looked at gases down to a mixing ratio of 10$^{-10}$.

## Earth: NCO falls and HCN rises

What does CN + CO$_2$ do in cold gas? We ran the Earth example with `NCHO_earth_photo_network.txt`, at 187 to 300 K. There the constant is more than 10$^{17}$ times the rate in the file. The clearest changes are in 2 trace gases:

- NCO falls by more than 170 times near 5 microbar, to a mixing ratio of 5 × 10$^{-13}$.
- HCN rises by up to 20 %, near 14 microbar, to 4.5 × 10$^{-11}$.

We made 2 pairs of runs. The 2 pairs differ only in the data of excited nitrogen, N($^2$D). Runs with the same CN + CO$_2$ rate therefore show how far apart 2 runs can be without a change of this rate.

- **CH$_4$, H$_2$ and H$_2$O** rise by 0.1 to 0.2 % in both pairs in part of the layers. There runs with the same rate are less than 0.1 % apart.
- **CO and CO$_2$** differ by up to 13 %, but runs with the same rate are up to 18 % apart, so we cannot tell. With the constant, the reaction needs more than 10$^{12}$ s to change CO or CO$_2$, longer than the runs last.
- **The other gases above 1 ppm** show no change that is clearly larger than the difference between runs with the same rate.

## Venus: NCO, HCN and HNCO almost vanish

What do CN + CO$_2$ and S + O$_2$ do in a dry CO$_2$ atmosphere? We made 2 pairs of runs, with different step tolerances. In both pairs 3 gases almost vanish:

| Gas | Largest mixing ratio with the other values | With the rates in the file |
|---|---|---|
| NCO | 3.8 × 10$^{-4}$ and 5.1 × 10$^{-4}$ | 1.5 × 10$^{-15}$ and 1.9 × 10$^{-15}$ |
| HCN | 9.6 × 10$^{-8}$ and 1.4 × 10$^{-6}$ | 2.5 × 10$^{-11}$ and 3.2 × 10$^{-11}$ |
| HNCO | 6.3 × 10$^{-9}$ and 6.2 × 10$^{-9}$ | 4.5 × 10$^{-17}$ and 2.1 × 10$^{-16}$ |

With the constant, CN + CO$_2$ and its reverse make and use almost all the NCO near 1 bar. With the rate in the file they do almost nothing there.

**Known limits.**

- C$_2$H$_2$ + S and S + CN can only go forward in these runs, so they are not in balance with their reverse. S + CN removes CN, and we did not test how much this changes the numbers.
- We cannot tell how the rates change the other gases above 1 ppm. The runs of a pair end at different model times, and the pairs disagree: O$_2$ at 1 bar stays about the same in one pair and rises about 10 times in the other.

### Setup of the Venus runs

The column has the temperatures of `atm/venus.txt`, from 1 bar to 27 microbar, at 161 to 341 K. The gas starts with 3.5 % N$_2$, 45 ppm CO, 1 ppm SO$_2$ and 1 ppm H$_2$O. $K_{zz}$ is 10$^5$ cm$^2$ s$^{-1}$. VULCAN cannot read `thermo/Test_networks/SNCHO_venus_photo_network.txt` as supplied. We made these changes for all runs:

- We added a line `# reverse stops` before the photolysis list, and removed the table below `# re_end`.
- We left out SO + M and the reverse of C$_2$H$_2$ + S and of S + CN. At 161 K the reverse rates of these 3 are far faster than molecules collide.

**Where this is checked.** The rates are compared with measurements for [CN + CO$_2$](../Validation/chemical_rates.md#cn-and-co2-react-as-slowly-as-measured), [S + O$_2$](../Validation/chemical_rates.md#sulfur-atoms-burn-in-o2-at-the-measured-rate) and [HCN + O](../Validation/chemical_rates.md#the-channels-of-hcn-o-add-up-to-the-known-total). No test repeats the atmospheres of this page.

[^cite-wang1991]: N. S. Wang, D. L. Yang, M. C. Lin, C. F. Melius, *[Kinetics of CN reactions with N2O and CO2](https://doi.org/10.1002/kin.550230206)*, International Journal of Chemical Kinetics, 23, 151-160, 1991.
