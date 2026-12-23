# Chemical rates

## What this page checks

A chemical network is a list of reactions with their rate coefficients. VULCAN reads the forward rates from a text file in `thermo/` and computes the reverse rates from the Gibbs energies of the species. This page compares both with known answers: the balance of forward and reverse rates at chemical equilibrium, a shock tube measurement, and the network of another photochemical code. A wrong entry in the file changes the abundances of the species that the reaction makes or destroys. Each case below gives its reason, its setup, its reference and a command to repeat it. The [overview](index.md) lists all cases.

## Reactions balance at chemical equilibrium

**Why this check exists.** Many reactions need a collision partner M, any other molecule of the gas, which carries energy away or brings it in. M is not used up, so it must stand on both sides of the reaction. If the network file lists M on one side only, one direction of the reaction misses the density of the gas as a factor. The model then no longer relaxes to chemical equilibrium in the hot, deep atmosphere.

**What it tests.** The test sets the number density $n_i$ of each species $i$ to a value that satisfies the equilibrium of every reaction,

$$n_i = \frac{P_0}{k_B T} \exp\left(-\frac{g_i}{R T}\right),$$

where $P_0$ is the standard pressure of 1 bar, $k_B$ the Boltzmann constant, $T$ the temperature in K, $g_i$ the Gibbs energy of the species in J/mol and $R$ the gas constant. It then computes the forward and the reverse rate of every reversible reaction with the functions that VULCAN generates from the network file, at 800 K with $[M] = 10^{19}$ cm$^{-3}$ and at 2500 K with $[M] = 3 \times 10^{19}$ cm$^{-3}$. Each forward rate must be the product of its rate coefficient and the densities of the reactants, M included, and the reverse rate must be equal to it. The forward rate coefficient of each reaction is set to the number of the reaction, so that no 2 reactions have the same one. The densities $n_i$ stand for no real gas: they do not add up to $[M]$, and the test does not need that. The test runs for the 5 networks that PROTEUS can select.

**How we know the right answer.** This is the principle of detailed balance: in equilibrium each reaction runs equally fast in both directions. It follows from thermodynamics alone. It does not depend on the value of the rate coefficient, so this case cannot find a wrong forward rate; the next 2 cases do that for 2 reactions.

**Why it matters.** The abundances in the deep atmosphere set what vertical mixing carries upward. A network that misses equilibrium there also gives wrong abundances higher up.

![Reverse rate against forward rate of each three-body reaction at chemical equilibrium, with and without M as a product](../assets/validation/chemical_rates_detailed_balance.svg#only-light){ width="80%" }
![Reverse rate against forward rate of each three-body reaction at chemical equilibrium, with and without M as a product](../assets/validation/chemical_rates_detailed_balance_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each circle is one reaction with M in `SNCHO_photo_network.txt`, the default network of PROTEUS, at 2500 K. The horizontal axis is its forward rate and the vertical axis its reverse rate, both in cm$^{-3}$ s$^{-1}$. The size of a rate has no meaning here, because the test chooses the rate coefficients; only the comparison of the 2 directions counts. A pass means that all circles lie on the dashed line of equal rates. The dotted line shows the same reactions with the reverse rate divided by $[M]$, as if M were missing from the products: it lies more than 19 powers of 10 too low. The test also checks 800 K and the reactions without M, which the plot leaves out.

??? info "Test details"
    - Reference: detailed balance at the equilibrium composition of the NASA 9-coefficient Gibbs energies
    - Tolerance: relative difference between the 2 rates below 1e-11 for every reversible reaction; reverse rate below 1 % of the forward rate with M missing from the products; forward rate equal to mass action within `rtol=1e-12`
    - Test id: `tests/test_make_chem_funs.py::test_net_rates_vanish_at_chemical_equilibrium`
    - Command: `pytest tests/test_make_chem_funs.py::test_net_rates_vanish_at_chemical_equilibrium` (add `--validation-plots` to write the plot pair)
    - Related test in the same file: `test_third_body_is_a_reactant_and_a_product` checks that M stands on both sides of each reaction that has it, in every network file of `thermo/`
    - Related test in the same file: `test_forward_rate_reaches_both_density_limits` checks the temperature and density dependence of CH3 + CH3 + M → C2H6 + M against the 6 coefficients of its line

## HNCO breaks up at the measured rate

**Why this check exists.** A rate coefficient reaches the network file by hand. A wrong exponent, a wrong unit or a missing product changes the chemistry without an error message.

**What it tests.** The test reads the rate of HNCO + M → H + NCO + M from each of the 13 network files that list this reaction of isocyanic acid (HNCO), at 7 temperatures from 2120 to 2570 K, and compares it with the published fit. The published coefficient is per mole; the test divides it by the Avogadro constant.

**How we know the right answer.** Wu et al. (1990)[^cite-wu1990] measured the CO and the H atoms that HNCO makes in argon behind shock waves, and derived the rate from them with a kinetic model. They give $k = 10^{17.0} \exp(-56400/T)$ cm$^3$ mol$^{-1}$ s$^{-1}$ for HNCO + Ar → H + NCO + Ar.

**Why it matters.** The reverse of this reaction, H + NCO + M → HNCO + M, is one of the paths that make HNCO. VULCAN computes it from the forward rate.

![Rate coefficient of the break-up of HNCO against temperature, from the network file and from the shock tube fit](../assets/validation/chemical_rates_hnco_dissociation.svg#only-light){ width="80%" }
![Rate coefficient of the break-up of HNCO against temperature, from the network file and from the shock tube fit](../assets/validation/chemical_rates_hnco_dissociation_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K, over the range of the experiment. The vertical axis is the rate coefficient in cm$^3$ s$^{-1}$. The line is the network file and the circles are the published fit, not the single measurements. A pass means that the line runs through the circles.

**Known limit.** The case shows that the file holds the published fit. It does not test the fit below 2120 K, or for a collision partner other than argon; the model uses it there too.

??? info "Test details"
    - Reference: Wu et al. (1990)[^cite-wu1990], abstract, rate constant of reaction 2
    - Tolerance: `rtol=5e-3`, the rounding of the coefficient 1.66e-7 cm$^3$ s$^{-1}$ in the file
    - Test id: `tests/test_make_chem_funs.py::test_hnco_dissociation_follows_the_shock_tube_rate`
    - Command: `pytest tests/test_make_chem_funs.py::test_hnco_dissociation_follows_the_shock_tube_rate` (add `--validation-plots` to write the plot pair)

## CH2CN and hydrogen form CH3CN at the rate of a second code

**Why this check exists.** The rate of a recombination has 2 limits, which the network file gives as 2 columns. In thin gas, each new molecule needs a collision to lose its energy, so the rate coefficient times $[M]$ grows with the density. In dense gas, collisions are frequent and this product no longer depends on $[M]$. Exchanged columns, or a wrong exponent in one of them, change the rate by many powers of 10 in part of the atmosphere.

**What it tests.** The test reads the rate of CH$_2$CN + H + M → CH$_3$CN + M from each network file that has it, for total densities $[M]$ from $10^{13}$ to $10^{25}$ cm$^{-3}$ at 1000 K. It checks the product of the rate coefficient and $[M]$ in both limits and at the density where they meet.

**How we know the right answer.** The KINETICS code has its own network, archived with Tsai et al. (2023)[^cite-tsai2023]. It gives the low-density limit $k_0 = 10^{-29}$ cm$^6$ s$^{-1}$ and the high-density limit $k_\infty = 10^{-10}$ cm$^3$ s$^{-1}$. The limits meet at $[M] = k_\infty / k_0 = 10^{19}$ cm$^{-3}$, where the product of the rate coefficient and $[M]$ is half of $k_\infty$.

**Why it matters.** This reaction makes acetonitrile (CH$_3$CN). At 1000 K the 2 limits meet at a pressure of 1.4 bar. Starlight drives the chemistry at much lower pressures, so $k_0$ sets the rate there. The effect on the rest of the chemistry is small. In a PROTEUS atmosphere of CO, H$_2$, He and N$_2$ (1424 K and 281 bar at the surface), a value of $k_0$ that is $10^9$ times too large, together with HNCO loss without M as a product, lowers CH$_2$CN by up to 69 times. This happens at pressures below 0.5 bar, where the volume mixing ratio of CH$_2$CN stays below $4 \times 10^{-10}$ in both cases. Every other species with a mixing ratio above $10^{-12}$ changes by less than 1 %.

![Rate coefficient of CH2CN + H + M times the total density, against the total density, with the two limits of the KINETICS network](../assets/validation/chemical_rates_ch2cn_addition.svg#only-light){ width="80%" }
![Rate coefficient of CH2CN + H + M times the total density, against the total density, with the two limits of the KINETICS network](../assets/validation/chemical_rates_ch2cn_addition_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the total number density $[M]$ in cm$^{-3}$. The vertical axis is the rate coefficient times $[M]$, in cm$^3$ s$^{-1}$. Circles are the network file. The dashed line is $k_0 [M]$ and the dotted line is $k_\infty$, both from KINETICS. A pass means that the circles follow the dashed line on the left and the dotted line on the right, with the circle at $10^{19}$ cm$^{-3}$ a factor of 2 below the point where they meet.

**Known limit.** Neither file cites a measurement of this rate: VULCAN names an earlier model study, and KINETICS gives no source. This case shows that the codes agree and not that the rate is right.

??? info "Test details"
    - Reference: `kinetics_network_sulfchlor.txt` in the archive of Tsai et al. (2023)[^cite-tsai2023], [10.5281/zenodo.7539038](https://doi.org/10.5281/zenodo.7539038)
    - Tolerance: `rtol=1e-5` at 1e13, 1e19 and 1e25 cm$^{-3}$
    - Test id: `tests/test_make_chem_funs.py::test_ch2cn_hydrogen_addition_follows_kinetics`
    - Command: `pytest tests/test_make_chem_funs.py::test_ch2cn_hydrogen_addition_follows_kinetics` (add `--validation-plots` to write the plot pair)

[^cite-wu1990]: C. H. Wu, H. T. Wang, M. C. Lin, R. A. Fifer, *[Kinetics of CO and H atom production from the decomposition of HNCO in shock waves](https://doi.org/10.1021/j100371a028)*, The Journal of Physical Chemistry, 94, 3344-3347, 1990.
[^cite-tsai2023]: S.-M. Tsai, E. K. H. Lee, D. Powell, et al., *[Photochemically produced SO2 in the atmosphere of WASP-39b](https://doi.org/10.1038/s41586-023-05902-2)*, Nature, 617, 483-487, 2023.
