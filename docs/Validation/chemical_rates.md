# Chemical rates

## What this page checks

A chemical network is a list of reactions with their rate coefficients. VULCAN reads the forward rates from a text file in `thermo/` and computes the reverse rates from the Gibbs energies of the species. This page compares both with known answers: the balance of forward and reverse rates at chemical equilibrium, measured and evaluated rates of single reactions, and the network of another photochemical code. A wrong entry in the file changes the abundances of the species that the reaction makes or destroys. Each case below gives its reason, its setup, its reference and a command to repeat it. The [overview](index.md) lists all cases.

## Reactions balance at chemical equilibrium

**Why this check exists.** Many reactions need a collision partner M, any other molecule of the gas, which carries energy away or brings it in. M is not used up, so it must stand on both sides of the reaction. If the network file lists M on one side only, one direction of the reaction misses the density of the gas as a factor. The model then no longer relaxes to chemical equilibrium in the hot, deep atmosphere.

**What it tests.** The test computes both rates of every reversible reaction at a composition where they must be equal. It gives each species $i$ the number density

$$n_i = \frac{P_0}{k_B T} \exp\left(-\frac{g_i}{R T}\right),$$

which satisfies the equilibrium of every reversible reaction. Here $P_0$ is the standard pressure of 1 bar, $k_B$ the Boltzmann constant, $T$ the temperature in K, $g_i$ the Gibbs energy of the species in J/mol and $R$ the gas constant. The rates come from the functions that VULCAN generates from the network file, at 800 K with $[M] = 10^{19}$ cm$^{-3}$ and at 2500 K with $[M] = 3 \times 10^{19}$ cm$^{-3}$. Each forward rate must be the product of its rate coefficient and the densities of the reactants, M included, and the reverse rate must be equal to it. The forward rate coefficient is a made-up number that differs between the reactions and between the 2 states, so that a mix-up shows. The densities $n_i$ stand for no real gas: they do not add up to $[M]$, and the test does not need that. The test runs for the 6 network files that PROTEUS can select.

**How we know the right answer.** This is the principle of detailed balance: in equilibrium each reaction runs equally fast in both directions. Thermodynamics fixes the equilibrium constant of each reaction. The balance of each single reaction also needs that the motion of the molecules is reversible in time (microscopic reversibility). It does not depend on the value of the rate coefficient.

**Why it matters.** The abundances in the deep atmosphere set what vertical mixing carries upward. A network that misses equilibrium there also gives wrong abundances higher up.

![Reverse rate against forward rate of each three-body reaction at chemical equilibrium, with and without M as a product](../assets/validation/chemical_rates_detailed_balance.svg#only-light){ width="80%" }
![Reverse rate against forward rate of each three-body reaction at chemical equilibrium, with and without M as a product](../assets/validation/chemical_rates_detailed_balance_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each circle is one reaction with M in `SNCHO_photo_network.txt`, the older of the 2 sulfur networks of PROTEUS, at 2500 K. The horizontal axis is its forward rate and the vertical axis its reverse rate, both in cm$^{-3}$ s$^{-1}$. The size of a rate has no meaning here, because the test chooses the rate coefficients; only the comparison of the 2 directions counts. A pass means that all circles lie on the dashed line of equal rates. The dotted line shows the same reactions with the reverse rate divided by $[M]$, as if M were missing from the products: it lies more than 19 powers of 10 too low. The test also checks 800 K and the reactions without M, which the plot leaves out.

**Known limit.** This case cannot detect an incorrect forward rate. It also cannot detect an incorrect Gibbs energy because the densities and the reverse rates use the same Gibbs energies. The other cases on this page check rate coefficients for individual reactions against independent references.

??? info "Test details"
    - Reference: detailed balance at the equilibrium composition of the NASA 9-coefficient Gibbs energies
    - Tolerance: relative difference between the 2 rates below 1e-11 for every reversible reaction; forward rate equal to mass action within `rtol=1e-12`
    - Test id: `tests/test_make_chem_funs.py::test_net_rates_vanish_at_chemical_equilibrium`
    - Command: `pytest tests/test_make_chem_funs.py::test_net_rates_vanish_at_chemical_equilibrium` (add `--validation-plots` to write the plot pair)
    - Related test in the same file: `test_third_body_is_a_reactant_and_a_product` checks that each three-body reaction has one M on each side and a reverse rate, in each of the 20 network files in `thermo/`
    - Related test in the same file: `test_each_reaction_keeps_its_atoms` counts the atoms on both sides of each reaction from the names of the species, in all 21 network files: the 20 in `thermo/` and the Venus network in `thermo/Test_networks/`
    - Related test in the same file: `test_each_reaction_changes_its_own_species` checks, one reaction at a time, which species the solver changes and by how much, for the same 6 networks
    - Related test in the same file: `test_forward_rate_reaches_both_density_limits` checks the temperature and density dependence of CH3 + CH3 + M → C2H6 + M against the 6 coefficients of its line

## HNCO breaks up at the measured rate

**Why this check exists.** A rate coefficient reaches the network file by hand. A wrong exponent, a wrong unit or a missing product changes the chemistry without an error message.

**What it tests.** Heat breaks isocyanic acid (HNCO) into H and NCO. The test reads the rate of HNCO + M → H + NCO + M from each of the 13 network files that list it, at 7 temperatures from 2120 to 2570 K, and compares it with the published fit. The published coefficient is per mole; the test divides it by the Avogadro constant.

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

## CS2 is lost to hydrogen within a factor of 2 of the measured rate

**Why this check exists.** Carbon disulfide (CS$_2$) reacts with atomic hydrogen to form SH and CS. The 2 sulfur networks in PROTEUS give rate coefficients that differ by a factor of 23 to 36 between 1170 and 1810 K. A shock tube experiment gives an independent estimate.

**What it tests.** The file `SNCHO_photo_network_2025.txt` lists the opposite reaction, SH + CS → CS$_2$ + H, with a constant rate coefficient of $10^{-11}$ cm$^3$ s$^{-1}$. VULCAN uses this coefficient and the Gibbs energies of the 4 species to calculate the rate coefficient for CS$_2$ + H → SH + CS. The older file, `SNCHO_photo_network.txt`, lists this direction directly. The test compares both coefficients with the experimental fit at 7 temperatures from 1170 to 1810 K. It divides the published coefficient by the Avogadro constant to convert from moles to molecules.

**How we know the right answer.** Woiki & Roth (1996)[^cite-woiki1996] made H atoms behind shock waves in argon with 98 to 300 ppm of CS$_2$, and measured with light at 121.6 nm how fast the H atoms disappear. There is much more CS$_2$ than H, so the amount of CS$_2$ hardly changes and the decay of H gives the rate coefficient. Their fit is $k = 1.4 \times 10^{15} \exp(-9250\,\mathrm{K}/T)$ cm$^3$ mol$^{-1}$ s$^{-1}$, with an uncertainty of about 20 %. They did not measure the products. They infer SH + CS from the reaction enthalpies.

**Why it matters.** At a given density of H atoms, a smaller rate coefficient gives CS$_2$ a longer lifetime against this reaction. Other reactions also affect the abundance of CS$_2$, as the [comparison of the 2 sulfur networks](../Explanations/chemical_networks.md#the-two-sulfur-networks-of-proteus) shows.

![Rate coefficient of CS2 + H against temperature: shock tube fit, 2025 network and older network](../assets/validation/chemical_rates_cs2_loss.svg#only-light){ width="80%" }
![Rate coefficient of CS2 + H against temperature: shock tube fit, 2025 network and older network](../assets/validation/chemical_rates_cs2_loss_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis gives the temperature in K. The vertical axis gives the rate coefficient in cm$^3$ s$^{-1}$ on a logarithmic scale. The points sample the published fit. The error bars show its ±20 % uncertainty. The shaded band extends from half to twice the fit. The solid line (2025 network) stays inside this band at 0.52 to 0.58 times the fit, below every error bar. The dashed line (older network) lies a factor of 44 to 62 below the fit.

**Known limit.** The factor of 2 allows for the rounded coefficient of $10^{-11}$ in the 2025 network. The [source named in the file](../Explanations/chemical_networks.md#limits-of-the-2025-file) gives no value for this reaction. A pass here does not establish agreement within the experimental uncertainty. The [comparison with the stored plot](index.md#plots-written-by-the-tests) can detect changes within the band. The test gives no constraint below 1170 K. At 295 to 490 K, Kerr et al. (2019)[^cite-kerr2019] measured the addition of H to CS$_2$. Their calculations suggest that HSCS is the main addition product. Neither network includes HSCS.

??? info "Test details"
    - Reference: Woiki & Roth (1996)[^cite-woiki1996], Eq. 4 on p. 283, single runs in Fig. 6
    - Tolerance: The ratio of the 2025 coefficient to the fit must lie strictly between 0.5 and 2. To check the temperature dependence, the largest ratio must be less than 1.2 times the smallest. The test gives 1.11. The ratio of the fit to the older coefficient must lie strictly between 40 and 65.
    - Test id: `tests/test_make_chem_funs.py::test_cs2_loss_follows_the_shock_tube_rate`
    - Command: `pytest tests/test_make_chem_funs.py::test_cs2_loss_follows_the_shock_tube_rate` (add `--validation-plots` to write the plot pair)

## CN and CO2 react as slowly as measured

**Why this check exists.** Reactions with an energy barrier are slow in cold gas and fast in hot gas. A single number, measured in a flame, hides the barrier. For CN + CO$_2$, the flame value is 65 times the rate in the network file at 2000 K.

**What it tests.** The test reads the rate coefficient of CN + CO$_2$ → CO + NCO from `SNCHO_photo_network_2025.txt`. The file holds the rate that Wang et al. (1991)[^cite-wang1991] calculate from the energy barrier of the reaction. In hot gas, from 2517 to 3509 K, it must lie within a factor of 2 of a shock tube measurement. In colder gas it must lie below 2 upper limits, at 743 and 1000 K, from experiments that saw no reaction.

**How we know the right answer.** Wang et al. (1991)[^cite-wang1991] collect the measurements in their Table IV. The shock tube experiment, by Lindackers et al. (1990)[^cite-lindackers1990], gives $4.98 \times 10^{-10} \exp(-18000\,\mathrm{K}/T)$ cm$^3$ s$^{-1}$. The upper limits are $5.0 \times 10^{-16}$ cm$^3$ s$^{-1}$ at 743 K and $4.15 \times 10^{-15}$ cm$^3$ s$^{-1}$ at 1000 K. The limit at 743 K is from an experiment of Wang et al. themselves. The limit at 1000 K, the flame value and a measurement at 300 K are from other experiments in the same table.

**Why it matters.** CN also reacts to form HCN. A CN + CO$_2$ rate that is too fast takes CN away, which lowers HCN and raises NH$_3$. The [explanation of these rates](../Explanations/chemical_networks.md#three-rates-that-need-care) gives the size of the effect.

![Rate coefficient of CN + CO2 against temperature: network file, shock tube fit, upper limits and flame value](../assets/validation/chemical_rates_cn_co2.svg#only-light){ width="80%" }
![Rate coefficient of CN + CO2 against temperature: network file, shock tube fit, upper limits and flame value](../assets/validation/chemical_rates_cn_co2_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The axes are the temperature in K and the rate coefficient in cm$^3$ s$^{-1}$ (logarithmic). The solid line is the network file. Circles sample the shock tube fit, and triangles are the upper limits. A pass means that the line is within a factor of 2 of the circles and below the triangles. The line is 1.6 to 2.0 times the fit. The dashed line is a flame value from 1830 to 2400 K, which the test does not use. It is 14 to 148 times the rate in the network file.

**Known limit.** The upper limits only exclude a much faster reaction. They are 4200 times (743 K) and 170 times (1000 K) the rate in the file. Between 1000 and 2517 K the only measurement is the flame value, which disagrees with the calculation. One experiment did report a reaction at 300 K, with $2.3 \times 10^{-14}$ cm$^3$ s$^{-1}$. Wang et al. suggest that impurities such as O$_2$ caused it.

??? info "Test details"
    - Reference: Wang et al. (1991)[^cite-wang1991], Table IV on p. 157
    - Tolerance: ratio to the shock tube fit strictly between 0.5 and 2 at 7 temperatures; below the upper limit at 743 and 1000 K
    - Test id: `tests/test_make_chem_funs.py::test_cn_and_co2_react_at_the_measured_rate`
    - Command: `pytest tests/test_make_chem_funs.py::test_cn_and_co2_react_at_the_measured_rate` (add `--validation-plots` to write the plot pair)
    - Related test in the same file: `test_every_network_lists_the_published_rate` compares 6 rates in every network file with their published formulas, within 2 %: CN + CO$_2$, S + O$_2$, the channels of HCN + O to NCO + H and CO + NH, and the channels of C + C$_2$H$_2$ to C$_3$H + H and C$_3$ + H$_2$ (Hickson et al. (2016)[^cite-hickson2016]). The 2 `CRAHCNO` files have their own rates and are left out.

## Sulfur atoms burn in O2 at the measured rate

**Why this check exists.** Two reactions with similar names, S + O$_2$ and O + S$_2$, can be mixed up when a rate is copied from a table. Both make SO, so the network still balances and no error appears.

**What it tests.** The test reads the rate coefficient of S + O$_2$ → SO + O from `SNCHO_photo_network_2025.txt`. The file holds a fit to several experiments from 298 to 3460 K, listed in the NIST Chemical Kinetics Database (Allison (2008)[^cite-allison2008]) under Lu et al. (2004)[^cite-lu2004]. The test compares the value with 2 references: one for cold gas, from 252 to 505 K, and one for hot gas, from 980 to 1610 K.

**How we know the right answer.** In cold gas, the panel of Burkholder et al. (2019)[^cite-burkholder2019] at the Jet Propulsion Laboratory (JPL) averages 8 measurements at room temperature. It recommends $1.6 \times 10^{-12} \exp(100\,\mathrm{K}/T)$ cm$^3$ s$^{-1}$. In hot gas, Tsuchiya et al. (1997)[^cite-tsuchiya1997] measured $2.51 \times 10^{-11} \exp(-15.3\,\mathrm{kJ\,mol^{-1}}/(RT))$ cm$^3$ s$^{-1}$, with the gas constant $R$. We take this fit from the NIST database.

**Why it matters.** The reaction turns sulfur atoms into SO, a step on the way to SO$_2$.

![Rate coefficient of S + O2 against temperature: network file, JPL recommendation and shock tube fit](../assets/validation/chemical_rates_s_o2.svg#only-light){ width="80%" }
![Rate coefficient of S + O2 against temperature: network file, JPL recommendation and shock tube fit](../assets/validation/chemical_rates_s_o2_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K. The vertical axis is the rate coefficient in cm$^3$ s$^{-1}$ on a logarithmic scale. The line is the network file. The circles are the JPL recommendation and the squares the fit for hot gas. A pass means that the line stays within 5 % of the squares and within a factor of 1.44 of the circles.

**Known limit.** At 298 K the line is 22 % below the JPL recommendation. This is slightly more than the uncertainty of JPL, a factor of 1.2, and less than that factor applied twice (1.44). The JPL average includes the data of Lu et al. at room temperature, so the 2 are not fully independent. We do not know which hot experiments went into the fit in the file. If the data of Tsuchiya et al. did, the check in hot gas is not independent either. Below 298 K the fit is extrapolated.

??? info "Test details"
    - Reference: Burkholder et al. (2019)[^cite-burkholder2019], Table 1 and note I73; Tsuchiya et al. (1997)[^cite-tsuchiya1997], record 1997TSU/KAM57-66 of the NIST database
    - Tolerance: a factor of 1.44 (the JPL uncertainty of 1.2 at 298 K, applied twice) for 7 temperatures from 252 to 505 K; `rtol=0.05` for 7 temperatures from 980 to 1610 K
    - Test id: `tests/test_make_chem_funs.py::test_s_and_o2_react_at_the_measured_rate`
    - Command: `pytest tests/test_make_chem_funs.py::test_s_and_o2_react_at_the_measured_rate` (add `--validation-plots` to write the plot pair)
    - Related test in the same file: `test_every_network_lists_the_published_rate` checks this rate in every network file that lists it, within 2 %. The 2 `CRAHCNO` files have their own rates and are left out.

## The channels of HCN + O add up to the known total

**Why this check exists.** One pair of molecules can react in several ways, called channels. Each channel needs its own line with its own rate. If a line holds the rate of another channel, the total is wrong, and the wrong products form.

**What it tests.** HCN + O makes NCO + H, CO + NH, OH + CN or NO + CH. The test takes all 4 rate coefficients from `SNCHO_photo_network_2025.txt` at 30 temperatures from 450 to 2500 K. The file lists the last 2 channels in the opposite direction, so VULCAN computes them from the Gibbs energies. The sum must agree with the evaluated total rate, and NCO + H must be the fastest channel.

**How we know the right answer.** Baulch et al. (2005)[^cite-baulch2005] review 5 experiments and recommend a total rate coefficient of $2.3 \times 10^{-18}\,T^{2.1} \exp(-3075\,\mathrm{K}/T)$ cm$^3$ s$^{-1}$. They give its reliability as 0.2 in $\log_{10} k$ at 450 K, rising to 0.3 at 2500 K. This is a factor of 1.6 to 2.0. They also state that NCO + H is the main channel at all temperatures.

**Why it matters.** This reaction destroys HCN where oxygen atoms are present. The 2 main channels make different molecules, NCO or NH.

![Rate coefficients of 3 channels of HCN + O and the sum of all channels, divided by the evaluated total rate, against temperature](../assets/validation/chemical_rates_hcn_o.svg#only-light){ width="80%" }
![Rate coefficients of 3 channels of HCN + O and the sum of all channels, divided by the evaluated total rate, against temperature](../assets/validation/chemical_rates_hcn_o_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The axes are the temperature in K and a rate coefficient divided by the evaluated total. The solid line is the sum of the 4 channels; NCO + H is dashed, CO + NH dotted and OH + CN dash-dotted. NO + CH is below 0.02 % of the sum and is not drawn. The shaded band is the reliability that Baulch et al. give. A pass means that the solid line stays inside the band and that NCO + H lies above the other channels. The sum is 0.98 to 1.32 times the evaluated total.

**Known limit.** No experiment measures the share of each channel well. The rates of NCO + H and CO + NH are calculations of Perry & Melius (1985)[^cite-perry1985], and Baulch et al. use the measurements of the same paper. The calculation covers 300 to 2400 K, so the test extrapolates it above 2400 K. OH + CN is at most 6.2 % of the sum, so the check does not constrain it.

??? info "Test details"
    - Reference: Baulch et al. (2005)[^cite-baulch2005], p. 833
    - Tolerance: difference in $\log_{10} k$ below 0.2 at 450 K, rising linearly with temperature to 0.3 at 2500 K; every channel above 0 and NCO + H the fastest at each temperature
    - Test id: `tests/test_make_chem_funs.py::test_hcn_and_o_react_at_the_evaluated_total_rate`
    - Command: `pytest tests/test_make_chem_funs.py::test_hcn_and_o_react_at_the_evaluated_total_rate` (add `--validation-plots` to write the plot pair)
    - Related test in the same file: `test_every_network_lists_the_published_rate` checks the channels to NCO + H and CO + NH in every network file that lists them, within 2 %. The 2 `CRAHCNO` files have their own rates and are left out.

## CH2CN and hydrogen form CH3CN at the rate of a second code

**Why this check exists.** The rate of a recombination has 2 limits, and the network file gives 3 coefficients for each. In thin gas, each new molecule needs a collision to lose its energy, so the rate coefficient times $[M]$ grows with the density. In dense gas, collisions are frequent and this product no longer depends on $[M]$. Exchanged limits, or a wrong exponent in one of them, change the rate by many powers of 10 in part of the atmosphere.

**What it tests.** The test reads the rate of CH$_2$CN + H + M → CH$_3$CN + M from each network file that has it, for total densities $[M]$ from $10^{13}$ to $10^{25}$ cm$^{-3}$ at 500, 1000 and 2000 K. It checks the product of the rate coefficient and $[M]$ at all 7 densities.

**How we know the right answer.** The KINETICS code has its own network, archived with Tsai et al. (2023)[^cite-tsai2023]. It gives the low-density limit $k_0 = 10^{-29}$ cm$^6$ s$^{-1}$ and the high-density limit $k_\infty = 10^{-10}$ cm$^3$ s$^{-1}$. Neither depends on the temperature. The limits meet at $[M] = k_\infty / k_0 = 10^{19}$ cm$^{-3}$. Between the limits, the reference is the Lindemann form that VULCAN uses, $k_0 [M] / (1 + k_0 [M] / k_\infty)$.

**Why it matters.** This reaction makes acetonitrile (CH$_3$CN). At 1000 K the 2 limits meet at a pressure of 1.4 bar. Starlight drives the chemistry at much lower pressures, so $k_0$ sets the rate there. The effect on the rest of the chemistry is small, as 2 model runs show that are not part of this test. In a PROTEUS atmosphere of CO, H$_2$, He and N$_2$ (1424 K and 281 bar at the surface), a value of $k_0$ that is $10^9$ times too large, together with HNCO loss without M as a product, lowers CH$_2$CN by up to 69 times, at $1.7 \times 10^{-6}$ bar. The change is above 10 % only at pressures below about 0.5 bar, and there the volume mixing ratio of CH$_2$CN stays below $4 \times 10^{-10}$ in both runs. Every other species differs by less than 1 % between the runs wherever its mixing ratio is above $10^{-12}$.

![Rate coefficient of CH2CN + H + M times the total density, against the total density, with the two limits of the KINETICS network](../assets/validation/chemical_rates_ch2cn_addition.svg#only-light){ width="80%" }
![Rate coefficient of CH2CN + H + M times the total density, against the total density, with the two limits of the KINETICS network](../assets/validation/chemical_rates_ch2cn_addition_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the total number density $[M]$ in cm$^{-3}$. The vertical axis is the rate coefficient times $[M]$, in cm$^3$ s$^{-1}$. Circles are the network file at 1000 K. The dashed line is $k_0 [M]$ and the dotted line is $k_\infty$, both from KINETICS. A pass means that the circles follow the dashed line on the left and the dotted line on the right, with the circle at $10^{19}$ cm$^{-3}$ a factor of 2 below the point where they meet.

**Known limit.** Only the 2 limits come from KINETICS; the form between them is that of VULCAN. Neither file cites a measurement of this rate: VULCAN names an earlier model study, and KINETICS gives no source. This case shows that the 2 network files agree and not that the rate is right.

??? info "Test details"
    - Reference: `kinetics_network_sulfchlor.txt` in the archive of Tsai et al. (2023)[^cite-tsai2023], [10.5281/zenodo.7539038](https://doi.org/10.5281/zenodo.7539038)
    - Tolerance: `rtol=1e-6` at 7 densities and 3 temperatures
    - Test id: `tests/test_make_chem_funs.py::test_ch2cn_hydrogen_addition_follows_kinetics`
    - Command: `pytest tests/test_make_chem_funs.py::test_ch2cn_hydrogen_addition_follows_kinetics` (add `--validation-plots` to write the plot pair)

## The rate of N + CS in the 2025 sulfur network

**Why this check exists.** If the network lists S + CN → N + CS without a barrier, VULCAN can make N react with CS faster than they collide.

**What it tests.** At 200, 300 and 2000 K, the test checks both rate coefficients for N + CS ⇌ S + CN. It also infers the heat released from the change in the equilibrium constant between 200 and 300 K.

**How we know the right answer.** UMIST Rate22 gives the [estimated forward rate coefficient](../Explanations/chemical_networks.md#the-rate-of-n-cs-is-an-estimate). For the reverse reaction, the test divides the forward coefficient from the network by the equilibrium constant from the NASA-9 Gibbs energies. The heats of formation in the Active Thermochemical Tables (ATcT) give a heat release of 35.5 kJ/mol at 298.15 K.

**Why it matters.** An excessive rate of CS loss can shorten the time step in cold gas.

**Known limit.** UMIST gives the estimate for 38 to 300 K. The check at 2000 K tests the extrapolation only.

??? info "Test details"
    - Reference: UMIST Rate22, reaction 7456, Millar et al. (2024)[^cite-millar2024] and ATcT 1.202, Ruscic & Bross (2024)[^cite-ruscic2024]
    - Tolerance: `rtol=3e-3` for the forward coefficient, `rtol=1e-9` for the reverse coefficient and 1 kJ/mol for the heat release
    - Test id: `tests/test_make_chem_funs.py::test_n_and_cs_react_with_the_published_rate`
    - Command: `pytest tests/test_make_chem_funs.py::test_n_and_cs_react_with_the_published_rate`

[^cite-wu1990]: C. H. Wu, H. T. Wang, M. C. Lin, R. A. Fifer, *[Kinetics of carbon monoxide and hydrogen-atom production from the decomposition of cyanic acid in shock waves](https://doi.org/10.1021/j100371a028)*, The Journal of Physical Chemistry, 94, 3344-3347, 1990.
[^cite-woiki1996]: D. Woiki, P. Roth, *[A Shock Tube Study of the Reactions of H Atoms with COS, CS2, and H2S](https://doi.org/10.1002/ijch.199600039)*, Israel Journal of Chemistry, 36, 279-283, 1996.
[^cite-kerr2019]: K. E. Kerr, Y. Gao, P. Marshall, *[Experimental and computational studies of the kinetics of the reaction of hydrogen atoms with carbon disulfide](https://doi.org/10.1016/j.proci.2018.06.091)*, Proceedings of the Combustion Institute, 37, 373-379, 2019.
[^cite-tsai2023]: S.-M. Tsai, E. K. H. Lee, D. Powell, P. Gao, X. Zhang, J. Moses, E. Hébrard, O. Venot, V. Parmentier, S. Jordan, R. Hu, M. K. Alam, L. Alderson, N. M. Batalha, J. L. Bean, B. Benneke, C. J. Bierson, R. P. Brady, L. Carone, A. L. Carter, K. L. Chubb, J. Inglis, J. Leconte, M. Line, M. López-Morales, Y. Miguel, K. Molaverdikhani, Z. Rustamkulov, D. K. Sing, K. B. Stevenson, H. R. Wakeford, J. Yang, K. Aggarwal, R. Baeyens, S. Barat, M. de Val-Borro, T. Daylan, J. J. Fortney, K. France, J. M. Goyal, D. Grant, J. Kirk, L. Kreidberg, A. Louca, S. E. Moran, S. Mukherjee, E. Nasedkin, K. Ohno, B. V. Rackham, S. Redfield, J. Taylor, P. Tremblin, C. Visscher, N. L. Wallack, L. Welbanks, A. Youngblood, E.-M. Ahrer, N. E. Batalha, P. Behr, Z. K. Berta-Thompson, J. Blecic, S. L. Casewell, I. J. M. Crossfield, N. Crouzet, P. E. Cubillos, L. Decin, J.-M. Désert, A. D. Feinstein, N. P. Gibson, J. Harrington, K. Heng, T. Henning, E. M.-R. Kempton, J. Krick, P.-O. Lagage, M. Lendl, J. D. Lothringer, M. Mansfield, N. J. Mayne, T. Mikal-Evans, E. Palle, E. Schlawin, O. Shorttle, P. J. Wheatley, S. N. Yurchenko, *[Photochemically produced SO2 in the atmosphere of WASP-39b](https://doi.org/10.1038/s41586-023-05902-2)*, Nature, 617, 483-487, 2023. [SciX](https://scixplorer.org/abs/2023Natur.617..483T/abstract).
[^cite-millar2024]: T. J. Millar, C. Walsh, M. Van de Sande, A. J. Markwick, *[The UMIST Database for Astrochemistry 2022](https://doi.org/10.1051/0004-6361/202346908)*, Astronomy & Astrophysics, 682, A109, 2024. [SciX](https://scixplorer.org/abs/2024A%26A...682A.109M/abstract).
[^cite-ruscic2024]: B. Ruscic, D. H. Bross, *[Active Thermochemical Tables](https://doi.org/10.17038/CSE/2440256)*, version 1.202, Argonne National Laboratory, 2024.
[^cite-wang1991]: N. S. Wang, D. L. Yang, M. C. Lin, C. F. Melius, *[Kinetics of CN reactions with N2O and CO2](https://doi.org/10.1002/kin.550230206)*, International Journal of Chemical Kinetics, 23, 151-160, 1991.
[^cite-lindackers1990]: D. Lindackers, M. Burmeister, P. Roth, *[High-temperature kinetics of the reaction CN + CO2](https://doi.org/10.1016/0010-2180%2890%2990023-K)*, Combustion and Flame, 81, 251-259, 1990.
[^cite-burkholder2019]: J. B. Burkholder, S. P. Sander, J. Abbatt, J. R. Barker, C. Cappa, J. D. Crounse, T. S. Dibble, R. E. Huie, C. E. Kolb, M. J. Kurylo, V. L. Orkin, C. J. Percival, D. M. Wilmouth, P. H. Wine, *Chemical Kinetics and Photochemical Data for Use in Atmospheric Studies, Evaluation No. 19*, JPL Publication 19-5, Jet Propulsion Laboratory, Pasadena, 2019.
[^cite-tsuchiya1997]: K. Tsuchiya, K. Kamiya, H. Matsui, *[Studies on the oxidation mechanism of H2S based on direct examination of the key reactions](https://doi.org/10.1002/%28SICI%291097-4601%281997%2929:1%3C57::AID-KIN7%3E3.0.CO;2-K)*, International Journal of Chemical Kinetics, 29, 57-66, 1997.
[^cite-allison2008]: T. Allison, *[NIST Chemical Kinetics Database](https://doi.org/10.18434/T4Z302)*, National Institute of Standards and Technology, 2008.
[^cite-lu2004]: C.-W. Lu, Y.-J. Wu, Y.-P. Lee, R. S. Zhu, M. C. Lin, *[Experimental and theoretical investigations of rate coefficients of the reaction S(3P)+O2 in the temperature range 298-878 K](https://doi.org/10.1063/1.1792611)*, The Journal of Chemical Physics, 121, 8271-8278, 2004.
[^cite-baulch2005]: D. L. Baulch, C. T. Bowman, C. J. Cobos, R. A. Cox, T. Just, J. A. Kerr, M. J. Pilling, D. Stocker, J. Troe, W. Tsang, R. W. Walker, J. Warnatz, *[Evaluated Kinetic Data for Combustion Modeling: Supplement II](https://doi.org/10.1063/1.1748524)*, Journal of Physical and Chemical Reference Data, 34, 757-1397, 2005.
[^cite-perry1985]: R. A. Perry, C. F. Melius, *[The rate and mechanism of the reaction of HCN with oxygen atoms over the temperature range 540-900 K](https://doi.org/10.1016/S0082-0784%2885%2980553-1)*, Symposium (International) on Combustion, 20, 639-646, 1985.
[^cite-hickson2016]: K. M. Hickson, J.-C. Loison, V. Wakelam, *[Temperature dependent product yields for the spin forbidden singlet channel of the C(3P) + C2H2 reaction](https://doi.org/10.1016/j.cplett.2016.07.004)*, Chemical Physics Letters, 659, 70-75, 2016.
