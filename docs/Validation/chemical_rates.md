# Chemical rates

## What this page checks

A chemical network is a list of reactions with their rate coefficients. VULCAN reads the forward rates from a text file in `thermo/` and computes the reverse rates from the Gibbs energies of the species. This page compares both with known answers: the balance of forward and reverse rates at chemical equilibrium, the energy levels of the atoms, published heat data of molecules, measured and evaluated rates of single reactions, the limit of collisions, and the network of another photochemical code. A wrong entry in the file changes the abundances of the species that the reaction makes or destroys. Each case below gives its reason, its setup, its reference and a command to repeat it. The [overview](index.md) lists all cases.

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

**Known limit.** This case cannot detect an incorrect forward rate. Other cases on this page check rate coefficients for individual reactions against independent references. This case also cannot detect an incorrect Gibbs energy because the densities and the reverse rates use the same Gibbs energies. The [next case](#atoms-have-the-heat-data-of-their-energy-levels) does that for the atoms.

??? info "Test details"
    - Reference: detailed balance at the equilibrium composition of the NASA 9-coefficient Gibbs energies
    - Tolerance: relative difference between the 2 rates below 1e-11 for every reversible reaction; forward rate equal to mass action within `rtol=1e-12`
    - Test id: `tests/test_make_chem_funs.py::test_net_rates_vanish_at_chemical_equilibrium`
    - Command: `pytest tests/test_make_chem_funs.py::test_net_rates_vanish_at_chemical_equilibrium` (add `--validation-plots` to write the plot pair)
    - Related test in the same file: `test_third_body_is_a_reactant_and_a_product` checks that each three-body reaction has one M on each side and a reverse rate, in each of the 20 network files in `thermo/`
    - Related test in the same file: `test_each_reaction_keeps_its_atoms` counts the atoms on both sides of each reaction from the names of the species, in all 21 network files: the 20 in `thermo/` and the Venus network in `thermo/Test_networks/`
    - Related test in the same file: `test_each_reaction_changes_its_own_species` checks, one reaction at a time, which species the solver changes and by how much, for the same 6 networks
    - Related test in the same file: `test_forward_rate_reaches_both_density_limits` checks the temperature and density dependence of CH3 + CH3 + M → C2H6 + M against the 6 coefficients of its line

## Atoms have the heat data of their energy levels

**Why this check exists.** VULCAN computes each reverse rate from the heat capacity, the entropy and the enthalpy of the gases. The numbers come from a small text file for each gas in `thermo/NASA9/`. A file with the data of another gas gives no error message, but each reaction with this gas then runs backwards too fast or too slowly. With the data of a molecule in place of an atom, a reaction that forms 1 atom of excited nitrogen N($^2$D) in reverse would run 1,600 times too fast at 300 K. At 2000 K it would run 8,500 times too fast.

**What it tests.** An atom cannot rotate or vibrate, so its heat data follow from its mass and its energy levels alone. The test computes them for H, C, N, O, S and the excited atoms N($^2$D) and O($^1$D), and compares them with the files at 200 K, 298.15 K, just below 1000 K, at 1000 K and at 3000 K. A file has 2 sets of numbers, which meet at 1000 K. The test compares 2 parts of the enthalpy. The first is the heat that warms the gas from 298.15 K to each of the other temperatures. The second is the heat that forms the atom at 298.15 K; for an excited atom it is the enthalpy above that of the normal atom.

A second test checks the result in a reaction, N($^2$D) + M → N + M, where M is any collision partner. The forward and the reverse rate must balance when the ratio of the number densities $n$ of N($^2$D) and the normal atom N($^4$S) is

$$\frac{n(^2\mathrm{D})}{n(^4\mathrm{S})} = \frac{10}{4} \exp\left(-\frac{E}{T}\right).$$

Here 10 and 4 are the numbers of quantum states of the 2 atoms, and $T$ is the temperature in K. $E$ = 27,665 K is the mean energy of N($^2$D) above N($^4$S), divided by the Boltzmann constant. A third test runs FastChem with each of its 3 tables that have N($^2$D) and finds the same ratio in its result.

**How we know the right answer.** The energy levels are laboratory data from the Atomic Spectra Database of the National Institute of Standards and Technology (NIST), Kramida et al. (1999)[^cite-kramida1999]. Statistical mechanics gives the entropy and the heat capacity: the entropy of an ideal gas of atoms is the Sackur-Tetrode law, and each level adds its share. The heats of formation of H, C, N, O and S are the key values of CODATA (Cox et al. (1989)[^cite-cox1989]).

**Why it matters.** The networks of PROTEUS make N($^2$D) only in such reverse reactions, for example NH + H → N($^2$D) + H$_2$. The heat data of N($^2$D) therefore set how much of it a run has. With the data of a molecule, each gas with a volume mixing ratio above 10$^{-10}$ changes by at most 1.3 % in 3 PROTEUS atmospheres that are not part of this test. The largest change is in NCO; NH$_3$ and HCN change by less than 1 %.

![Left: entropy of the normal and the excited nitrogen atom against temperature. Right: deviation of the heat capacity, the entropy and the warming of 7 atoms from the values of their energy levels](../assets/validation/chemical_rates_atom_heat_data.svg#only-light){ width="100%" }
![Left: entropy of the normal and the excited nitrogen atom against temperature. Right: deviation of the heat capacity, the entropy and the warming of 7 atoms from the values of their energy levels](../assets/validation/chemical_rates_atom_heat_data_dark.svg#only-dark){ width="100%" }

**How to read the plot.** Left: the horizontal axis is the temperature in K and the vertical axis the entropy at 1 bar in J mol$^{-1}$ K$^{-1}$. Lines come from the energy levels and circles from the files. Right: each row is an atom, and the horizontal axis is its largest relative deviation in units of 10$^{-4}$: circles for the heat capacity, squares for the entropy and crosses ("warming") for the heat that warms the gas from 298.15 to 3000 K. A pass means that the circles on the right lie below 2 (for N($^2$D) below 4) and the squares and crosses below 1. The heats of formation and the enthalpies above the normal atom are checked, but not shown. The left panel is the context: the test itself uses 5 temperatures.

**Known limit.** The file of N($^2$D) has the heat capacity 5/2 $R$ at every temperature, with $R$ the gas constant. It leaves out that the 2 levels of N($^2$D) lie 12.5 K apart, which adds 0.017 % at 298 K and 0.037 % at 200 K. The file of O($^1$D) also holds the level $^1$S, which lies higher. The reaction test ends at 2000 K, because the [data of the normal atom include the excited states](../Explanations/chemical_networks.md#the-excited-nitrogen-atom-n2d) above 1000 K. The case does not test molecules; the [next case](#molecules-have-the-heat-data-of-the-nasa-table) does.

??? info "Test details"
    - Reference: energy levels of the NIST Atomic Spectra Database below 35,000 cm$^{-1}$, with the physical constants of `scipy.constants`; heats of formation of Cox et al. (1989)
    - Tolerance (relative): entropy and warming to 3000 K 1e-4, warming to the other temperatures 5e-4, heat capacity 2e-4 and for N($^2$D) 4e-4; enthalpy above the normal atom 1e-4 for N($^2$D) and 5e-4 for O($^1$D); heat of formation within the uncertainty of the reference, 0.006 to 0.45 kJ mol$^{-1}$; ratio of the rates `rtol=1e-3` at 300, 1000 and 2000 K; ratio in FastChem `rtol=1e-3` at 1500, 2000 and 3000 K
    - Test id: `tests/test_make_chem_funs.py::test_atoms_have_the_heat_data_of_their_energy_levels`, `tests/test_make_chem_funs.py::test_collisions_leave_the_thermal_share_of_excited_nitrogen`, `tests/test_fastchem.py::test_fastchem_gives_the_thermal_share_of_excited_nitrogen`
    - Command: `make` in `fastchem_vulcan/`, then `pytest tests/test_make_chem_funs.py tests/test_fastchem.py -k "heat_data or thermal_share"` (add `--validation-plots` to write the plot pair)
    - Related test: `tests/test_make_chem_funs.py::test_fastchem_has_the_heat_data_of_excited_nitrogen` checks that the 3 FastChem tables with N($^2$D) hold the same numbers

## Molecules have the heat data of the NASA table

**Why this check exists.** VULCAN reads the heat data of each gas from a small text file in `thermo/NASA9/`. Most of these files are copies of a row in a large table. A lost minus sign, the row of another gas or a wrong fit gives no error message, but it changes the reverse rates of the reactions that make or use up the gas.

**What it tests.** The test compares 196 species files with the table `nasa9_2002_E.txt` in the same folder. It compares 2 quantities:

- the entropy $S$ at 298.15 K;
- the Gibbs energy $G$ at 500, 1000, 2000 and 6000 K.

A gas enters an equilibrium constant with the factor $\exp(-G/RT)$, where $R$ is the gas constant and $T$ the temperature in K. This text calls it the Gibbs factor. The limit is a difference of 0.1 in $G/RT$, a change of about 10 % in the Gibbs factor.

Of the 196 files, 26 are outside the limits, because they follow a different source or have a fault. The dictionary `KNOWN_DIFFERENCES` in the test gives the reason for each. For 24 of them the test checks that both sets of numbers in the file repeat the row of the named source. The other 2 have no such row, so the test compares their differences in $G/RT$ with stored values.

A second test checks that the 2 sets of numbers in a file meet at 1000 K. The heat capacity, the entropy and the enthalpy must change by less than 0.5 % from the lower to the upper set. Six files have a larger jump in at least 1 of them, and the test compares all 3 jumps with stored values: `C_graphite`, `H2O_l_s`, `HNO3`, `PN`, `TiH` and `VN`. The sets of graphite and liquid water meet at another temperature.

**How we know the right answer.** The table is the NASA report of McBride et al. (2002)[^cite-mcbride2002]. For NaOH the test also uses the entropy that Gurvich et al. (1996)[^cite-gurvich1996] computed from the shape of the molecule and estimates of its vibration frequencies. Many of the files outside the limits follow the newer collection of Goos et al. (2016)[^cite-goos2016], `new_nasa9.TXT` in the same folder.

**Why it matters.** The networks use the Gibbs energy for every reverse rate. As an example, the row of NaOH in the collection of Goos et al. (2016) has an entropy that is 25.5 J mol$^{-1}$ K$^{-1}$ too high at 298.15 K. Its Gibbs factor at 1000 K is 17 times too large, so equilibrium would give 17 times too much NaOH for each Na atom, with the other gases unchanged. No network in `thermo/` has NaOH. CH$_3$CN is in 4 networks of PROTEUS, and the Gibbs factor of its file at 1000 K is 0.39 times that of the 2002 table.

![Left: entropy of NaOH against temperature, from the species file and from Gurvich et al. Right: Gibbs factor of 9 gases with their files, divided by the value of the NASA table of 2002, at 3 temperatures](../assets/validation/chemical_rates_species_heat_data.svg#only-light){ width="100%" }
![Left: entropy of NaOH against temperature, from the species file and from Gurvich et al. Right: Gibbs factor of 9 gases with their files, divided by the value of the NASA table of 2002, at 3 temperatures](../assets/validation/chemical_rates_species_heat_data_dark.svg#only-dark){ width="100%" }

**How to read the plot.** Left: the entropy of NaOH at 1 bar in J mol$^{-1}$ K$^{-1}$ against the temperature in K. The line comes from the species file and the circles from the paper. Each circle must agree with the line within 0.02 J mol$^{-1}$ K$^{-1}$, which is too little to see. Right: each row is a gas that is in a network and outside the limits. The horizontal axis is the Gibbs factor with the species file, divided by that with the table. Circles, squares and diamonds are the values at 500, 1000 and 2000 K; the test also checks 6000 K. The band is the limit. A point outside the band passes only if the file matches its recorded source or difference.

**Known limit.** The test records these faults and does not repair them:

- `HNO3.txt` starts with the numbers for 50 to 200 K, and VULCAN uses them up to 1000 K. Compared with the right numbers of its source, `new_nasa9.TXT`, the Gibbs factor is 1.2 times too large at 500 K, 7 times at 700 K and 13,000 times at 900 K. Above 1000 K VULCAN uses the numbers for 200 to 1000 K, and the heat capacity is negative at 3000 K. HNO$_3$ is in 6 networks in `thermo/`, but in none that PROTEUS can select.
- `TiH.txt`, in 1 network, has a jump of 26 % in the entropy at 1000 K.
- `PN.txt` has lost a minus sign, `C2O.txt` has the data of C$_2$N$_2$, and `CO2_p.txt` has an excited state of CO$_2^+$. VULCAN cannot read `C5.txt` and `CH3Cl.txt`. No network has these 5 gases.

Another 99 files have no row in the table, or belong to a liquid or a solid. Only the second test covers them, and a file with the numbers of another gas can pass it.

??? info "Test details"
    - Reference: McBride et al. (2002); for NaOH Gurvich et al. (1996), Table 3-22, at 200, 298.15, 500, 1000, 2000 and 3000 K
    - Tolerance:
        - entropy at 298.15 K: 0.5 J mol$^{-1}$ K$^{-1}$; $G/RT$ at 500, 1000, 2000 and 6000 K: 0.1
        - numbers of a named source: `rtol=1e-6`; stored differences in $G/RT$: `atol=2e-3`
        - entropy of NaOH: 0.02 J mol$^{-1}$ K$^{-1}$, where the paper gives an uncertainty of 1.2 at 298.15 K and the row of Goos et al. (2016) is more than 15 too high
        - jump at 1000 K: 0.5 %; stored jumps: `atol=1e-3`
    - Test id: `tests/test_make_chem_funs.py::test_species_files_agree_with_the_table_of_2002`, `tests/test_make_chem_funs.py::test_two_ranges_of_a_species_file_meet_at_1000_k`
    - Command: `pytest tests/test_make_chem_funs.py -k "table_of_2002 or meet_at"` (add `--validation-plots` to write the plot pair)

## HNCO breaks up at the measured rate

**Why this check exists.** A rate coefficient reaches the network file by hand. A wrong exponent, a wrong unit or a missing product changes the chemistry without an error message.

**What it tests.** Heat breaks isocyanic acid (HNCO) into H and NCO. The test reads the rate of HNCO + M → H + NCO + M from each of the 13 network files that list it, at 7 temperatures from 2120 to 2570 K, and at 500 and 1000 K. It compares it with the published fit at gas densities of $10^{12}$, $10^{18}$ and $10^{22}$ cm$^{-3}$. The rate must be the same at all 3, because the files give this reaction no limit at high density. That is a property of the files, not a measurement. The published coefficient is per mole; the test divides it by the Avogadro constant.

**How we know the right answer.** Wu et al. (1990)[^cite-wu1990] measured the CO and the H atoms that HNCO makes in argon behind shock waves, and derived the rate from them with a kinetic model. They give $k = 10^{17.0} \exp(-56400/T)$ cm$^3$ mol$^{-1}$ s$^{-1}$ for HNCO + Ar → H + NCO + Ar.

**Why it matters.** The reverse of this reaction, H + NCO + M → HNCO + M, is one of the paths that make HNCO. VULCAN computes it from the forward rate.

![Rate coefficient of the break-up of HNCO against temperature, from the network file and from the shock tube fit](../assets/validation/chemical_rates_hnco_dissociation.svg#only-light){ width="80%" }
![Rate coefficient of the break-up of HNCO against temperature, from the network file and from the shock tube fit](../assets/validation/chemical_rates_hnco_dissociation_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K, over the range of the experiment. The vertical axis is the rate coefficient in cm$^3$ s$^{-1}$. The line is the network file and the circles are the published fit, not the single measurements. A pass means that the line runs through the circles.

**Known limit.** The case shows that the file holds the published fit. It does not test the fit below 2120 K, or for a collision partner other than argon; the model uses it there too.

??? info "Test details"
    - Reference: Wu et al. (1990)[^cite-wu1990], abstract, rate constant of reaction 2
    - Tolerance: `rtol=5e-3`, the rounding of the coefficient 1.66e-7 cm$^3$ s$^{-1}$ in the file
    - Test id: `tests/test_make_chem_funs.py::test_a_break_up_follows_the_shock_tube_rate`
    - Command: `pytest tests/test_make_chem_funs.py -k "break_up and HNCO"` (add `--validation-plots` to write the plot pair)

## CH breaks up at the measured rate

**Why this check exists.** The network files list the reaction of C and H atoms to CH, and VULCAN computes the break-up of CH from it. Only the break-up is measured. A wrong number in the file, wrong heat data of C, H or CH, or a limit at high density that does not belong to the reaction makes the break-up too fast or too slow.

**What it tests.** Heat breaks the radical CH into C and H. The test computes the rate of CH + M → C + H + M with each of the 15 network files that list C + H + M → CH + M, at 7 temperatures from 2500 to 3800 K. The rate coefficient must lie within 25 % of the published fit, and within 0.5 % at 3150 K. It must be the same at 3 densities of the gas, $10^{12}$, $10^{18}$ and $10^{22}$ cm$^{-3}$.

**How we know the right answer.** Dean & Hanson (1992)[^cite-dean1992] measured CH and C behind shock waves in argon at 0.5 to 1.3 atm, and fitted the rates of a reaction mechanism to them. For CH + Ar → C + H + Ar they give $k = 1.9 \times 10^{14} \exp(-33700\,\mathrm{K}/T)$ cm$^3$ mol$^{-1}$ s$^{-1}$. The paper gives no limit at high density. CH has 2 atoms and 1 vibration, so it cannot keep the energy of a collision for long. From this we infer that the rate holds at every density; the experiment covers only its own pressures.

**Why it matters.** The fit at 3150 K sets the size of the rate at which C and H join. How this rate changes towards cold gas is a choice, see [the rate of C + H + M](../Explanations/cold_c_h_rate.md).

![Rate coefficient of the break-up of CH against temperature, from the network file and from the shock tube fit](../assets/validation/chemical_rates_ch_dissociation.svg#only-light){ width="80%" }
![Rate coefficient of the break-up of CH against temperature, from the network file and from the shock tube fit](../assets/validation/chemical_rates_ch_dissociation_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K, over the range of the experiment. The vertical axis is the rate coefficient in cm$^3$ s$^{-1}$. The line comes from the network file at $10^{22}$ cm$^{-3}$ and the circles are the published fit, not the single measurements. The band is 25 % around the fit. A pass means that the line stays in the band and meets the circle at 3150 K within 0.5 %. It lies 23 % below the fit at 2500 K and 11 % above it at 3800 K.

**Known limits.**

- The 25 % are the agreement that the authors reach with their CH and C, with the whole mechanism. They give no uncertainty for this single rate.
- No experiment tests the rate below 2500 K, or for a collision partner other than argon; the model uses it there too.
- This check does not show that C + H + M falls as $1/T$. A rate that falls as $1/T^2$, with the same value at 3150 K, passes too: it stays within 8.2 % of the fit. The [next section](#c-and-h-join-more-slowly-than-they-collide) tests the $1/T$ in the files.

??? info "Test details"
    - Reference: Dean & Hanson (1992)[^cite-dean1992], abstract and Table I, reaction 7
    - Tolerance: `rtol=0.25` from 2500 to 3800 K, `rtol=5e-3` at 3150 K; the 3 densities agree to `rtol=1e-12`
    - Test id: `tests/test_make_chem_funs.py::test_a_break_up_follows_the_shock_tube_rate`
    - Command: `pytest tests/test_make_chem_funs.py -k "break_up and not HNCO"` (add `--validation-plots` to write the plot pair)

## C and H join more slowly than they collide

**Why this check exists.** VULCAN computes the reverse of each reaction in its list. A fit of a break-up in hot gas can have a barrier below the energy of the bond. The reverse rate then grows without limit in cold gas, and 2 atoms react faster than they can meet.

**What it tests.** The test takes the rate of C + H + M → CH + M from each of the 15 network files that list it, at 25 temperatures from 100 to 4000 K and at 1 bar, 1 mbar and 0.1 microbar. The rate coefficient times the density of the gas, $k\,[M]$, is the rate coefficient of C and H as 2 bodies. It must stay below $2 \times 10^{-9}$ cm$^3$ s$^{-1}$. The test also checks the form of the rate: it must fall as $1/T$ and equal the reverse of the shock tube fit at 3150 K within 0.5 %. The second part is a check of the number in the file, since we chose this number to fit there.

**How we know the right answer.** 2 atoms cannot react faster than they collide. Agúndez (2025)[^cite-agundez2025], Sect. 2.1.1, sets a limit of $2 \times 10^{-9}$ cm$^3$ s$^{-1}$ for reactions of 2 bodies. We compare $k\,[M]$ with it, because at a given density $k\,[M]$ is a rate coefficient for 2 atoms. For reactions of 3 bodies the same section gives $\log_{10} k \le -29.5 + 2.15\,N_\mathrm{C}$, an empirical bound with $k$ in cm$^6$ s$^{-1}$ and $N_\mathrm{C}$ the number of carbon atoms. For 1 carbon atom this is $4.5 \times 10^{-28}$ cm$^6$ s$^{-1}$, about 3000 times the rate of the files at 100 K. Both are upper limits and not the rate itself: we know of no measurement of C + H + M in cold gas.

**Why it matters.** With the reverse of the shock tube fit, nearly all carbon atoms between 0.01 mbar and 0.1 microbar in a cold atmosphere join with H. With the rate of the files they react with H$_2$S and COS and make CS instead: in one atmosphere this gives 18 times more CS at 1 microbar and 180 K, see [what the rate changes](../Explanations/cold_c_h_rate.md#what-the-rate-changes).

![Rate coefficient of C + H + M times the density of the gas at 1 bar against temperature, from the network file and from the reverse of the shock tube fit, with the limit of collisions](../assets/validation/chemical_rates_ch_formation.svg#only-light){ width="80%" }
![Rate coefficient of C + H + M times the density of the gas at 1 bar against temperature, from the network file and from the reverse of the shock tube fit, with the limit of collisions](../assets/validation/chemical_rates_ch_formation_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K. The vertical axis is $k\,[M]$ at 1 bar in cm$^3$ s$^{-1}$. The solid line comes from the network file, and the dotted line is the limit. A pass means that the solid line stays below the dotted one. The dashed line is the reverse of the shock tube fit: it crosses the limit at about 530 K. The test also computes the reverse of the fit near 216 K at all 3 pressures and checks that it lies above the limit, so it would find such a rate.

**Known limit.** The rate in cold gas is an estimate. The check excludes an impossible rate, and it does not show that the $1/T$ is right. The heat data start at 200 K, so the dashed line extends them below that. The rate of the files does not need them there, because the files list this direction.

??? info "Test details"
    - Reference: bimolecular limit of Agúndez (2025)[^cite-agundez2025], Sect. 2.1.1, and the fit of Dean & Hanson (1992)[^cite-dean1992], Table I, reaction 7, at 3150 K
    - Tolerance: $k\,[M]$ above 0 and below the limit at each temperature and pressure; `rtol=5e-3` for the $1/T$ through the reverse of the fit at 3150 K
    - Test id: `tests/test_make_chem_funs.py::test_c_and_h_join_more_slowly_than_they_collide`
    - Command: `pytest tests/test_make_chem_funs.py -k join_more_slowly` (add `--validation-plots` to write the plot pair)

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

**Why it matters.** With a constant rate coefficient for CN + CO$_2$, the atmospheres with surface temperatures of 1987 K and 1424 K have less HCN and more NH$_3$ than with the rate in the file. The Earth runs also give less HCN. Both Venus runs with the constant end with a higher peak HCN abundance at 1 bar, where the reverse reaction CO + NCO → CN + CO$_2$ supplies almost all the CN, and CN + H$_2$O → HCN + OH makes most of the HCN. The page [How 3 rates change an atmosphere](../Explanations/rate_effects.md) gives the size of the effect.

![Rate coefficient of CN + CO2 against temperature: network file, shock tube fit, upper limits and flame value](../assets/validation/chemical_rates_cn_co2.svg#only-light){ width="80%" }
![Rate coefficient of CN + CO2 against temperature: network file, shock tube fit, upper limits and flame value](../assets/validation/chemical_rates_cn_co2_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The axes are the temperature in K and the rate coefficient in cm$^3$ s$^{-1}$ (logarithmic). The solid line is the network file. Circles sample the shock tube fit, and triangles are the upper limits. A pass means that the line is within a factor of 2 of the circles and below the triangles. The line is 1.60 to 1.98 times the fit. The dashed line is a flame value from 1830 to 2400 K. The test checks that this value fails both criteria. In the flame temperature range, the measured value is 14 to 148 times the rate in the network file.

**Known limit.** The upper limits only exclude a much faster reaction. They are 4200 times (743 K) and 170 times (1000 K) the rate in the file. Between 1000 and 2517 K the only measurement is the flame value, which disagrees with the calculation. One experiment did report a reaction at 300 K, with $2.3 \times 10^{-14}$ cm$^3$ s$^{-1}$. Wang et al. suggest that impurities such as O$_2$ caused it.

??? info "Test details"
    - Reference: Wang et al. (1991)[^cite-wang1991], Table IV on p. 157
    - Tolerance: ratio to the shock tube fit strictly between 0.5 and 2 at 7 temperatures; below the upper limit at 743 and 1000 K
    - The test also applies the flame value as a constant at all 9 temperatures. It must miss the band at all 7 shock tube temperatures and fail both upper limits.
    - Test id: `tests/test_make_chem_funs.py::test_cn_and_co2_react_at_the_measured_rate`
    - Command: `pytest tests/test_make_chem_funs.py::test_cn_and_co2_react_at_the_measured_rate` (add `--validation-plots` to write the plot pair)
    - Related test in the same file: `test_every_network_lists_the_published_rate` compares 7 rates in every network file with their published formulas. CN + CO$_2$, S + O$_2$ and the 3 channels of C + C$_2$H$_2$ (cyclic C$_3$H + H, linear C$_3$H + H and C$_3$ + H$_2$, Hickson et al. (2016)[^cite-hickson2016]) must agree within 1 %. The channels of HCN + O to NCO + H and CO + NH must agree within 2 %. The 2 `CRAHCNO` files have their own rates and are left out.

## Sulfur atoms burn in O2 at the measured rate

**Why this check exists.** Two reactions with similar names, S + O$_2$ and O + S$_2$, can be mixed up when a rate is copied from a table. Both make SO, so the network still balances and no error appears.

**What it tests.** The test reads the rate coefficient of S + O$_2$ → SO + O from `SNCHO_photo_network_2025.txt`. The file holds a fit to several experiments from 298 to 3460 K, listed in the NIST Chemical Kinetics Database (Allison (2008)[^cite-allison2008]) under Lu et al. (2004)[^cite-lu2004]. The test compares the value with 2 references: one for cold gas, from 252 to 505 K, and one for hot gas, from 980 to 1610 K.

**How we know the right answer.** In cold gas, the panel of Burkholder et al. (2019)[^cite-burkholder2019] at the Jet Propulsion Laboratory (JPL) averages 8 measurements at room temperature. It recommends $1.6 \times 10^{-12} \exp(100\,\mathrm{K}/T)$ cm$^3$ s$^{-1}$. In hot gas, Tsuchiya et al. (1997)[^cite-tsuchiya1997] measured $2.51 \times 10^{-11} \exp(-15.3\,\mathrm{kJ\,mol^{-1}}/(RT))$ cm$^3$ s$^{-1}$, with the gas constant $R$. We take this fit from the NIST database.

**Why it matters.** The reaction turns sulfur atoms into SO, a step on the way to SO$_2$.

![Rate coefficient of S + O2 against temperature: network file, JPL recommendation and shock tube fit](../assets/validation/chemical_rates_s_o2.svg#only-light){ width="80%" }
![Rate coefficient of S + O2 against temperature: network file, JPL recommendation and shock tube fit](../assets/validation/chemical_rates_s_o2_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K. The vertical axis is the rate coefficient in cm$^3$ s$^{-1}$ on a logarithmic scale. The line is the network file. The circles are the JPL recommendation and the squares the fit for hot gas. A pass means that the line stays within 5 % of the squares and within a factor of 1.44 of the circles.

**Known limits.**

- At 298 K the line is 22 % below the JPL recommendation. This is slightly more than the uncertainty of JPL, a factor of 1.2, and less than that factor applied twice (1.44).
- The JPL average includes the data of Lu et al. at room temperature, so the 2 are not fully independent.
- We do not know which hot experiments went into the fit in the file. If the data of Tsuchiya et al. did, the check in hot gas is not independent either.
- Below 298 K the fit is extrapolated.

??? info "Test details"
    - Reference: Burkholder et al. (2019)[^cite-burkholder2019], Table 1 and note I73; Tsuchiya et al. (1997)[^cite-tsuchiya1997], record 1997TSU/KAM57-66 of the NIST database
    - Tolerance: a factor of 1.44 (the JPL uncertainty of 1.2 at 298 K, applied twice) for 7 temperatures from 252 to 505 K; `rtol=0.05` for 7 temperatures from 980 to 1610 K
    - Test id: `tests/test_make_chem_funs.py::test_s_and_o2_react_at_the_measured_rate`
    - Command: `pytest tests/test_make_chem_funs.py::test_s_and_o2_react_at_the_measured_rate` (add `--validation-plots` to write the plot pair)
    - Related test in the same file: `test_every_network_lists_the_published_rate` checks this rate in every network file that lists it, within 1 %. The 2 `CRAHCNO` files have their own rates and are left out.

## The channels of HCN + O add up to the known total

**Why this check exists.** One pair of molecules can react in several ways, called channels. Each channel needs its own line with its own rate. If the main line holds the rate of another channel, the total is wrong, or the wrong channel leads.

**What it tests.** HCN + O makes NCO + H, CO + NH, OH + CN or NO + CH. The test takes all 4 rate coefficients from `SNCHO_photo_network_2025.txt` at 30 temperatures from 450 to 2500 K. The file lists the last 2 channels in the opposite direction, so VULCAN computes them from the Gibbs energies. The sum must agree with the evaluated total rate, NCO + H must be the fastest channel, and every channel must have a rate above 0.

**How we know the right answer.** Baulch et al. (2005)[^cite-baulch2005] review 5 experiments and recommend a total rate coefficient of $2.3 \times 10^{-18}\,T^{2.1} \exp(-3075\,\mathrm{K}/T)$ cm$^3$ s$^{-1}$. They give its reliability as 0.2 in $\log_{10} k$ at 450 K, rising to 0.3 at 2500 K. This is a factor of 1.6 to 2.0. They also state that NCO + H is the main channel at all temperatures.

**Why it matters.** This reaction destroys HCN where oxygen atoms are present. The 2 main channels make different molecules, NCO or NH.

![Rate coefficients of 3 channels of HCN + O and the sum of all channels, divided by the evaluated total rate, against temperature](../assets/validation/chemical_rates_hcn_o.svg#only-light){ width="80%" }
![Rate coefficients of 3 channels of HCN + O and the sum of all channels, divided by the evaluated total rate, against temperature](../assets/validation/chemical_rates_hcn_o_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The axes are the temperature in K and a rate coefficient divided by the evaluated total. The solid line is the sum of the 4 channels; NCO + H is dashed, CO + NH dotted and OH + CN dash-dotted. NO + CH is below 0.02 % of the sum and is not drawn. The shaded band is the reliability that Baulch et al. give. A pass means that the solid line stays inside the band and that NCO + H lies above the other channels. The sum is 0.98 to 1.32 times the evaluated total.

**Known limit.** No experiment measures the share of each channel well. The rates of NCO + H and CO + NH are calculations of Perry & Melius (1985)[^cite-perry1985], and Baulch et al. use the measurements of the same paper. The calculation covers 300 to 2400 K, so the test extrapolates it above 2400 K. OH + CN accounts for at most 6.2 % of the total and NO + CH for less than 0.02 %. The test sets no separate tolerance for either rate. Each must be positive and below the rate for NCO + H, and the sum of all 4 rates must stay inside the shaded band.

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

[^cite-agundez2025]: M. Agúndez, *[The mutual influence of disequilibrium composition and temperature in exoplanet atmospheres](https://doi.org/10.1051/0004-6361/202554732)*, Astronomy & Astrophysics, 699, A306, 2025. [SciX](https://scixplorer.org/abs/2025A%26A...699A.306A/abstract).
[^cite-cox1989]: J. D. Cox, D. D. Wagman, V. A. Medvedev, *CODATA Key Values for Thermodynamics*, Hemisphere Publishing, New York, 1989. Values as listed at <https://www.codata.info/resources/databases/key1.html>.
[^cite-kramida1999]: A. Kramida, Yu. Ralchenko, J. Reader, NIST ASD Team, *[NIST Atomic Spectra Database](https://doi.org/10.18434/T4W30F)*, NIST Standard Reference Database 78, National Institute of Standards and Technology, 1999. Energy levels as listed in December 2026.
[^cite-mcbride2002]: B. J. McBride, M. J. Zehe, S. Gordon, *[NASA Glenn Coefficients for Calculating Thermodynamic Properties of Individual Species](https://ntrs.nasa.gov/citations/20020085330)*, NASA/TP-2002-211556, 2002.
[^cite-gurvich1996]: L. V. Gurvich, G. A. Bergman, L. N. Gorokhov, V. S. Iorish, V. Ya. Leonidov, V. S. Yungman, *[Thermodynamic Properties of Alkali Metal Hydroxides. Part 1. Lithium and Sodium Hydroxides](https://doi.org/10.1063/1.555982)*, Journal of Physical and Chemical Reference Data, 25, 1211-1276, 1996.
[^cite-goos2016]: E. Goos, A. Burcat, B. Ruscic, *Extended Third Millennium Thermodynamic Database of New NASA Polynomials with Active Thermochemical Tables update*, version of 27 September 2016, <http://garfield.chem.elte.hu/Burcat/burcat.html>.
[^cite-dean1992]: A. J. Dean, R. K. Hanson, *[CH and C-atom time histories in dilute hydrocarbon pyrolysis: Measurements and kinetics calculations](https://doi.org/10.1002/kin.550240602)*, International Journal of Chemical Kinetics, 24, 517-532, 1992.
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
