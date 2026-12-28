# Chemical networks

VULCAN reads its chemistry from editable network files, which list forward reactions and their rate coefficients. A wrong entry changes the abundances of the species that the reaction makes or destroys. This page explains which network to pick, where rate coefficients come from and how VULCAN computes reverse rates. The code reverses every thermochemical reaction itself, so that the kinetics recover chemical equilibrium. At runtime it also generates the source term (production minus loss of each species) and the Jacobian (the derivatives of that term) from the network (Section 2.3 of Tsai et al. (2021)[^cite-tsai2021]).

## Network hierarchy

Networks are provided hierarchically (C–H–O, C–H–N–O, C–H–N–O–S), each in a **reduced** and
a **full** version. "Reduced" refers both to oxidation state and to network size: the reduced
version strips out species and mechanisms (e.g. the ozone cycle) that matter only in
oxidizing conditions, and is more efficient for hydrogen-dominated atmospheres. The full
version spans reducing to oxidizing conditions.

The full C–H–N–O–S network contains **96 species**, about **570 forward thermochemical
reactions**, and **69 photodissociation branches**. Hydrocarbons are truncated at two
carbons, except for a few higher-order species retained as sinks or haze precursors.

The active network is selected with [`config.network`](../Reference/config.md#chemistry-network) (default
`thermo/CHO_photo_network.txt`) and `config.atom_list`. The reaction files live under
`thermo/` in the repository.

4 files in `thermo/` do not run as supplied, because VULCAN lacks data for some of their species: `SNCHO_photo_network_C3.txt` (C$_3$, C$_3$H and C$_4$), `SNCHO_DMS_photo_network_Tsai2024.txt` (4 organic sulfur gases), `PHO_full_photo_network.txt` (22 phosphorus species) and `CRAHCNO_network_old.txt` (3 hydrocarbons and nitriles). The run stops before it starts to integrate.

## The two sulfur networks of PROTEUS

Which sulfur network should a run use? `SNCHO_photo_network_2025.txt` is the default of PROTEUS. `SNCHO_photo_network.txt` is the older file, for repeats of earlier runs.

The 2025 file is a network of S.-M. Tsai, published in the original [VULCAN repository](https://github.com/exoclime/VULCAN) (state of 9 September 2026, commit `a68d715`) under the GPL-3.0 licence. This repository uses a modified copy. It differs in 5 reactions. 2 of them are [N + CS](#the-rate-of-n-cs-is-an-estimate) and [C + H + M](cold_c_h_rate.md), where M is a collision partner, any other molecule of the gas. The other 3 are CN + CO$_2$, S + O$_2$ and HCN + O → NCO + H, see [Three rates that need care](#three-rates-that-need-care). The network has no paper of its own. Yang et al. (2026)[^cite-yang2026] tested it on the CS$_2$ of a gas giant. Cite the file, "S.-M. Tsai, SNCHO_photo_network_2025.txt, 2025", together with Tsai et al. (2021).

Counting reactions in the direction listed, 27 occur only in the modified 2025 file. These include the reactions of thioformaldehyde (H$_2$CS). It treats 2 isomers of C$_3$H$_4$ separately, propyne (CH$_3$CCH) and allene (CH$_2$CCH$_2$). The 7 reactions below occur only in the older file in the direction shown.

| Reaction in the older file | In the 2025 file |
|---|---|
| CS$_2$ + H → SH + CS | replaced by SH + CS → CS$_2$ + H; the reverse, which VULCAN computes, destroys CS$_2$ faster |
| S + CN → N + CS | [N + CS → S + CN](#the-rate-of-n-cs-is-an-estimate) with an estimated barrier |
| CH$_3$ + C$_2$H$_2$ → C$_3$H$_4$ + H | replaced: the same reaction gives allene, and the reverse of CH$_3$CCH + H → C$_2$H$_2$ + CH$_3$ gives propyne |
| C$_3$H$_3$ + H + M → C$_3$H$_4$ + M | replaced, for each isomer |
| CH$_2$ + C$_2$H$_2$ + M → C$_3$H$_4$ + M | replaced, gives propyne |
| NH$_3$ + CH → NH$_2$ + CH$_2$ | removed: at 20 to 320 K, 96 % of CH + NH$_3$ gives H$_2$CNH + H in the calculations of Blitz et al. (2012)[^cite-blitz2012]. The file does not list that reaction either |
| C$_3$H$_4$ + SH → C$_3$H$_3$ + H$_2$S | missing for both isomers |

### How H2CS changes CS and CS2

In hot, deep gas the H$_2$CS reactions keep CS and CS$_2$ close to equilibrium with CH$_4$ and H$_2$S. Where CO turns into CH$_4$ too slowly, CH$_4$ falls below its equilibrium with CO, and the 2025 file then gives less CS and CS$_2$ than the older one. We compared the 2 files in a PROTEUS atmosphere rich in CO and H$_2$, with a surface at 1987 K and 105 bar.

- At 1 bar, the 2025 file gives 4.3 times less CS$_2$. In a test with another rate of C + H + M it gave about 6 times less. When we then suppressed the thermal reactions of H$_2$CS, the result differed from the older file by only 0.1 %.
- At 1 microbar it is the other way round: the 2025 file gives 2.3 times as much CS$_2$. How much of this H$_2$CS causes is not tested with the present rate.

### Limits of the 2025 file

- **C$_3$H$_4$ and SH.** The last row of the table is a real reaction (Zeng et al. (2016)[^cite-zeng2016]). Without it, SH does not destroy propyne and allene. How much this changes their amounts is not tested.
- **Source of the CS$_2$ rate.** The file names "KIDA/Alzueta+19" for SH + CS → CS$_2$ + H. Alzueta et al. (2019)[^cite-alzueta2019] form CS$_2$ from HCS with S or S$_2$ and do not give this rate. At 1170 to 1810 K, the rate coefficient for the opposite reaction is about half the value measured in a shock tube. See [the validation case](../Validation/chemical_rates.md#cs2-is-lost-to-hydrogen-within-a-factor-of-2-of-the-measured-rate).
- **2 estimated rates.** We know of no measurement of N + CS → S + CN, and of none of C + H + M → CH + M. See [The rate of N + CS is an estimate](#the-rate-of-n-cs-is-an-estimate) and [The rate of C + H + M is an estimate](#the-rate-of-c-h-m-is-an-estimate).
- **Start from equilibrium.** FastChem has no data for H$_2$CS, so a run with `ini_mix = 'eq'` starts without it. The log names each species that FastChem lacks.
- **Water.** The file lets H$_2$O condense. This acts only with `use_condense`, see [Condensation and rainout](condensation.md).

### The rate of N + CS is an estimate

A nitrogen atom can take the carbon from CS: N + CS → S + CN. We know of no measurement of this reaction. The modified 2025 file uses the rate coefficient from UMIST (Millar et al. (2024)[^cite-millar2024], reaction 7456, given for 38 to 300 K).

$$k = 3.80 \times 10^{-11} \left(\frac{T}{300\,\mathrm{K}}\right)^{0.5} \exp\left(-\frac{1160\,\mathrm{K}}{T}\right)\ \mathrm{cm^3\,s^{-1}}$$

The file writes it as $2.19 \times 10^{-12}\,T^{0.5} \exp(-1160\,\mathrm{K}/T)$ cm$^3$ s$^{-1}$. The rate comes from a report that estimates rates with general rules (Benson et al. (1975)[^cite-benson1975]), by way of the tables of Westley (1980)[^cite-westley1980] and Mitchell (1984)[^cite-mitchell1984].

**The barrier is uncertain.** The report assigns CS a heat of formation of 55.0 ± 5.0 kcal mol$^{-1}$ (230 ± 21 kJ mol$^{-1}$). Its data give an endothermic reaction with $\Delta H/\mathcal{R} \simeq 1160$ K. With the present heats of formation of the 4 species (Ruscic & Bross (2024)[^cite-ruscic2024]), where CS has 282.2 ± 0.7 kJ mol$^{-1}$, the reaction releases 35.5 kJ mol$^{-1}$. These data give no thermochemical basis for the 1160 K barrier. They do not rule out a kinetic barrier. For a reaction that releases heat, the rule of Benson et al. gives $1.05 \times 10^{-12}\,T^{0.5}$ cm$^3$ s$^{-1}$. This rate has no barrier. It is about 160 times as fast as the rate in the file at 200 K and 23 times as fast at 300 K. We inferred this rate and did not use it in the runs below.

### Why the direction of N + CS matters

The unmodified `SNCHO_photo_network_2025.txt` in [exoclime/VULCAN](https://github.com/exoclime/VULCAN/blob/a68d715/thermo/SNCHO_photo_network_2025.txt) lists the reaction the other way, S + CN → N + CS, without a barrier, although this direction absorbs heat. VULCAN computes the opposite direction from the equilibrium constant and gets 0.06 cm$^3$ s$^{-1}$ for N + CS at 200 K, the lower limit of the NASA fits. Collisions allow about 10$^{-10}$ cm$^3$ s$^{-1}$. Below 200 K VULCAN issues a warning and extrapolates the Gibbs energies, so the rate coefficient can exceed 0.06 cm$^3$ s$^{-1}$. The time step can then stay near 0.01 s for thousands of steps, as it did in 1 of 2 runs of a cold column rich in CO$_2$. In the log, `Elapsed time` hardly grows.

The modified file keeps S + CN → N + CS as a comment. These 6 files in `thermo/` still use that direction without a barrier.

- `SNCHO_photo_network.txt`
- `SNCHO_full_photo_network.txt`
- `SNCHO_photo_network_2024.txt`
- `SNCHO_photo_network_C3.txt`
- `TiSNCHO_photo_network.txt`
- `Test_networks/SNCHO_venus_photo_network.txt`

### What the rate of N + CS changes

We compared 3 rates in 2 CO$_2$-rich PROTEUS atmospheres.

- (a) the rate in the modified 2025 file,
- (b) the same prefactor without the barrier, $2.19 \times 10^{-12}\,T^{0.5}$ cm$^3$ s$^{-1}$,
- (c) S + CN → N + CS from the unmodified 2025 file.

With the original line, (c), nearly all CS in the upper atmosphere is lost. The table gives its mixing ratio in 2 layers:

| Surface | Layer | (a) | (b) | (c) |
|---|---|---|---|---|
| 1688 K, 105 bar | 1.22 microbar, 180 K | 5.55 × 10$^{-10}$ | 5.55 × 10$^{-10}$ | 2.72 × 10$^{-17}$ |
| 894 K, 2.2 bar | 0.38 mbar, 200 K | 1.64 × 10$^{-11}$ | 1.81 × 10$^{-11}$ | 6.63 × 10$^{-14}$ |

**Surface at 1688 K.** We ran each rate once, and all 3 runs met the steady state criterion. Without the barrier, no gas above a mixing ratio of 10$^{-10}$ changes by more than 0.32 %. The original line also lowers CS$_2$ by up to 85 % and raises CN from 1.9 × 10$^{-13}$ to 3.1 × 10$^{-9}$ at 0.015 microbar.

**Surface at 894 K.** We ran (a) and (b) 3 times each, from initial densities that differ by up to 10$^{-12}$ of their values, and (c) once. The 3 runs of each rate agree within 0.1 % in CS. All 7 runs stopped at the time limit of 10$^8$ s and are not steady (next section). They end with much S$_4$ in different layers, at 0.59 mbar with (a) and at 0.74 mbar with (b) and (c). So we cannot assign the 10 % between (a) and (b) to the barrier.

### Gases without a steady value

The atmosphere with the surface at 894 K does not reach a steady state. Between 0.9 and 0.5 mbar, S$_4$ jumps from a low to a high value and back. S, S$_2$ and COS change with it, each by more than a factor of 3 between 0.9 and 0.7 mbar. The likely cause is the chemistry: S$_2$ + S$_2$ + M → S$_4$ + M, S$_4$ + S → S$_2$ + S$_3$ and S$_3$ + S → 2 S$_2$ turn 2 S atoms into 1 more S$_2$, so S$_2$ speeds up its own formation.

In our runs S$_4$ ends high, after the time steps have grown to more than 9 × 10$^6$ s. We started 1 run with rate (a) again from its last state with a small first step, once with steps of at most 1000 s (`dt_max = 1e3`) and once without a limit. S$_4$ fell within about 10$^4$ s both times. It jumped again after 3.5 × 10$^6$ s with the limit and after 3.7 × 10$^6$ s without it. So we infer that the very long steps hold a state that is not stable.

**The last output is not enough.** In a test with another rate of C + H + M, the gases went through repeated cycles, SH and SO too. 3 runs, from initial densities that differ by 10$^{-12}$ of their values, stopped at different points of the cycle. At 0.74 mbar they ended a factor of 3.8 apart in COS, 3.4 in S and 69 in S$_4$. So do not take the last output as the answer for these gases.

**How to take a time mean.** With that other rate, 46 layers and `dt_max = 1e3` s, the period between successive rises in the peak S$_4$ mixing ratio was about $1.4 \times 10^6$ s. Larger time steps gave longer periods. With the present rate, S$_4$ stayed low for 3.5 × 10$^6$ s in the run above with `dt_max = 1e3` s, so expect cycles at least that long.

1. Set `dt_max = 1e3` s. The default `count_max = 30000` then allows at most about $3 \times 10^7$ s. For a run to $10^8$ s, set `trun_min = runtime = 1e8` s and try `count_max = 200000`. Check the final time. Shorter steps can exhaust this allowance.
2. Set `save_evolution = True` and `save_evo_frq = 1`. The pickle output stores the times `t_time` and number densities `y_time`.
3. Take at least 3 complete cycles after the initial transient. For each interval, multiply the mean of the 2 endpoint mixing ratios by the time interval. Sum these products and divide by the total time of the cycles.

**Known limits.** We tested 1 atmosphere. In a test with another rate of C + H + M, the jumps stopped when S$_2$ + S$_2$ + M used both pressure limits of Zahnle et al. (2016)[^cite-zahnle2016], reaction R5. At 200 K their low-pressure rate coefficient is about 1/16 of the value in the network and their high-pressure coefficient is 1/10.

### The rate of C + H + M is an estimate

We know of no measurement of C + H + M → CH + M. The number in the 15 network files with this reaction comes from the measured break-up of CH in hot gas. In cold gas it gives other amounts of CS and CS$_2$ than the reverse of the measured break-up, see [the rate of C + H + M in cold gas](cold_c_h_rate.md).

## Limits of the C3 network

Can a run use C$_3$ and C$_3$H from `SNCHO_photo_network_C3.txt`, the only network file with these species? Not yet: 2 of its lines conflict with Hickson et al. (2016)[^cite-hickson2016].

- **C$_3$ + H$_2$ → C$_3$H + H** has a barrier of 1420 K in the file. The reaction energies of Hickson et al. show that the reaction takes up about 92 kJ mol$^{-1}$, equal to 11 000 K, when it makes cyclic C$_3$H. VULCAN then computes about $10^{4}$ cm$^3$ s$^{-1}$ for the reverse reaction at 300 K, where collisions allow about $10^{-10}$.
- **C + C$_2$H$_2$** has 3 channels in the paper, at low temperature and pressure: cyclic C$_3$H + H, linear C$_3$H + H, and C$_3$ + H$_2$. The file has these 3 and also C + C$_2$H$_2$ → C$_3$H$_2$. The total is therefore too high, by a factor of 1.55 at 52 K and 1.85 at 296 K.

The paper gives its rates for 52 to 296 K. In hotter gas they are extrapolated. The file has 1 species C$_3$H, so 2 lines have the same reaction, C + C$_2$H$_2$ → C$_3$H + H, and VULCAN warns of a duplicate at the start.

## Rate coefficients

Forward rate coefficients follow the generalised Arrhenius equation:

$$
k = a\,T^{n}\exp(-E/T), \tag{10}
$$ 

where $k$ is the rate coefficient in cm$^3$s$^{-1}$ for bimolecular reactions and  cm$^6$s$^{-1}$ for termolecular reactions. Three-body reactions additionally carry high-pressure-limit
parameters $(a_\infty, n_\infty, E_\infty)$ and are combined through a Lindemann-type
falloff. Rate data are drawn from the NIST and KIDA databases and the combustion/planetary
literature; some coefficients are only measured over limited temperature ranges, which is a
known source of uncertainty (especially for sulfur).

### Implementation in VULCAN

[`op.ReadRate.read_rate`](../Reference/api/op.md#vulcan.op.ReadRate.read_rate) parses the network file block by block, recognizing the section
headers `# 3-body`, `# 3-body reactions without high-pressure rates`, `# special`,
`# condensation`, `# radiative`, `# photo`, and `# ionisation`. For each reaction it stores
$a, n, E$ (and $a_\infty, n_\infty, E_\infty$ for three-body reactions) and builds a callable
`k_fun[i]`. The three-body rate is assembled as
`k = k0 / (1 + k0·M / k_inf)` with $M$ the third-body number density ($M = p/k_B T$).

### Reactions without a high-density limit

Which reactions with a collision partner M have a rate that keeps growing with the density of the gas? Those whose line in the network file gives no limit at high density. VULCAN then uses $k_0$ at every density. A line gives no limit in 1 of 2 ways:

- it has `inf 0 0` in the 3 columns of $a_\infty$, $n_\infty$ and $E_\infty$, as C + H + M → CH + M has: all 3 numbers are needed,
- it stands below the header `# 3-body reactions without high-pressure rates`.

**Example.** The [rate of C + H + M](#the-rate-of-c-h-m-is-an-estimate) and its reverse, the break-up of CH, have no limit at high density. The shock tube experiments of Dean & Hanson (1992)[^cite-dean1992] on the break-up give none. CH has only 1 vibration and cannot keep the energy of a collision for long, so we take both rates for every density.

**Known limits.**

- 13 files list N$_2$H$_2$ + M → N$_2$H + H + M. In 9 of them its high-pressure columns hold a fit for N$_2$ at 10 atm (Dean & Bozzelli (2000)[^cite-dean2000], Table 2.19(d)), which is no limit at high density. The source gives none. With these columns the reaction is 2×10$^{14}$ times slower than $k_0$ at 1000 K and 1 bar. The other 4 files give the reaction no limit: `NCHO_full_photo_network.txt`, `NCHO_photo_network_lowT.txt`, `NCHO_photo_oxidising_network.txt` and `SNCHO_full_photo_network.txt`.
- N + N + M → N$_2$ + M and S + S + M → S$_2$ + M also join 2 atoms, but the file gives them a limit. At 1000 K and 1 bar it slows them by factors of 34 and 1.5. We did not check the sources of these 2 limits.

**Where this is checked.** [CH breaks up at the measured rate](../Validation/chemical_rates.md#ch-breaks-up-at-the-measured-rate).

### Reactions with their own formula

1 reaction has a **formula in the code**: the methanol-forming reaction
`OH + CH3 + M -> CH3OH + M` uses the Jasper et al. (2007)[^cite-jasper2007] rate coefficients because of its thorough treatment of the reaction. This holds for each network file that lists the reaction below `# special`. The 2 `CRAHCNO` files list it with the 3-body reactions, and VULCAN then uses the numbers in the file. The rate coefficient of `CH3OH + H -> CH3 + H2O` needs no such formula: the network files hold the values of Moses et al. (2011)[^cite-moses2011].

### Three rates that need care

Where do the rates of CN + CO$_2$, S + O$_2$ and HCN + O come from, and which gases depend on them? In 2 PROTEUS atmospheres the first rate gives more HCN and less NH$_3$. The other 2 change no main gas by more than 0.13 %, the numerical error of our runs.

Each rate is easy to get wrong:

- **CN + CO$_2$.** A value measured in a flame hides the energy barrier.
- **S + O$_2$.** Tables list it next to O + S$_2$, a different reaction that is easy to take for it.
- **HCN + O.** HCN and O react in several ways, called channels, so a line can take the rate of another channel. The table gives the channel to NCO + H.

All files in `thermo/` that list these reactions use the rates below, except the 2 `CRAHCNO` files, which have their own. $T$ is the temperature in K.

| Reaction | Rate coefficient [cm$^3$ s$^{-1}$] | Range [K] | Source |
|---|---|---|---|
| CN + CO$_2$ → CO + NCO | $6.07\times10^{-18}\,T^{2.16}\exp(-13530/T)$ | 300 to 3500 | calculation of Wang et al. (1991)[^cite-wang1991] |
| S + O$_2$ → SO + O | $9.02\times10^{-19}\,T^{2.11}\exp(730/T)$ | 298 to 3460 | fit listed under Lu et al. (2004)[^cite-lu2004] in the NIST Chemical Kinetics Database (Allison (2008)[^cite-allison2008]) |
| HCN + O → NCO + H | $3.30\times10^{-16}\,T^{1.47}\exp(-3770/T)$ | 300 to 2400 | calculation of Perry & Melius (1985)[^cite-perry1985] |

Outside its range VULCAN uses the same formula, without a limit.

**Effect of the CN + CO$_2$ rate.** A flame experiment, listed by Wang et al. (1991)[^cite-wang1991], gave a constant $6.14\times10^{-12}$ cm$^3$ s$^{-1}$, 65 times the rate above at 2000 K. We compared runs with this constant and with the rate above in 2 PROTEUS atmospheres, with the 2025 network. The table gives the largest relative change of the mixing ratio, from the constant to the rate above, in any layer where the gas exceeds 1 ppm in either run.

| Surface of the atmosphere | HCN rises by | NH$_3$ falls by |
|---|---|---|
| 1987 K, 105 bar | 31 % | 12 % |
| 1424 K, 281 bar | 25 % | 11 % |

In these runs the ratios of O, C, N and S atoms to H atoms in the column stay within 0.4 % of their start. A repeat at 1424 K with the rate above ran 2,500 times longer in model time, and these ratios drifted by up to 1.5 %. It gives 26 % and 10 %, so read the table to about 1 percentage point.

The change starts between 980 and 1450 K, and mixing carries it up. In the same 2 atmospheres, the rate of S + O$_2$ or of HCN + O changes no main gas above 1 ppm by more than 0.13 %. This is the size of the numerical error, so the runs show no effect. The main gases here are H$_2$, H$_2$O, CO, CO$_2$, CH$_4$, N$_2$, NH$_3$, HCN, H$_2$S, SO$_2$ and COS. We did not test an atmosphere rich in oxygen atoms or sulfur atoms.

**All 3 rates with the surface at 1688 K.** In a third PROTEUS atmosphere, 1688 K and 105 bar at the surface, we changed the 3 rates together. We ran the old and the new rates 5 times each, with start values that differ by up to 10$^{-12}$ of themselves. Such runs of one set end up to 10 % apart. No gas above 1 ppm changes by more than the runs of one set differ. 2 trace gases do:

- HCN rises by up to 46 %, to 1.1 × 10$^{-7}$.
- O$_2$ rises from 4.3 × 10$^{-11}$ to 1.4 × 10$^{-10}$ near 6 microbar. There S + O$_2$ uses almost all the O$_2$, and at 180 K its rate is now 4.6 times smaller.

**The same rate on Earth.** We ran the Earth example with `NCHO_earth_photo_network.txt`, at 187 to 300 K, with a constant $2.31\times10^{-14}$ cm$^3$ s$^{-1}$ for CN + CO$_2$ and with the rate above. There the rate above is more than 10$^{17}$ times smaller than the constant. This changes 2 trace gases:

- NCO falls by more than 170 times near 5 microbar, to a mixing ratio of 5 × 10$^{-13}$.
- HCN rises by up to 20 %, near 14 microbar, to 4.5 × 10$^{-11}$.

For the gases above 1 ppm the runs show no effect. CO and CO$_2$ differ by up to 13 %, but 2 runs with the same CN + CO$_2$ rate, which differ only in the data of N($^2$D), are up to 18 % apart. With the constant, this reaction needs more than 10$^{12}$ s to change CO or CO$_2$, longer than the runs last.

**The same rates on Venus.** We ran a dry CO$_2$ column with `Test_networks/SNCHO_venus_photo_network.txt` and the temperatures of `atm/venus.txt`, from 1 bar to 27 microbar, at 161 to 341 K. The gas starts with 3.5 % N$_2$, 45 ppm CO, 1 ppm SO$_2$ and 1 ppm H$_2$O, and $K_{zz}$ is 10$^5$ cm$^2$ s$^{-1}$. VULCAN cannot read this file without a line `# reverse stops` before the photolysis list, so we added it. In all these runs we left out SO + M and the reverse of C$_2$H$_2$ + S and of S + CN, because at 161 K the reverse rates of these 3 are far faster than molecules collide. The old file had the same constant for CN + CO$_2$ as on Earth, and $2.19\times10^{-11}\exp(-84/T)$ cm$^3$ s$^{-1}$ for S + O$_2$. We made 2 pairs of runs, old file against new file, with different step tolerances. In both pairs 2 gases almost vanish:

- NCO falls from up to 5 × 10$^{-4}$ to at most 2 × 10$^{-15}$.
- HCN falls from up to 1.4 × 10$^{-6}$ to at most 3 × 10$^{-11}$.

With the constant, CN + CO$_2$ and its reverse make and use almost all the NCO near 1 bar. With the rate above they do almost nothing there. For the other gases above 1 ppm the runs show no effect of the rates: the runs of a pair end at different model times, and the 2 pairs disagree on the size of the change.

**Where this is checked.** [CN + CO$_2$](../Validation/chemical_rates.md#cn-and-co2-react-as-slowly-as-measured), [S + O$_2$](../Validation/chemical_rates.md#sulfur-atoms-burn-in-o2-at-the-measured-rate) and [HCN + O](../Validation/chemical_rates.md#the-channels-of-hcn-o-add-up-to-the-known-total).

## Reversing reactions

VULCAN derives the equilibrium constant for each reversible thermochemical reaction from the
NASA polynomials. The ratio of the forward and reverse rate coefficients is


$$\frac{k_\text{f}}{k_\text{r}} = K_\mathrm{eq} \left(\frac{k_\text{B} T}{P_0}\right)^{\Delta\mu} \tag{11}$$

Here $\Delta\mu$ is the sum of the stoichiometric coefficients of the reactants minus that of the products. For example, S$_2$ + S$_2$ + M → S$_4$ + M has $\Delta\mu = 3 - 2 = 1$. The factor $k_\text{B}T/P_0$ is a volume per molecule at the standard pressure $P_0 = 1$ bar. The standard Gibbs free energy of reaction gives the dimensionless equilibrium constant

$$K_\mathrm{eq} = \exp\!\left(-\frac{\Delta G^0}{\mathcal{R}T}\right) = \exp\!\left(-\frac{\Delta H^0 - T\Delta s^0}{\mathcal{R}T}\right) \tag{12}$$

with $\Delta G^0 = \Delta G[\text{products}] - \Delta G[\text{reactants}]$, so the reverse rate coefficient is

$$k_\text{r} = \frac{k_\text{f}}{\exp\!\left[-(\Delta H^0 - T\Delta s^0)/\mathcal{R}T\right]} \left(\frac{k_\text{B} T}{P_0}\right)^{-\Delta\mu} \tag{13}$$

The standard enthalpy and entropy from the NASA polynomials are

$$\frac{H^0}{\mathcal{R}T} = -a_1 T^{-2} + a_2 \frac{\ln T}{T} + a_3 + \frac{a_4}{2}T + \frac{a_5}{3}T^2 + \frac{a_6}{4}T^3 + \frac{a_7}{5}T^4 + \frac{a_8}{T} \tag{14}$$

### Reverse rates in VULCAN

[`make_chem_funs.make_Gibbs`](../Reference/api/make_chem_funs.md#vulcan.make_chem_funs.make_Gibbs) writes a `Gibbs(i, T)` function into `chem_funs.py` that
returns the full ratio $k_\text{f}/k_\text{r}$ in equation (11), including the volume factor. NASA-9 polynomials are loaded
from `thermo/NASA9/`. [`op.ReadRate.rev_rate`](../Reference/api/op.md#vulcan.op.ReadRate.rev_rate) then sets `k[i] = k[i-1] / Gibbs(i-1, Tco)` for
every reversible reaction up to the `# reverse stops` marker. Reactions in
`config.remove_list` are zeroed by `remove_rate`.

A collision partner M cancels in $K_\mathrm{eq}$, because it is not used up. It must still stand on both sides
of the reaction in the network file: VULCAN multiplies the forward and the reverse rate by the total density
only on the side that lists M.

!!! warning "CH$_2$NH discrepancy"
    There is a significant discrepancy in the newer NASA-9 polynomial for CH$_2$NH
    relative to the NASA-7 fit, which can cause errors of several orders of magnitude; the
    NASA-7 fit is used for that species instead.

**Where this is checked.** [Reactions balance at chemical equilibrium](../Validation/chemical_rates.md#reactions-balance-at-chemical-equilibrium).

### The excited nitrogen atom N(2D)

What are the heat capacity, the entropy and the enthalpy of an excited atom? N($^2$D), `N_2D` in the networks, is a nitrogen atom with 2.38 eV of extra energy. It is a species of its own, with its own file `thermo/NASA9/N_2D.txt`.

An atom does not rotate or vibrate, so only its motion and its energy levels hold heat. The 2 levels of N($^2$D) lie so close together that its heat capacity is 5/2 $R$, with $R$ the gas constant. Its entropy follows from its mass and its 10 quantum states: 160.9 J mol$^{-1}$ K$^{-1}$ at 298 K and 1 bar. Its enthalpy is 230.0 kJ mol$^{-1}$ above that of the normal atom.

FastChem, which computes the equilibrium at the start of a run, has the same numbers in its tables. No other module of PROTEUS has N($^2$D). AGNI, the climate model, has the normal nitrogen atom, and its heat capacity agrees with that of VULCAN within 0.04 % from 300 to 3000 K.

Known limits:

- Above 1000 K the data of the normal atom, `N.txt`, include its excited states, so N($^2$D) counts twice there. The ratio of N($^2$D) to the normal atom at equilibrium is therefore 0.02 % too small at 3000 K and 2.6 % at 6000 K.
- Light that splits N$_2$ gives 2 normal atoms in every network here, N$_2$ → N + N. The networks of PROTEUS make N($^2$D) only in reverse reactions, for example NH + H → N($^2$D) + H$_2$. The N($^2$D) that light makes in a real upper atmosphere is missing.

**Where this is checked.** [Atoms have the heat data of their energy levels](../Validation/chemical_rates.md#atoms-have-the-heat-data-of-their-energy-levels).

## Code generation

Rather than evaluating the network interpretively, VULCAN **writes out Python source** for
the chemistry. [`make_chem_funs.make_chemdf`](../Reference/api/make_chem_funs.md#vulcan.make_chem_funs.make_chemdf) parses the reaction table and emits
`chem_funs.py` containing:

- `chemdf(y, M, k)`: the vectorized production-minus-loss term $P_\text{i} - L_\text{i}$;
- `df(y, M, k)`: the explicit per-reaction expressions used to build the Jacobian;
- `re_dict` / `re_wM_dict`: reactant/product maps (with and without $M$);
- `spec_list`, `ni` (number of species), `nr` (number of reactions).

`make_jac` and `make_neg_jac` use SymPy to differentiate `df` symbolically and write the
analytic Jacobians `symjac` and `neg_symjac`. The driver `make_all` (in `make_chem_funs.py`)
runs this pipeline and then verifies the network with `check_conserv` (element conservation
per reaction) and `check_duplicate` (no repeated reactions).

## Benzene and modular networks

A simplified benzene mechanism is embedded for haze-precursor studies (see
[haze precursors](haze_precursors.md)): benzene forms through propargyl recombination
$\mathrm{C_3H_3 + C_3H_3 \xrightarrow{M} C_6H_6}$ (Frenklach (2002)[^cite-frenklach2002]), with
$\mathrm{C_3H_3}$ produced from $\mathrm{CH_3 + C_2H}$ and supporting species
(C$_3$H$_2$, C$_3$H$_4$, C$_6$H$_5$) added for the hydrogen-abstraction steps.

A user can also build a **modular** network by picking a subset of species. Only reactions
involving the selected species are retained. Unlike Gibbs-minimization equilibrium codes,
care is needed to keep important trace intermediates in the subset.

[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
[^cite-blitz2012]: M. A. Blitz, D. Talbi, P. W. Seakins, I. W. M. Smith, *[Rate Constants and Branching Ratios for the Reaction of CH Radicals with NH3: A Combined Experimental and Theoretical Study](https://doi.org/10.1021/jp209383t)*, The Journal of Physical Chemistry A, 116, 5877-5885, 2012.
[^cite-yang2026]: J. Yang, V. Nagpal, M. Zhang, et al., *[Photochemical Production of CS2 in Temperate-to-Warm Gas Giant Exoplanet Atmospheres](https://arxiv.org/abs/2606.23820)*, arXiv:2606.23820, 2026.
[^cite-zeng2016]: Z. Zeng, M. Altarawneh, I. Oluwoye, P. Glarborg, B. Z. Dlugogorski, *[Inhibition and Promotion of Pyrolysis by Hydrogen Sulfide (H2S) and Sulfanyl Radical (SH)](https://doi.org/10.1021/acs.jpca.6b09357)*, The Journal of Physical Chemistry A, 120, 8941-8948, 2016.
[^cite-alzueta2019]: M. U. Alzueta, R. Pernía, M. Abián, Á. Millera, R. Bilbao, *[CH3SH conversion in a tubular flow reactor. Experiments and kinetic modelling](https://doi.org/10.1016/j.combustflame.2019.01.017)*, Combustion and Flame, 203, 23-30, 2019.
[^cite-millar2024]: T. J. Millar, C. Walsh, M. Van de Sande, A. J. Markwick, *[The UMIST Database for Astrochemistry 2022](https://doi.org/10.1051/0004-6361/202346908)*, Astronomy & Astrophysics, 682, A109, 2024. [SciX](https://scixplorer.org/abs/2024A%26A...682A.109M/abstract).
[^cite-mitchell1984]: G. F. Mitchell, *[Effects of shocks on the sulfur chemistry of a dense interstellar cloud](https://doi.org/10.1086/162723)*, The Astrophysical Journal, 287, 665-670, 1984. [SciX](https://scixplorer.org/abs/1984ApJ...287..665M/abstract).
[^cite-westley1980]: F. Westley, *[Table of Recommended Rate Constants for Chemical Reactions Occurring in Combustion](https://nvlpubs.nist.gov/nistpubs/Legacy/NSRDS/nbsnsrds67.pdf)*, NSRDS-NBS 67, National Bureau of Standards, 1980.
[^cite-benson1975]: S. W. Benson, D. M. Golden, R. W. Lawrence, R. Shaw, R. W. Woolfolk, *[Estimating the Kinetics of Combustion Including Reactions Involving Oxides of Nitrogen and Sulfur](https://nepis.epa.gov/Exe/ZyPURL.cgi?Dockey=20006BK5.TXT)*, EPA-600/2-75-019, U.S. Environmental Protection Agency, 1975.
[^cite-ruscic2024]: B. Ruscic, D. H. Bross, *[Active Thermochemical Tables](https://doi.org/10.17038/CSE/2440256)*, version 1.202, Argonne National Laboratory, 2024.
[^cite-zahnle2016]: K. Zahnle, M. S. Marley, C. V. Morley, J. I. Moses, *[Photolytic Hazes in the Atmosphere of 51 Eri b](https://doi.org/10.3847/0004-637x/824/2/137)*, The Astrophysical Journal, 824, 137, 2016. [SciX](https://scixplorer.org/abs/2016ApJ...824..137Z/abstract).
[^cite-dean1992]: A. J. Dean, R. K. Hanson, *[CH and C-atom time histories in dilute hydrocarbon pyrolysis: Measurements and kinetics calculations](https://doi.org/10.1002/kin.550240602)*, International Journal of Chemical Kinetics, 24, 517-532, 1992.
[^cite-dean2000]: A. M. Dean, J. W. Bozzelli, *[Combustion Chemistry of Nitrogen](https://doi.org/10.1007/978-1-4612-1310-9_2)*, in Gas-Phase Combustion Chemistry, W. C. Gardiner (ed.), Springer, 125-341, 2000.
[^cite-jasper2007]: A. W. Jasper, S. J. Klippenstein, L. B. Harding, B. Ruscic, *[Kinetics of the Reaction of Methyl Radical with Hydroxyl Radical and Methanol Decomposition](https://doi.org/10.1021/jp067585p)*, The Journal of Physical Chemistry A, 111, 3932-3950, 2007. [SciX](https://scixplorer.org/abs/2007JPCA..111.3932J/abstract).
[^cite-moses2011]: J. I. Moses, C. Visscher, J. J. Fortney, A. P. Showman, N. K. Lewis, C. A. Griffith, S. J. Klippenstein, M. Shabram, A. J. Friedson, M. S. Marley, R. S. Freedman, *[Disequilibrium Carbon, Oxygen, and Nitrogen Chemistry in the Atmospheres of HD 189733b and HD 209458b](https://doi.org/10.1088/0004-637x/737/1/15)*, The Astrophysical Journal, 737, 15, 2011. [SciX](https://scixplorer.org/abs/2011ApJ...737...15M/abstract).
[^cite-frenklach2002]: M. Frenklach, *[Reaction mechanism of soot formation in flames](https://doi.org/10.1039/b110045a)*, Physical Chemistry Chemical Physics, 4, 2028-2037, 2002. [SciX](https://scixplorer.org/abs/2002PCCP....4.2028F/abstract).
[^cite-wang1991]: N. S. Wang, D. L. Yang, M. C. Lin, C. F. Melius, *[Kinetics of CN reactions with N2O and CO2](https://doi.org/10.1002/kin.550230206)*, International Journal of Chemical Kinetics, 23, 151-160, 1991.
[^cite-lu2004]: C.-W. Lu, Y.-J. Wu, Y.-P. Lee, R. S. Zhu, M. C. Lin, *[Experimental and theoretical investigations of rate coefficients of the reaction S(3P)+O2 in the temperature range 298-878 K](https://doi.org/10.1063/1.1792611)*, The Journal of Chemical Physics, 121, 8271-8278, 2004.
[^cite-perry1985]: R. A. Perry, C. F. Melius, *[The rate and mechanism of the reaction of HCN with oxygen atoms over the temperature range 540-900 K](https://doi.org/10.1016/S0082-0784%2885%2980553-1)*, Symposium (International) on Combustion, 20, 639-646, 1985.
[^cite-allison2008]: T. Allison, *[NIST Chemical Kinetics Database](https://doi.org/10.18434/T4Z302)*, National Institute of Standards and Technology, 2008.
[^cite-hickson2016]: K. M. Hickson, J.-C. Loison, V. Wakelam, *[Temperature dependent product yields for the spin forbidden singlet channel of the C(3P) + C2H2 reaction](https://doi.org/10.1016/j.cplett.2016.07.004)*, Chemical Physics Letters, 659, 70-75, 2016.
