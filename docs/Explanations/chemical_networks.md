# Chemical networks

VULCAN's chemistry is defined by editable network files listing forward reactions and their
rate coefficients. The code reverses every thermochemical reaction internally so that
chemical equilibrium is recovered kinetically, and it generates the source term and Jacobian
from the network at runtime (Section 2.3 of Tsai et al. (2021)[^cite-tsai2021]).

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

## The two sulfur networks of PROTEUS

Which sulfur network should a run use? `SNCHO_photo_network_2025.txt` is the default of PROTEUS. `SNCHO_photo_network.txt` is the older file, for repeats of earlier runs.

The 2025 file is a network of S.-M. Tsai, published in the original [VULCAN repository](https://github.com/exoclime/VULCAN) (state of 9 September 2026, commit `a68d715`) under the GPL-3.0 licence. The copy here differs in 2 reactions, see [N + CS](#the-rate-of-n-cs-is-an-estimate) and [C + H + M](#the-rate-of-c-h-m-is-an-estimate). The network has no paper of its own. Yang et al. (2026)[^cite-yang2026] tested it on the CS$_2$ of a gas giant. Cite the file, "S.-M. Tsai, SNCHO_photo_network_2025.txt, 2025", together with Tsai et al. (2021).

The 2025 file adds 26 reactions, among them the chemistry of thioformaldehyde (H$_2$CS), and it treats 2 isomers of C$_3$H$_4$ separately, propyne (CH$_3$CCH) and allene (CH$_2$CCH$_2$). 6 reactions stand only in the older file (M is a collision partner, any other molecule of the gas):

| Reaction in the older file | In the 2025 file |
|---|---|
| CS$_2$ + H → SH + CS | replaced by SH + CS → CS$_2$ + H; the reverse, which VULCAN computes, destroys CS$_2$ faster |
| CH$_3$ + C$_2$H$_2$ → C$_3$H$_4$ + H | replaced: the same reaction gives allene, and the reverse of CH$_3$CCH + H → C$_2$H$_2$ + CH$_3$ gives propyne |
| C$_3$H$_3$ + H + M → C$_3$H$_4$ + M | replaced, for each isomer |
| CH$_2$ + C$_2$H$_2$ + M → C$_3$H$_4$ + M | replaced, gives propyne |
| NH$_3$ + CH → NH$_2$ + CH$_2$ | removed: at 20 to 320 K, 96 % of CH + NH$_3$ gives H$_2$CNH + H in the calculations of Blitz et al. (2012)[^cite-blitz2012]. The file does not list that reaction either |
| C$_3$H$_4$ + SH → C$_3$H$_3$ + H$_2$S | missing for both isomers |

### How H2CS changes CS and CS2

In hot, deep gas the H$_2$CS reactions keep CS and CS$_2$ close to equilibrium with CH$_4$ and H$_2$S. Where CO turns into CH$_4$ too slowly, CH$_4$ falls below its equilibrium with CO, and the 2025 file then gives less CS and CS$_2$ than the older one. In a PROTEUS atmosphere rich in CO and H$_2$, with a surface at 1987 K and 105 bar, CS$_2$ at 1 bar is 6 times lower. Without the H$_2$CS reactions the value there differs from that of the older file by 0.1 %. At 1 microbar, CS$_2$ is 4 times higher with the 2025 file.

### Limits of the 2025 file

- **C$_3$H$_4$ and SH.** The last row of the table is a real reaction (Zeng et al. (2016)[^cite-zeng2016]). Without it, SH does not destroy propyne and allene. How much this changes their amounts is not tested.
- **Source of the CS$_2$ rate.** The file names "KIDA/Alzueta+19" for SH + CS → CS$_2$ + H. Alzueta et al. (2019)[^cite-alzueta2019] form CS$_2$ from HCS with S or S$_2$ and do not give this rate. The opposite direction that follows from it is about half of the rate measured in a shock tube, see [the validation case](../Validation/chemical_rates.md#cs2-is-lost-to-hydrogen-within-a-factor-of-2-of-the-measured-rate).
- **2 estimated rates.** We know of no measurement of N + CS → S + CN, and of none of C + H + M → CH + M. See [The rate of N + CS is an estimate](#the-rate-of-n-cs-is-an-estimate) and [The rate of C + H + M is an estimate](#the-rate-of-c-h-m-is-an-estimate).
- **Start from equilibrium.** FastChem has no data for H$_2$CS, so a run with `ini_mix = 'eq'` starts without it. The log names each species that FastChem lacks.
- **Water.** The file lets H$_2$O condense. This acts only with `use_condense`, see [Condensation and rainout](condensation.md).

### The rate of N + CS is an estimate

A nitrogen atom can take the carbon from CS: N + CS → S + CN. We know of no measurement of this reaction. The 2025 file has the rate coefficient of the UMIST database (Millar et al. (2024)[^cite-millar2024], reaction 7456, given for 38 to 300 K):

$$k = 3.80 \times 10^{-11} \left(\frac{T}{300\,\mathrm{K}}\right)^{0.5} \exp\left(-\frac{1160\,\mathrm{K}}{T}\right)\ \mathrm{cm^3\,s^{-1}}$$

The file writes it as $2.19 \times 10^{-12}\,T^{0.5} \exp(-1160\,\mathrm{K}/T)$ cm$^3$ s$^{-1}$. The rate comes from a report that estimates rates with general rules (Benson et al. (1975)[^cite-benson1975]), by way of the tables of Westley (1980)[^cite-westley1980] and Mitchell (1984)[^cite-mitchell1984].

**The barrier is uncertain.** The barrier of 1160 K equals the heat that the reaction absorbs with the heats of formation in that report, where CS has 55.0 ± 5.0 kcal mol$^{-1}$ (230 ± 21 kJ mol$^{-1}$). With the present heats of formation of the 4 species (Ruscic & Bross (2024)[^cite-ruscic2024]), where CS has 282.2 ± 0.7 kJ mol$^{-1}$, the reaction releases 35.5 kJ mol$^{-1}$. For a reaction that releases heat, the rule of the same report gives no barrier and a smaller prefactor: $1.05 \times 10^{-12}\,T^{0.5}$ cm$^3$ s$^{-1}$. This second rate is our inference, and no run used it.

**Why the direction matters.** The original file lists the reaction the other way, S + CN → N + CS, without a barrier, although this direction absorbs heat. VULCAN computes the opposite direction from the equilibrium constant and gets 0.06 cm$^3$ s$^{-1}$ for N + CS at 200 K, the lowest temperature of the Gibbs energies. Collisions allow about 10$^{-10}$ cm$^3$ s$^{-1}$. The time step can then stay near 0.01 s for thousands of steps, as it did in 1 of 2 runs of a cold column rich in CO$_2$. The log shows it: `Elapsed time` hardly grows. The old line stands in the 2025 file as a comment. `SNCHO_photo_network.txt` and 4 other files in `thermo/` still use it.

### What the rate of N + CS changes

We compared 3 rates in 2 atmospheres of PROTEUS that are rich in CO$_2$:

- (a) the rate of the file,
- (b) the same prefactor without the barrier, $2.19 \times 10^{-12}\,T^{0.5}$ cm$^3$ s$^{-1}$,
- (c) the line of the original file.

The first atmosphere has a surface at 1688 K and 105 bar. Every gas above a mixing ratio of 10$^{-12}$ agrees within 0.4 % between the 3 rates, in every layer.

The second atmosphere has a surface at 895 K and 2.2 bar, and is near 200 K at 1 mbar. For (a) and (b) we made 3 runs each. Their start amounts differ by 10$^{-12}$ of their value. The table gives the lowest and the highest mixing ratio of these runs after 10$^8$ s, at 0.92 mbar, the layer nearest to 1 mbar:

| Gas | (a), 3 runs | (b), 3 runs | (c), 1 run |
|---|---|---|---|
| CS | 1.9 to 3.4 × 10$^{-11}$ | 2.0 to 3.9 × 10$^{-11}$ | 2.1 × 10$^{-11}$ |
| CS$_2$ | 6.3 to 7.0 × 10$^{-8}$ | 6.7 to 7.0 × 10$^{-8}$ | 6.5 × 10$^{-8}$ |
| S | 4.8 to 7.8 × 10$^{-7}$ | 4.6 to 7.7 × 10$^{-7}$ | 6.6 × 10$^{-7}$ |
| S$_4$ | 0.7 to 6.4 × 10$^{-11}$ | 0.5 to 5.9 × 10$^{-11}$ | 2.7 × 10$^{-11}$ |
| SO$_2$ | 2.8 to 4.3 × 10$^{-12}$ | 3.1 to 4.3 × 10$^{-12}$ | 3.8 × 10$^{-12}$ |
| COS | 1.0 to 1.9 × 10$^{-6}$ | 0.9 to 1.8 × 10$^{-6}$ | 1.6 × 10$^{-6}$ |
| N | 1.7 to 2.6 × 10$^{-17}$ | 1.7 to 2.9 × 10$^{-17}$ | 4.2 × 10$^{-21}$ |
| CN | 3.9 to 4.1 × 10$^{-24}$ | 4.2 × 10$^{-24}$ | 1.4 × 10$^{-21}$ |

In every gas above 10$^{-12}$ the ranges of (a) and (b) overlap or lie within 2.2 % of each other, in every layer, so these runs cannot tell the 2 rates apart. Rate (c) destroys CS in the layers just above, where N is more abundant: at 0.38 mbar it leaves 3.6 × 10$^{-15}$ of CS, against 1.1 to 1.5 × 10$^{-11}$ with (a) and (b).

### Gases without a steady value

In the second atmosphere, S, S$_2$, S$_3$, S$_4$, SH, SO, COS and CS swing without end between about 4 and 0.3 mbar, from little to much S$_4$ and back. The last values depend on where the run stops: at 0.74 mbar the 3 runs with (a) end a factor of 3.8 apart in COS, 3.4 in S and 69 in S$_4$. The chemistry causes this: S$_2$ makes more S$_2$ through S$_2$ + S$_2$ + M → S$_4$ + M, S$_4$ + S → S$_2$ + S$_3$ and S$_3$ + S → 2 S$_2$. For a usable value, set `dt_max = 1e3` (s) and `save_evolution = True`, and take the mean over at least 3 swings. The swings disappear when S$_2$ + S$_2$ + M is 16 times slower, as in Zahnle et al. (2016)[^cite-zahnle2016] at 200 K. We tested this atmosphere only.

### The rate of C + H + M is an estimate

The 15 files with C + H + M → CH + M use the rate coefficient

$$k = \frac{1.411 \times 10^{-29}}{T}\ \mathrm{cm^6\,s^{-1}},$$

where $T$ is in K and M is any collision partner. There is no barrier. VULCAN uses the equilibrium constant to compute the reverse rate.

**Where the number comes from.** Dean & Hanson (1992)[^cite-dean1992] studied CH break-up in argon at 2500 to 3800 K and 0.5 to 1.3 atm. We divide their prefactor (Table I, reaction 7), $1.9 \times 10^{14}$ cm$^3$ mol$^{-1}$ s$^{-1}$, by the Avogadro constant. The fit is then approximately $3.16 \times 10^{-10} \exp(-33700\,\mathrm{K}/T)$ cm$^3$ s$^{-1}$. The reverse of our estimate agrees within 0.5 % at 3150 K.

**The 1/T is a choice.** In a three-body reaction, M carries away enough energy for CH to remain bound. We assume that slower encounters give M more time to take up energy. The measured rate of H + H + Ar → H$_2$ + Ar falls in a similar way, as $T^{-0.8}$ between 77 and 298 K (Trainor et al. (1973)[^cite-trainor1973], values of the NIST Chemical Kinetics Database).

**Why list the association?** The fitted barrier (33,700 K) lies below the bond energy (40,570 K at 298 K). If we reverse the fit with the equilibrium constant, the association rate grows without limit as the gas cools. At 200 K and 1 bar it reaches 5 cm$^3$ s$^{-1}$ for 2 atoms. Agúndez (2025)[^cite-agundez2025] sets a limit of 2 × 10$^{-9}$ cm$^3$ s$^{-1}$ for reactions of 2 neutral gases, at the upper end of their collision rates.

**Known limits.**

- We know of no measurement in cold gas or with a partner other than argon.
- The rate has no limit at high density. At 100 K it stays below 2 × 10$^{-9}$ cm$^3$ s$^{-1}$ for 2 atoms up to about 200 bar.

**Where this is checked.** [CH breaks up at the measured rate](../Validation/chemical_rates.md#ch-breaks-up-at-the-measured-rate) and [C and H join more slowly than they collide](../Validation/chemical_rates.md#c-and-h-join-more-slowly-than-they-collide).

### What the rate of C + H + M changes

Which gases does this rate change? We compared it with the reverse of the fit in 3 atmospheres of PROTEUS. In the third one, with a surface at 1424 K and 281 bar and 285 K or more in every layer, no gas above a mixing ratio of 10$^{-10}$ changes by more than 0.1 %. The table gives the other 2. Each entry is the mixing ratio with the reverse of the fit → with the rate of the file:

| Atmosphere | Pressure | CS | CS$_2$ | H$_2$CS | H$_2$CO |
|---|---|---|---|---|---|
| surface at 1688 K and 105 bar | 1 mbar, 183 K | 3.0 × 10$^{-17}$ → 2.6 × 10$^{-17}$ | 7.5 × 10$^{-9}$ → 7.7 × 10$^{-9}$ | 6.0 × 10$^{-11}$ → 5.0 × 10$^{-11}$ | 3.9 × 10$^{-9}$ → 3.7 × 10$^{-9}$ |
|  | 0.01 mbar, 180 K | 1.2 × 10$^{-12}$ → 1.9 × 10$^{-12}$ | 7.5 × 10$^{-9}$ → 1.2 × 10$^{-8}$ | 2.2 × 10$^{-10}$ → 4.9 × 10$^{-11}$ | 6.8 × 10$^{-9}$ → 3.4 × 10$^{-9}$ |
|  | 1 microbar, 180 K | 5.0 × 10$^{-11}$ → 9.0 × 10$^{-10}$ | 7.8 × 10$^{-9}$ → 2.3 × 10$^{-8}$ | 7.7 × 10$^{-10}$ → 5.5 × 10$^{-11}$ | 1.7 × 10$^{-8}$ → 3.4 × 10$^{-9}$ |
| surface at 1987 K and 105 bar | 1 mbar, 206 K | 8.7 × 10$^{-14}$ → 9.7 × 10$^{-14}$ | 6.9 × 10$^{-11}$ → 1.3 × 10$^{-10}$ | 2.2 × 10$^{-10}$ in both | 3.7 × 10$^{-8}$ in both |
|  | 0.01 mbar, 236 K | 1.1 × 10$^{-10}$ → 7.1 × 10$^{-10}$ | 1.6 × 10$^{-10}$ → 5.6 × 10$^{-10}$ | 3.2 × 10$^{-9}$ in both | 3.6 × 10$^{-8}$ in both |
|  | 1 microbar, 225 K | 2.7 × 10$^{-10}$ → 3.6 × 10$^{-9}$ | 1.8 × 10$^{-10}$ → 6.5 × 10$^{-10}$ | 5.6 × 10$^{-9}$ in both | 3.7 × 10$^{-8}$ → 3.6 × 10$^{-8}$ |

### Why the CS abundance rises

Near the top, light splits CO into C and O, and mixing carries the carbon atoms down. With the reverse of the fit, nearly all of them join with H on the way. With the rate of the file they react with H$_2$S and COS instead, which makes CS. In the second atmosphere the change reaches further: CS$_2$ rises by 28 % even at 1 bar, and at 1 microbar C$_2$H$_4$ falls from 5.0 × 10$^{-9}$ to 2.1 × 10$^{-9}$. CO, H$_2$O, CO$_2$, CH$_4$, H$_2$, N$_2$ and HCN change by less than 0.01 % where they are above 10$^{-6}$, and NH$_3$, H$_2$S and COS by at most 0.11 %. In the first atmosphere NH$_3$ rises by 0.1003 % at $1.46 \times 10^{-8}$ bar.

**Known limits.**

- We tried 3 other forms in the 2 atmospheres of the table. They give 1.1 × 10$^{-33}$ to 5.8 × 10$^{-31}$ cm$^6$ s$^{-1}$ at 180 K, against 7.8 × 10$^{-32}$ here. No gas above a mixing ratio of 10$^{-10}$ changed by more than 0.0001 %.
- C and H can also join without M and emit light. The UMIST database 2022[^cite-millar2024] gives 10$^{-17}$ cm$^3$ s$^{-1}$ from 10 to 300 K (reaction 8650). At 180 K this reaction is faster than C + H + M below about 3 microbar. The network omits it. We estimated its contribution from the stored abundances in the 2 columns of the table. Between 10 and 300 K, each process accounts for less than 0.01 % of the loss of atomic carbon in each sampled layer.
- All 3 atmospheres contain sulfur. The pathway to CS requires sulfur.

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

- it has `inf` in the column of $a_\infty$, as C + H + M → CH + M has,
- it stands below the header `# 3-body reactions without high-pressure rates`.

**Example.** The [rate of C + H + M](#the-rate-of-c-h-m-is-an-estimate) and its reverse, the break-up of CH, have no limit at high density. The shock tube experiments of Dean & Hanson (1992)[^cite-dean1992] on the break-up give none. CH has only 1 vibration and cannot keep the energy of a collision for long, so we take both rates for every density.

**Known limits.**

- The high-pressure columns of N$_2$H$_2$ + M → N$_2$H + H + M hold a fit for N$_2$ at 10 atm (Dean & Bozzelli (2000)[^cite-dean2000], Table 2.19(d)), which is no limit at high density. The source gives none. With these columns the reaction is 2×10$^{14}$ times slower than $k_0$ at 1000 K and 1 bar.
- N + N + M → N$_2$ + M and S + S + M → S$_2$ + M also join 2 atoms, but the file gives them a limit. At 1000 K and 1 bar it slows them by factors of 34 and 1.5. We did not check the sources of these 2 limits.

**Where this is checked.** [CH breaks up at the measured rate](../Validation/chemical_rates.md#ch-breaks-up-at-the-measured-rate).

### Reactions with their own formula

1 reaction has a **formula in the code**: the methanol-forming reaction
`OH + CH3 + M -> CH3OH + M` uses the Jasper et al. (2007)[^cite-jasper2007] rate coefficients because of its thorough treatment of the reaction. For the reaction `CH3OH + H -> CH3 + H2O` the rate coefficient by Moses et al. (2011)[^cite-moses2011] is used. 

## Reversing reactions

All thermochemical reactions are reversed using the equilibrium constant derived from the
NASA polynomials. The forward/reverse reaction rate coefficients follow the following relation: 


$$\frac{k_\text{f}}{k_\text{r}} = K_\mathrm{eq} \left(\frac{k_\text{B} T}{P_0}\right)^{\Delta\mu} \tag{11}$$

where $K_\mathrm{eq}$ is the dimensional equilibrium constant, expressed via the standard Gibbs free energy as

$$K_\mathrm{eq} = \exp\!\left(-\frac{\Delta G^0}{\mathcal{R}T}\right) = \exp\!\left(-\frac{\Delta H^0 - T\Delta s^0}{\mathcal{R}T}\right) \tag{12}$$

with $\Delta G^0 = \Delta G[\text{products}] - \Delta G[\text{reactants}]$, so the reverse rate coefficient is

$$k_\text{r} = \frac{k_\text{f}}{\exp\!\left[-(\Delta H^0 - T\Delta s^0)/\mathcal{R}T\right]} \left(\frac{k_\text{B} T}{P_0}\right)^{-\Delta\mu} \tag{13}$$

The standard enthalpy and entropy from the NASA polynomials are

$$\frac{H^0}{\mathcal{R}T} = -a_1 T^{-2} + a_2 \frac{\ln T}{T} + a_3 + \frac{a_4}{2}T + \frac{a_5}{3}T^2 + \frac{a_6}{4}T^3 + \frac{a_7}{5}T^4 + \frac{a_8}{T} \tag{14}$$

### Reverse rates in VULCAN

[`make_chem_funs.make_Gibbs`](../Reference/api/make_chem_funs.md#vulcan.make_chem_funs.make_Gibbs) writes a `Gibbs(i, T)` function into `chem_funs.py` that
evaluates $K_\mathrm{eq}$ from the per-species Gibbs free energy. NASA-9 polynomials are loaded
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
[^cite-trainor1973]: D. W. Trainor, D. O. Ham, F. Kaufman, *[Gas phase recombination of hydrogen and deuterium atoms](https://doi.org/10.1063/1.1679024)*, The Journal of Chemical Physics, 58, 4599-4609, 1973. Values at [77 K](https://kinetics.nist.gov/kinetics/Detail?id=1973TRA%2FHAM4599%3A6) and [298 K](https://kinetics.nist.gov/kinetics/Detail?id=1973TRA%2FHAM4599%3A3).
[^cite-agundez2025]: M. Agúndez, *[The mutual influence of disequilibrium composition and temperature in exoplanet atmospheres](https://doi.org/10.1051/0004-6361/202554732)*, Astronomy & Astrophysics, 699, A306, 2025. [SciX](https://scixplorer.org/abs/2025A%26A...699A.306A/abstract). The limit is in Sect. 2.1.1.
[^cite-dean2000]: A. M. Dean, J. W. Bozzelli, *[Combustion Chemistry of Nitrogen](https://doi.org/10.1007/978-1-4612-1310-9_2)*, in Gas-Phase Combustion Chemistry, W. C. Gardiner (ed.), Springer, 125-341, 2000.
[^cite-jasper2007]: A. W. Jasper, S. J. Klippenstein, L. B. Harding, B. Ruscic, *[Kinetics of the Reaction of Methyl Radical with Hydroxyl Radical and Methanol Decomposition](https://doi.org/10.1021/jp067585p)*, The Journal of Physical Chemistry A, 111, 3932-3950, 2007. [SciX](https://scixplorer.org/abs/2007JPCA..111.3932J/abstract).
[^cite-moses2011]: J. I. Moses, C. Visscher, J. J. Fortney, A. P. Showman, N. K. Lewis, C. A. Griffith, S. J. Klippenstein, M. Shabram, A. J. Friedson, M. S. Marley, R. S. Freedman, *[Disequilibrium Carbon, Oxygen, and Nitrogen Chemistry in the Atmospheres of HD 189733b and HD 209458b](https://doi.org/10.1088/0004-637x/737/1/15)*, The Astrophysical Journal, 737, 15, 2011. [SciX](https://scixplorer.org/abs/2011ApJ...737...15M/abstract).
[^cite-frenklach2002]: M. Frenklach, *[Reaction mechanism of soot formation in flames](https://doi.org/10.1039/b110045a)*, Physical Chemistry Chemical Physics, 4, 2028-2037, 2002. [SciX](https://scixplorer.org/abs/2002PCCP....4.2028F/abstract).
