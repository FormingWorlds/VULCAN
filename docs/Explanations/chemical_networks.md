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

The 2025 file is a network of S.-M. Tsai, published in the original [VULCAN repository](https://github.com/exoclime/VULCAN) (state of 9 September 2026, commit `a68d715`) under the GPL-3.0 licence. It has no paper of its own. Yang et al. (2026)[^cite-yang2026] tested it on the CS$_2$ of a gas giant. Cite the file, "S.-M. Tsai, SNCHO_photo_network_2025.txt, 2025", together with Tsai et al. (2021).

The 2025 file adds 26 reactions, among them the chemistry of thioformaldehyde (H$_2$CS), and it treats 2 isomers of C$_3$H$_4$ separately, propyne (CH$_3$CCH) and allene (CH$_2$CCH$_2$). 6 reactions stand only in the older file (M is a collision partner, any other molecule of the gas):

| Reaction in the older file | In the 2025 file |
|---|---|
| CS$_2$ + H → SH + CS | replaced by SH + CS → CS$_2$ + H; the reverse, which VULCAN computes, destroys CS$_2$ faster |
| CH$_3$ + C$_2$H$_2$ → C$_3$H$_4$ + H | replaced: the same reaction gives allene, and the reverse of CH$_3$CCH + H → C$_2$H$_2$ + CH$_3$ gives propyne |
| C$_3$H$_3$ + H + M → C$_3$H$_4$ + M | replaced, for each isomer |
| CH$_2$ + C$_2$H$_2$ + M → C$_3$H$_4$ + M | replaced, gives propyne |
| NH$_3$ + CH → NH$_2$ + CH$_2$ | removed: at 20 to 320 K, 96 % of CH + NH$_3$ gives H$_2$CNH + H in the calculations of Blitz et al. (2012)[^cite-blitz2012]. The file does not list that reaction either |
| C$_3$H$_4$ + SH → C$_3$H$_3$ + H$_2$S | missing for both isomers |

In hot, deep gas the H$_2$CS reactions keep CS and CS$_2$ close to equilibrium with CH$_4$ and H$_2$S. Where CO turns into CH$_4$ too slowly, CH$_4$ falls below its equilibrium with CO, and the 2025 file then gives less CS and CS$_2$ than the older one. In a PROTEUS atmosphere rich in CO and H$_2$, with a surface at 1987 K and 105 bar, CS$_2$ at 1 bar is 6 times lower. Without the H$_2$CS reactions the value there differs from that of the older file by 0.1 %. At 1 microbar, CS$_2$ is 4 times higher with the 2025 file.

### Limits of the 2025 file

- **C$_3$H$_4$ and SH.** The last row of the table is a real reaction (Zeng et al. (2016)[^cite-zeng2016]). Without it, SH does not destroy propyne and allene. How much this changes their amounts is not tested.
- **Source of the CS$_2$ rate.** The file names "KIDA/Alzueta+19" for SH + CS → CS$_2$ + H. Alzueta et al. (2019)[^cite-alzueta2019] form CS$_2$ from HCS with S or S$_2$ and do not give this rate. The opposite direction that follows from it is about half of the rate measured in a shock tube.
- **Slow steps in cold gas with nitrogen and sulfur.** Both files give S + CN → N + CS without an energy barrier, although it absorbs 36 kJ mol$^{-1}$. VULCAN computes the reverse rate from the equilibrium constant and gets 0.06 cm$^3$ s$^{-1}$ at 200 K, the lowest temperature of the Gibbs energies. Collisions allow about 10$^{-10}$ cm$^3$ s$^{-1}$. The time step can then stay near 0.01 s for thousands of steps. This happened with the 2025 file in 1 of 2 runs of a cold column rich in CO$_2$; with the reaction turned around, the median step of a short run was 83 s. The log shows it: `Elapsed time` hardly grows.
- **Start from equilibrium.** FastChem has no data for H$_2$CS, so a run with `ini_mix = 'eq'` starts without it. The log names each species that FastChem lacks.
- **Water.** The file lets H$_2$O condense. This acts only with `use_condense`, see [Condensation and rainout](condensation.md).

**Where this is checked.** [CS2 is lost to hydrogen at the measured rate](../Validation/chemical_rates.md#cs2-is-lost-to-hydrogen-at-the-measured-rate).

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

A few reactions use **hard-coded special forms**: the methanol-forming reaction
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

**Where this is checked.** [Reactions balance at chemical equilibrium](../Validation/chemical_rates.md#reactions-balance-at-chemical-equilibrium).

!!! warning "CH$_2$NH discrepancy"
    There is a significant discrepancy in the newer NASA-9 polynomial for CH$_2$NH
    relative to the NASA-7 fit, which can cause errors of several orders of magnitude; the
    NASA-7 fit is used for that species instead.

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
[^cite-jasper2007]: A. W. Jasper, S. J. Klippenstein, L. B. Harding, B. Ruscic, *[Kinetics of the Reaction of Methyl Radical with Hydroxyl Radical and Methanol Decomposition](https://doi.org/10.1021/jp067585p)*, The Journal of Physical Chemistry A, 111, 3932-3950, 2007. [SciX](https://scixplorer.org/abs/2007JPCA..111.3932J/abstract).
[^cite-moses2011]: J. I. Moses, C. Visscher, J. J. Fortney, A. P. Showman, N. K. Lewis, C. A. Griffith, S. J. Klippenstein, M. Shabram, A. J. Friedson, M. S. Marley, R. S. Freedman, *[Disequilibrium Carbon, Oxygen, and Nitrogen Chemistry in the Atmospheres of HD 189733b and HD 209458b](https://doi.org/10.1088/0004-637x/737/1/15)*, The Astrophysical Journal, 737, 15, 2011. [SciX](https://scixplorer.org/abs/2011ApJ...737...15M/abstract).
[^cite-frenklach2002]: M. Frenklach, *[Reaction mechanism of soot formation in flames](https://doi.org/10.1039/b110045a)*, Physical Chemistry Chemical Physics, 4, 2028-2037, 2002. [SciX](https://scixplorer.org/abs/2002PCCP....4.2028F/abstract).
