# Chemistry of Ti and V compounds

Titanium and vanadium oxides (TiO, VO) are strong optical absorbers thought to cause
thermal inversions in highly irradiated atmospheres. VULCAN includes a first kinetic
treatment of titanium and vanadium species, used in the WASP-33b case study
(Section 2.7 of Tsai et al. (2021)[^cite-tsai2021]).

## Species and thermodynamic data

The species list is expanded with **Ti, TiO, TiO$_2$, TiH, TiC, TiN, V, and VO**. Each of these
species has a data file in `thermo/NASA9/` with NASA-9 polynomials, fits of its heat data with 9 coefficients. The sources of the data are:

| Species | Thermodynamic source |
|---|---|
| Ti, TiO, TiO$_2$, V, VO | NASA polynomials (`thermo/NASA9/nasa9_2002_E.txt`) |
| TiH | Burrows et al. (2005)[^cite-burrows2005], from ab-initio Gibbs free energy |
| TiC | Woitke et al. (2018)[^cite-woitke2018] |
| TiN | Tsuji (1973)[^cite-tsuji1973] |

For V and VO, Tsai et al. (2021) cite Tsuji (1973). The coefficients in the files of this repository are those of the NASA compilation.

## Rate-coefficient estimates

High-temperature kinetics data for Ti/V species are essentially nonexistent, so the rates are
**estimated**:

1. Where an analogous transition-metal (e.g. Fe) reaction is measured at high temperature, the
   same rate coefficient is adopted.
2. Otherwise, the temperature dependence is estimated from transition-state theory: for an
   endothermic reaction the activation energy (the exponential term in the Arrhenius form) is
   approximated by the **enthalpy difference** between products and reactants, assuming the
   transition-state energy increase is small relative to the enthalpy difference for radical
   reactions.
3. The pre-exponential factor is then adjusted to match the reference value at low temperature.

The adopted Ti/V reactions and rates are tabulated in Table B2 of Tsai et al. (2021)[^cite-tsai2021] (the text of the paper calls it Table B1). For photolysis,
TiO, TiO$_2$, TiH, TiC, and VO are included, with UV cross sections estimated from FeO
(Chestakov et al. (2005)[^cite-chestakov2005]) at 252.39 nm and the threshold scaled by each species' bond
dissociation energy.

## Implementation in VULCAN

Unlike the transport, photochemistry, and condensation routines, the Ti/V chemistry is **not
hard-coded in the Python modules**. It enters entirely through the data layer that the general
machinery already supports:

- the Ti/V reactions (Table B2) live in the network file and are parsed by
  [`op.ReadRate.read_rate`](../Reference/api/op.md#vulcan.op.ReadRate.read_rate) like any other reaction, including the modified-Arrhenius and
  three-body forms;
- the thermodynamic data sit in `thermo/NASA9/` (with the externally sourced fits for TiH,
  TiC, etc.), and are reversed to enforce equilibrium through the same
  [`make_chem_funs.make_Gibbs`](../Reference/api/make_chem_funs.md#vulcan.make_chem_funs.make_Gibbs) / [`op.ReadRate.rev_rate`](../Reference/api/op.md#vulcan.op.ReadRate.rev_rate) path described in
  [Chemical networks](chemical_networks.md);
- the Ti/V photodissociation branches are handled by `compute_J` using their tabulated cross
  sections, exactly as for the C–H–N–O–S photolysis reactions.

In other words, modeling Ti/V is a matter of selecting a network that
includes these species; no dedicated code path is required.

[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
[^cite-burrows2005]: A. Burrows, M. Dulick, C. W. Bauschlicher, Jr., P. F. Bernath, R. S. Ram, C. M. Sharp, J. A. Milsom, *[Spectroscopic Constants, Abundances, and Opacities of the TiH Molecule](https://doi.org/10.1086/429366)*, The Astrophysical Journal, 624, 988-1002, 2005. [SciX](https://scixplorer.org/abs/2005ApJ...624..988B/abstract).
[^cite-woitke2018]: P. Woitke, C. Helling, G. H. Hunter, J. D. Millard, G. E. Turner, M. Worters, J. Blecic, J. W. Stock, *[Equilibrium chemistry down to 100 K. Impact of silicates and phyllosilicates on the carbon to oxygen ratio](https://doi.org/10.1051/0004-6361/201732193)*, Astronomy & Astrophysics, 614, A1, 2018. [SciX](https://scixplorer.org/abs/2018A%26A...614A...1W/abstract).
[^cite-tsuji1973]: T. Tsuji, *Molecular abundances in stellar atmospheres. II.*, Astronomy and Astrophysics, 23, 411, 1973. [SciX](https://scixplorer.org/abs/1973A%26A....23..411T/abstract).
[^cite-chestakov2005]: D. A. Chestakov, D. H. Parker, A. V. Baklanov, *[Iron monoxide photodissociation](https://doi.org/10.1063/1.1844271)*, The Journal of Chemical Physics, 122, 084302, 2005. [SciX](https://scixplorer.org/abs/2005JChPh.122h4302C/abstract).
