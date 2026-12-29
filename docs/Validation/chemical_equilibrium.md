# Chemical equilibrium

## What this page checks

A gas that is hot and dense, and that nothing disturbs, reaches chemical equilibrium: each reaction runs as fast forward as backward, and the abundances no longer change. VULCAN does not compute this state directly. It follows 206 reactions and their reverses in time and stops when nothing changes any more (the 36 reactions with light are off here). So the equilibrium is a result that we can compare with a code that computes it directly.

If this code were wrong, the deep and hot layers of a planet would have the wrong gases, and so would the layers above that get their gas from them. The [overview](index.md) lists all cases.

## A column without light and mixing relaxes to the equilibrium of FastChem

**Why this check exists.** The rate of each backward reaction comes from the rate of the forward reaction and the heat data of the gases (their enthalpy and entropy at each temperature). An error in the rule that turns heat data into backward rates, or in the solver, moves the end of the run away from the equilibrium.

**What it tests.** VULCAN runs a column of 10 layers from 100 to 0.1 bar at 1500 K, with light and mixing off. Each layer then relaxes by itself. The run starts with the same gas in all layers: H$_2$, He, H$_2$O and CH$_4$, without any CO. In the equilibrium, 13 gases have a mixing ratio (share of all molecules) above 10$^{-10}$. At the end the test compares each of them with the equilibrium, in every layer where it is above that value. They must agree within 1 %. Where a gas is below 10$^{-10}$ in the equilibrium, it must stay below 1.1 × 10$^{-10}$ in the run. The test also checks that the mixing ratios of each layer add up to 1 and that the gas holds as much carbon and oxygen as the settings ask for.

**How we know the right answer.** FastChem 2, by Stock et al. (2022)[^cite-stock2022], solves the equilibrium directly, without reactions and without time. It uses the law of mass action and the conservation of the atoms. For the 11 molecules among the 13 gases, its heat data are the same numbers as those of VULCAN. So the case checks the rule that turns heat data into backward rates, and the solver. It cannot find an error in the heat data themselves.

**Why it matters.** In a hot planet the deep layers are in equilibrium. Mixing carries their gas up to the layers that a telescope sees.

![Mixing ratios of 6 gases in chemical equilibrium from FastChem and at the end of a VULCAN run, and the largest relative difference of 13 gases in each layer](../assets/validation/equilibrium_of_a_mixed_column.svg#only-light){ width="90%" }
![Mixing ratios of 6 gases in chemical equilibrium from FastChem and at the end of a VULCAN run, and the largest relative difference of 13 gases in each layer](../assets/validation/equilibrium_of_a_mixed_column_dark.svg#only-dark){ width="90%" }

**How to read the plot.** The vertical axis of both panels is the pressure in bar, with the deep layers at the bottom. In the left panel, lines show FastChem and circles the end of the VULCAN run. The deep layers hold their carbon as CH$_4$ and the upper layers as CO, although the run starts without CO. In the right panel, the dots show the largest relative difference of all 13 gases in each layer, and the dashed line is the limit of 1 %. A pass means that each dot lies left of the dashed line.

**Known limit.**

- **Rounding.** The differences of 0.015 to 0.041 % in 6 of the 10 layers come from the rounding of the input: VULCAN gives FastChem the pressure with 4 digits, and the equilibrium depends on the pressure. The abundance of CH$_4$ in the upper layers, for example, goes with its square. In the 4 layers where 4 digits hold the pressure exactly, the 2 codes agree to 0.001 %.
- **Single reactions.** 1 wrong backward rate usually stays hidden, because the other reactions still lead to the same equilibrium. The case [Reactions balance at chemical equilibrium](chemical_rates.md#reactions-balance-at-chemical-equilibrium) tests each reaction by itself.

??? info "Test details"
    - Reference: FastChem 2 of Stock et al. (2022)[^cite-stock2022], the version in `fastchem_vulcan/`
    - Tolerance: 1.1e-10 for a trace; `rtol=1e-3` for C/H and O/H; `rtol=1e-2` for each gas above 1e-10 (largest difference measured: 4.1e-4, CH$_4$)
    - A wrong result: an error of 1 kJ/mol in the heat data (the Gibbs energy) of CH$_4$ in VULCAN alone changes the equilibrium constant of its reactions at 1500 K by 8 %, and with it the ratio of CH$_4$ to CO
    - Test id: `tests/test_integration_quick.py::test_kinetics_relax_to_fastchem_equilibrium` (integration tier)
    - Command: `make` in `fastchem_vulcan/`, then `pytest tests/test_integration_quick.py::test_kinetics_relax_to_fastchem_equilibrium` (add `--validation-plots` to write the plot pair)

[^cite-stock2022]: J. W. Stock, D. Kitzmann, A. B. C. Patzer, *[FastChem 2: an improved computer program to determine the gas-phase chemical equilibrium composition for arbitrary element distributions](https://doi.org/10.1093/mnras/stac2623)*, Monthly Notices of the Royal Astronomical Society, 517, 4070-4080, 2022. [SciX](https://scixplorer.org/abs/2022MNRAS.517.4070S/abstract).
