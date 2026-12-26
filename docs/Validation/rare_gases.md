# Rare gases and long runs

## What this page checks

A column of gas holds main gases with 10$^{21}$ molecules per cm$^3$ and rare gases with a few molecules per cm$^3$. VULCAN advances all of them together, in steps that grow from 10$^{-8}$ s to 10$^6$ s and more. This page checks that the rare gases are right too, that a run ends in the same state whatever steps it takes, and that no atoms get lost on the way.

Validation means here: we run the code where we know the answer from exact arithmetic, from thermodynamics, or from the fact that the answer must not depend on a numerical setting. If this part of the code were wrong, a PROTEUS run would give random densities for rare gases such as HC$_3$N, a run of a water-rich atmosphere would never reach its steady state, or the ratio of the elements would drift.

The page [time steps and the linear solve](../Explanations/time_steps.md) explains the method. Each case below gives its reason, its setup, its reference and a command to repeat it. The [overview](index.md) lists all cases.

## The columns of the cases

3 columns from PROTEUS runs appear in the cases, all of a planet with 1 Earth mass at 1 au from a star like the Sun. All 3 use the 2025 sulfur network with 93 gases on 51 layers. One case also takes the steam column with 5 % water, and the atom count also takes [HD 189733 b](hd189733b.md).

- **The steam column**: 57 % water, 203 bar and 1649 K at the surface, 2.05 Myr after the start.
- **The default column**: the default run of PROTEUS at 0.22 Myr, with 8 % water, 105 bar and 1688 K.
- **The early column**: the same run at 0.065 Myr, with 2 % water, 92 bar and 1835 K.

## A rare gas in steam has the exact solution

**Why this check exists.** Each time step solves a system of linear equations with one equation for each gas. If the solver mixes the round-off of water into the equation of a rare gas, the rare gas gets a random density.

**What it tests.** The test takes the chemistry of one layer of the steam column, at 65 bar, and a step $\Delta t$ of 100 s. The matrix and the right-hand side are stored in a file. The solver must give the change of each of the 93 gases with an error below 10$^{-9}$ of the density of that gas. The test looks at the gases above 0.1 molecules per cm$^3$, the density below which VULCAN does not control the error.

**How we know the right answer.** The same system is solved with 50 digits instead of 16. A second test takes 3 equations in which the first pivots nearly cancel, and compares the result with exact fractions.

**Why it matters.** HC$_3$N and C$_6$H$_6$ are such rare gases. They are the start of the carbon chains and rings that form haze.

![Error of the change of each gas in one step against its density, for the solver of VULCAN and for a solver with row exchange](../assets/validation/linear_solve_rare_gases.svg#only-light){ width="80%" }
![Error of the change of each gas in one step against its density, for the solver of VULCAN and for a solver with row exchange](../assets/validation/linear_solve_rare_gases_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each mark is one gas. The horizontal axis is its density in cm$^{-3}$, the vertical axis the error of its change divided by its density. Circles show VULCAN, crosses a standard solver that exchanges rows. A pass means that all circles lie below the dashed line. The crosses rise towards the left: with row exchange, the rarest gas has an error of more than 1000 times its density.

**Known limit.** The error grows with the time step, because more reactions are close to balance. For the rarest gases of this layer it is about 10$^{-10}$ of the density at 100 s, 10$^{-9}$ at 10$^3$ s, 10$^{-8}$ at 10$^4$ s and 10$^{-7}$ at 5×10$^4$ s.

??? info "Test details"
    - Reference: the same system solved with 50 digits (mpmath); for the 3 equations, exact fractions
    - Tolerance: 1e-9 of the density for each gas above 0.1 cm-3 (measured: 1.2e-10); 1e-14 relative for the 3 equations
    - Test id: `tests/test_linear_solve.py::test_rare_gases_of_a_steam_layer_have_the_exact_solution`
    - Command: `pytest tests/test_linear_solve.py::test_rare_gases_of_a_steam_layer_have_the_exact_solution` (add `--validation-plots` to write the plot pair)
    - Related tests in the same file: `test_three_gases_with_a_pivot_of_zero_have_the_exact_solution` (the 3 equations) and the tests of the repeated and the refused solve. In `tests/test_time_step_properties.py`: `test_a_random_network_is_solved_or_refused` (random networks with densities from 1e-20 to 1e22 cm-3)

## Rare gases balance the reactions that control them

**Why this check exists.** One accurate step does not prove an accurate run. If a small error of each step adds up, a rare gas ends far from the density that its reactions ask for.

**What it tests.** The steam column runs to its steady state. In the 4 deepest layers, one fast pair of reactions controls HC$_3$N and another one C$_6$H$_6$:

- CN + C$_2$H$_2$ = HC$_3$N + H
- C$_6$H$_5$ + H$_2$ = C$_6$H$_6$ + H

At the end of the run, the backward rate of each pair must equal its forward rate within 0.1 %.

**How we know the right answer.** This is detailed balance: a pair that is much faster than everything else runs equally fast in both directions. The net rate of all other reactions of the 2 gases, and the vertical mixing, are at most 3×10$^{-5}$ of the rate of the pair in these layers. So the law holds far better than the limit asks for.

**Why it matters.** The deep, hot layers are the source of the gas that mixing carries upward.

![Distance from balance of the 2 reaction pairs against pressure](../assets/validation/rare_gas_balance.svg#only-light){ width="80%" }
![Distance from balance of the 2 reaction pairs against pressure](../assets/validation/rare_gas_balance_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis shows how far the ratio of backward and forward rate is from 1. The vertical axis is the pressure in bar, with the surface at the bottom. The test asserts the 4 deepest layers, below the dotted line: there all marks must lie left of the dashed line. Above, other reactions and the mixing are no longer negligible, and the marks move to the right.

??? info "Test details"
    - Reference: detailed balance of the fastest pair of reactions of each gas
    - Tolerance: 1e-3 on the ratio of the rates in the 4 deepest layers, for 3 runs (measured: at most 9.8e-6); the densities of the layer above give a ratio that is off by more than 0.1
    - Test id: `tests/test_column_runs.py::test_rare_gases_balance_the_fast_reaction_pair_that_controls_them`
    - Command: `make` in `fastchem_vulcan/`, then `pytest tests/test_column_runs.py::test_rare_gases_balance_the_fast_reaction_pair_that_controls_them` (about 3 minutes per run; `VULCAN_TEST_JOBS=3` makes the 3 runs at the same time)

## Starts that differ by round-off end in the same state

**Why this check exists.** Round-off acts like a small random change in each step. If the solver makes it larger, 2 computers give 2 different answers, or the run never settles at all.

**What it tests.** The steam column runs 3 times. The start of each run differs by a random fraction of up to 10$^{-12}$ in each gas and layer. At the steady state, every gas with a mixing ratio above 10$^{-15}$ must agree between the runs within 2 % in every layer. A second test takes the same column with 5 % water. It must reach its steady state in at most 3000 steps, and it must end in the same state as a run with steps of at most 3×10$^3$ s.

**How we know the right answer.** The steady state is the same for all 3 starts, because a change of 10$^{-12}$ has no meaning for the gas. The limit is not smaller than 2 % because a run stops when the gases change by less than 5 % over the second half of its time.

**Why it matters.** A planet with a magma ocean gives much of its water to the atmosphere, so PROTEUS meets such columns in many runs.

![Largest difference between 3 runs from different starts for each gas against its mixing ratio](../assets/validation/starts_with_round_off.svg#only-light){ width="80%" }
![Largest difference between 3 runs from different starts for each gas against its mixing ratio](../assets/validation/starts_with_round_off_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each mark is one gas. The horizontal axis is its largest mixing ratio in the column. The vertical axis is the largest difference between any 2 of the 3 runs in any layer, in %. A pass means that all marks lie below the dashed line. The rare gases on the left agree as well as the main gases on the right.

??? info "Test details"
    - Reference: the end state of the same column from another start, or with short steps
    - Tolerance: 2 % for each gas above a mixing ratio of 1e-15 in each layer (measured: at most 4e-5 % for the 3 pairs and 0.37 % for the column with 5 % water, which needs about 900 steps)
    - Test ids: `tests/test_column_runs.py::test_starts_that_differ_by_round_off_have_the_same_end` and `tests/test_column_runs.py::test_a_column_with_5_percent_water_reaches_its_steady_state`
    - Command: `make` in `fastchem_vulcan/`, then `pytest tests/test_column_runs.py -k "round_off or 5_percent"`

## The end state does not depend on the step tolerance

**Why this check exists.** `rtol` tells the solver how large the error of one step can be. It must change the way to the steady state, not the state itself. If atoms get lost in long steps, or if the light in the column is older than the gas, the end state follows the tolerance.

**What it tests.** The early column runs with `rtol` = 0.1 and with `rtol` = 0.9. Every gas with a mixing ratio above 10$^{-15}$ must agree within 1 % in every layer.

**How we know the right answer.** A steady state is a property of the equations. The solver settings do not appear in them.

**Why it matters.** PROTEUS users can set `rtol`. A result that depends on it is not a result for the planet.

![Largest difference between the runs with rtol 0.1 and 0.9 for each gas against its mixing ratio](../assets/validation/step_tolerance.svg#only-light){ width="80%" }
![Largest difference between the runs with rtol 0.1 and 0.9 for each gas against its mixing ratio](../assets/validation/step_tolerance_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each mark is one gas. The horizontal axis is its largest mixing ratio in the column, the vertical axis the largest difference between the 2 runs in any layer, in %. A pass means that all marks lie below the dashed line.

??? info "Test details"
    - Reference: the end state of the same column with the other tolerance
    - Tolerance: 1 % for each gas above a mixing ratio of 1e-15 in each layer (measured: 0.42 %)
    - Test id: `tests/test_column_runs.py::test_the_end_state_does_not_depend_on_the_step_tolerance`
    - Command: `make` in `fastchem_vulcan/`, then `pytest tests/test_column_runs.py::test_the_end_state_does_not_depend_on_the_step_tolerance`

## The end state does not depend on the length of the steps

**Why this check exists.** Near the steady state a step can be longer than the whole time before it. If a quantity is renewed after a number of steps and not after a time, it goes stale there, and the run stops in a state that does not belong to its own light.

**What it tests.** The default column and the early column run with free steps and with steps of at most 3×10$^3$ s. Every gas with a mixing ratio above 10$^{-15}$ must agree within 1 % in every layer.

**How we know the right answer.** The steady state does not depend on the steps that lead to it.

**Why it matters.** Long steps make it possible to run the chemistry for many snapshots of a planet.

![Largest difference between the runs with free and with short steps for each gas against its mixing ratio, for 2 columns](../assets/validation/length_of_the_steps.svg#only-light){ width="80%" }
![Largest difference between the runs with free and with short steps for each gas against its mixing ratio, for 2 columns](../assets/validation/length_of_the_steps_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each mark is one gas in one column. The axes are those of the plot above. A pass means that all marks lie below the dashed line.

The same check for a hot planet with strong ultraviolet light is on the page [HD 189733 b](hd189733b.md#the-upper-atmosphere-does-not-depend-on-the-longest-time-step).

??? info "Test details"
    - Reference: the end state of the same column with steps of at most 3e3 s
    - Tolerance: 1 % for each gas above a mixing ratio of 1e-15 in each layer (measured: 0.12 %)
    - Test id: `tests/test_column_runs.py::test_the_end_state_does_not_depend_on_the_length_of_the_steps`
    - Command: `make` in `fastchem_vulcan/`, then `pytest tests/test_column_runs.py::test_the_end_state_does_not_depend_on_the_length_of_the_steps`

## A run keeps the atoms of its column

**Why this check exists.** Chemistry and mixing move atoms, but they make and destroy none. A solver with round-off does, a little in each step, and more in long steps. If this adds up, the ratio of carbon to oxygen drifts, and with it all gases.

**What it tests.** The test counts the atoms of H, O, C, N and S in 10 runs: all runs of this page with different settings, and [HD 189733 b](hd189733b.md) with free and with short steps. In each run, no element may change by more than 10$^{-4}$ of its atoms.

**How we know the right answer.** The columns are closed, so the number of atoms stays the same. The test counts them in 2 ways. The first count is `atom_loss`, which VULCAN adds up during the run with the layer heights of its transport equations. The second count uses only the first and the last state in the output file: it takes the mass of each layer from the pressure difference across it, and gives the atoms per gram of the column. It shares no code with the first count.

**Why it matters.** PROTEUS takes the elements of the atmosphere from its own mass balance. The chemistry must not change them.

![Largest change of the atoms of an element in 10 runs, in the count of the code and in a count from the output file](../assets/validation/atoms_of_the_column.svg#only-light){ width="80%" }
![Largest change of the atoms of an element in 10 runs, in the count of the code and in a count from the output file](../assets/validation/atoms_of_the_column_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each row is one run: 0.065 Myr and 0.22 Myr are the 2 ages of the default run of PROTEUS, `rtol` is 0.1 at 0.065 Myr if the row gives no other value, and short steps last at most 3×10$^3$ s (3×10$^5$ s for HD 189733 b). The horizontal axis is the change of the atoms in the whole run, as a fraction, for the element that changes most. Circles show the count of the code, squares the count from the output file. A pass means that all marks lie left of the dashed line. The second count is coarser, because the pressure difference across a layer is not exactly its mass in the transport equations.

??? info "Test details"
    - Reference: conservation of the atoms of a closed column
    - Tolerance: 1e-4 of the atoms of each element per run in both counts (measured: at most 1.0e-6 in the count of the code and 5.3e-5 in the second one); VULCAN itself refuses a step that changes them by 1e-6 or more
    - Test id: `tests/test_column_runs.py::test_the_solve_keeps_the_atoms_of_each_column`
    - Command: `make` in `fastchem_vulcan/`, then `pytest tests/test_column_runs.py::test_the_solve_keeps_the_atoms_of_each_column`
    - Related tests in `tests/test_op.py`: `test_mixing_between_layers_of_different_height_loses_no_atoms`, `test_atoms_that_cross_the_ends_of_the_column_are_no_loss` and `test_the_loss_adds_up_the_atoms_that_a_step_removes` follow single steps
