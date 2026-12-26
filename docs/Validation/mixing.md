# Mixing where the mean molar mass changes

## What this page checks

High in a hot atmosphere light and heat split H$_2$ into H, so the gas gets lighter with height. This page checks how VULCAN mixes such a gas: which profile the main gases take, and how they pass on a loss at the top. The law is on the page [mixing on a pressure grid](../Explanations/mixing.md): each layer keeps its mass, and eddies make the mass fraction of each gas uniform.

Validation means here: we run small columns of H$_2$, H and He for which the answer is known, either from a formula or from another code, and check that VULCAN gives it. If this part of the code were wrong, a hot planet with strong ultraviolet light would get wrong amounts of H, H$_2$, NH$_3$ and H$_2$O in its upper atmosphere. A run with other time steps would then also end in another state.

Each case first says why it exists, what it tests and how we know the right answer. The case for a full planet is on the page [HD 189733 b](hd189733b.md).

## Split hydrogen comes down by the exact law

**Why this check exists.** If mixing moved mass from layer to layer, the density of each layer would have to be corrected after each step. The mean molar mass near the top would then be wrong by up to 19 %.

**What it tests.** A closed column at 1500 K has 40 layers between 10 mbar and 10 microbar. H$_2$ splits only in the top layer, and H joins to H$_2$ only in the bottom layer. Between them H$_2$ goes up and H comes down. He does not react. The mean molar mass must follow the formula below, and He must have the same mass fraction in all layers.

**How we know the right answer.** Let $S$ be the number of H$_2$ molecules that split per cm$^2$ and s, $K$ the eddy diffusion coefficient, $g$ the gravity, $k_B$ the Boltzmann constant, $T$ the temperature, $\rho$ the mass density and $N_A$ the Avogadro number. Write $q_i = n_i/\rho$ for the number of molecules of gas $i$ in 1 g of gas. Eddies carry the flux $-K\rho\,\partial q_i/\partial z$. At the steady state H$_2$ goes up with $S$, H comes down with $2S$ and He does not move. The $q_i$ add up to $N_A/\mu$ with the mean molar mass $\mu$, so $K\rho\,\partial(N_A/\mu)/\partial z = S$. With $\mathrm{d}p/\mathrm{d}z = -\rho g$ and $\rho = p\,\mu/(N_A k_B T)$ the mean molar mass at the pressure $p$ is

$$\mu(p) = \mu(p_0) - N_A\,\frac{S\,(k_B T)^2}{K\,g}\left(\frac{1}{p} - \frac{1}{p_0}\right)$$

with the pressure $p_0$ of the layer in the middle. The formula follows from the mass balance alone. Two of its inputs come from the run: $\mu(p_0)$, and $S$, which is the splitting rate times the H$_2$ of the top layer. So the case checks how $\mu$ changes with pressure, not its value at $p_0$.

**Why it matters.** H at the top drives the chemistry of the rare gases, and the mean molar mass sets the height of the layers in a spectrum.

![Mean molar mass against pressure from VULCAN, from the exact law and from a law with mixing by number, and the difference for 40, 80 and 160 layers](../assets/validation/mixing_split_at_the_top.svg#only-light){ width="90%" }
![Mean molar mass against pressure from VULCAN, from the exact law and from a law with mixing by number, and the difference for 40, 80 and 160 layers](../assets/validation/mixing_split_at_the_top_dark.svg#only-dark){ width="90%" }

**How to read the plot.** The vertical axis of both panels is the pressure in bar, with the bottom of the column at the bottom. In the left panel, the circles are VULCAN, the solid line is the exact law, and the dashed line is the profile when eddies mix the mixing ratio by number and each layer is set back to its density. H$_2$ splits in the top layer itself, so the law ends below it. The right panel shows the difference from the exact law in percent. A pass means that the circles for 40 layers lie left of the dashed line at 0.5 %, and that each doubling of the layers lowers the largest difference by a factor of 3 or more.

??? info "Test details"
    - Reference: zero net mass flux through a pressure surface, in closed form
    - Tolerance: 0.5 % with 40 layers; the largest error falls by a factor of 3 or more from 20 to 40, 80 and 160 layers (measured: 0.99, 0.31, 0.089 and 0.023 %)
    - Test id: `tests/test_mixing_law.py::test_mixing_brings_the_split_hydrogen_down_by_the_exact_law`
    - Command: `pytest tests/test_mixing_law.py::test_mixing_brings_the_split_hydrogen_down_by_the_exact_law`

## The end state does not depend on the longest time step

**Why this check exists.** A code that corrects the density of a layer after each step can end in another state when the steps are longer. A user would then get an answer that depends on a numerical setting.

**What it tests.** The column of the first case runs 3 times: with free steps, with steps of at most 10$^5$ s and with steps of at most 10$^4$ s. All 3 runs must end with the same mixing ratios.

**How we know the right answer.** At the steady state all net rates are zero. The rates do not contain the length of the step, so all runs must end in the same state.

**Why it matters.** The length of the steps is chosen by the solver, not by the physics.

![Mixing ratios of H2 and H against pressure for 3 limits of the time step](../assets/validation/mixing_longest_step.svg#only-light){ width="85%" }
![Mixing ratios of H2 and H against pressure for 3 limits of the time step](../assets/validation/mixing_longest_step_dark.svg#only-dark){ width="85%" }

**How to read the plot.** The horizontal axis is the mixing ratio, the vertical axis the pressure in bar. The lines are the run with free steps, and the circles and squares are the runs with shorter steps. A pass means that the symbols lie on the lines. The allowed difference, 10$^{-6}$ of the value, is too small to see.

??? info "Test details"
    - Reference: the steady state is a zero of the rates, which do not contain the step
    - Tolerance: 1e-6, relative, for each gas in each layer
    - Test id: `tests/test_mixing_law.py::test_the_end_state_does_not_depend_on_the_longest_step`
    - Command: `pytest tests/test_mixing_law.py::test_the_end_state_does_not_depend_on_the_longest_step`

## A hot column agrees with a second code

**Why this check exists.** The first case has eddies and 1 reaction at each end. Here H$_2$ splits and joins in all layers, and molecular diffusion lets the light H rise. An error in the molecular part of the flow shows only in such a case.

**What it tests.** A closed column of H$_2$, H and He at 2000 K runs to its steady state, once with strong eddies and once with weak eddies and molecular diffusion. Each mixing ratio must agree with that of the second code in all 100 layers.

**How we know the right answer.** Photochem (Wogan et al. (2023)[^cite-wogan2023]) solves the same equations in another way: its layers have fixed heights, and the total density is free. The net flow between the layers then comes out of the equations and needs no extra law. We ran Photochem 0.9.3 and stored its result with the input. The test gives VULCAN the heights, densities, molar masses (2, 1 and 4 g/mol), mixing coefficients and rates of Photochem, without thermal diffusion. So it checks the transport and the flow, not the diffusion coefficients that VULCAN computes itself.

**Why it matters.** It is the only case with a second code, and it covers the molecular diffusion that separates H from the heavier gases at the top of an atmosphere.

![Mixing ratios of H2, H and He from VULCAN and from Photochem with eddy mixing and with eddy and molecular mixing](../assets/validation/mixing_photochem.svg#only-light){ width="90%" }
![Mixing ratios of H2, H and He from VULCAN and from Photochem with eddy mixing and with eddy and molecular mixing](../assets/validation/mixing_photochem_dark.svg#only-dark){ width="90%" }

**How to read the plot.** The horizontal axis is the mixing ratio, the vertical axis the pressure in bar. Lines are VULCAN and circles are Photochem, with 1 colour for each gas. The left panel has strong eddies, the right panel weak eddies and molecular diffusion. A pass means that the circles lie on the lines. The limit of 0.5 % is much thinner than a line, so only the test can check it.

??? info "Test details"
    - Reference: Photochem 0.9.3 of Wogan et al. (2023)[^cite-wogan2023]; input and output in `tests/validation/data/photochem_h2_h_he.md` and the 2 tables beside it
    - Tolerance: 0.5 % for each gas in each layer (measured: at most 0.18 % with eddies, 0.08 % with molecular diffusion, both for He)
    - Test id: `tests/test_mixing_law.py::test_a_hot_column_agrees_with_the_code_photochem`
    - Command: `pytest tests/test_mixing_law.py::test_a_hot_column_agrees_with_the_code_photochem`

## Escaping hydrogen leaves helium behind

**Why this check exists.** Gas that escapes at the top must come up through all layers below. Without this flow the gases that stay would keep their old profile, and the loss would drain only the top layer.

**What it tests.** H leaves the top of a column at 2000 K with 10$^{14}$ atoms per cm$^2$ and s, and the lowest layer has a fixed mixture. The mass fraction of He must grow upward by the formula below.

**How we know the right answer.** The lost mass $M$ in g cm$^{-2}$ s$^{-1}$ flows up through each pressure surface and brings He with it. He cannot leave, so the eddies must carry the same amount back. This balance gives the mass fraction of He at the height $z$:

$$w(z) = w(0)\,\exp\left(\int_0^z \frac{M}{K\,\rho}\,\mathrm{d}z'\right)$$

with the mass density $\rho$ and the eddy diffusion coefficient $K$. Here $z$ is the height above the lowest layer in cm, and $w(0)$ and $\rho$ are those of the run.

**Why it matters.** PROTEUS can give VULCAN the loss of an escaping atmosphere at the top.

![Mass fraction of He against pressure from VULCAN and from the exact law, with H escaping at the top](../assets/validation/mixing_loss_at_the_top.svg#only-light){ width="85%" }
![Mass fraction of He against pressure from VULCAN and from the exact law, with H escaping at the top](../assets/validation/mixing_loss_at_the_top_dark.svg#only-dark){ width="85%" }

**How to read the plot.** The horizontal axis is the mass fraction of He, the vertical axis the pressure in bar. The circles are VULCAN, the solid line is the exact law, and the dotted line is the uniform profile without the flow. A pass means that the circles lie on the solid line; the limit is too small to see.

??? info "Test details"
    - Reference: balance of the flow and the eddies for a gas that does not leave, in closed form
    - Tolerance: 5e-4, relative (measured: 3e-5)
    - Test id: `tests/test_mixing_law.py::test_a_loss_at_the_top_enriches_the_gas_that_stays`
    - Command: `pytest tests/test_mixing_law.py::test_a_loss_at_the_top_enriches_the_gas_that_stays`
    - A loss that drives a flow 11 times faster than the limit of the mean mixture is a separate test, `::test_a_strong_loss_leaves_no_gas_negative`: 1 ppm of He in 1 layer stays positive in all layers

## A closed column keeps its hydrogen and helium

**Why this check exists.** A correction of the density adds or removes gas in a layer. While a column mixes, such corrections could change how much of an element the whole column has.

**What it tests.** A closed column starts with 5 % of He at the bottom and 30 % at the top, and mixes with eddies and molecular diffusion. At the end the column must have the same number of H and He atoms as at the start.

**How we know the right answer.** Nothing enters or leaves the column, so the elements are conserved. The test counts the atoms per gram and weighs each layer with its pressure difference, $\Delta p/g$. This count does not use the heights of the solver.

**Why it matters.** The ratio of the elements sets the chemistry. A run that changes it answers for another planet.

![Mixing ratio of He against pressure at the start and at the end](../assets/validation/mixing_uneven_start.svg#only-light){ width="85%" }
![Mixing ratio of He against pressure at the start and at the end](../assets/validation/mixing_uneven_start_dark.svg#only-dark){ width="85%" }

**How to read the plot.** The horizontal axis is the mixing ratio of He, the vertical axis the pressure in bar. The dashed line is the start, the solid line the end. The plot shows how far the gas moves; the test compares the 2 column sums, and its limit is too small to see. At the end He falls with height, because molecular diffusion lets the heavier gas sink.

??? info "Test details"
    - Reference: conservation of H and He in a closed column
    - Tolerance: 1e-5 of the column (measured: 5e-7 for H, 3e-6 for He)
    - Test id: `tests/test_mixing_law.py::test_a_closed_column_keeps_its_hydrogen_and_helium`
    - Command: `pytest tests/test_mixing_law.py::test_a_closed_column_keeps_its_hydrogen_and_helium`

## Further checks without a plot

These tests check an exact property of the code or a single number, so a plot would show nothing more. Run them with `pytest tests/test_mixing_law.py tests/test_mass_flow.py`.

- **No correction is left at the end state.** In 4 of the columns above, with steps of at most 10$^{10}$ s, the scaling after the last step changes no layer by more than 10$^{-10}$ (`tests/test_mixing_law.py::test_no_layer_is_set_back_at_the_end_state`). With free steps the round-off of the rates in steps of 10$^{12}$ to 10$^{13}$ s leaves up to 10$^{-8}$.
- **A layer in which H joins to H$_2$ shrinks at its pressure.** Its mixing ratio follows the exact answer in time within 0.1 % (`::test_a_layer_in_which_hydrogen_joins_shrinks_at_its_pressure`).
- **A fixed ratio at the bottom.** H$_2$ is fixed at 0.8 in the lowest layer, and H leaves at the top. The ratio holds to 10$^{-9}$, and steps of at most 10$^8$ s and of at most 10$^{10}$ s end in the same state to 10$^{-6}$ (`::test_a_fixed_ratio_at_the_bottom_holds_for_every_length_of_the_steps`).
- **Water that `fix_species` holds.** Water stays fixed in the whole column, or only below its cold trap. The other gases then close the balance of each layer: He/H$_2$ is uniform to 10$^{-6}$, the scaling changes nothing, and the gas above the trap takes the mass fraction of the highest held layer within 0.1 % (`::test_the_other_gases_close_the_layers_with_held_water`).
- **A main gas that goes to the ground.** He is 15 % of the lowest layer and leaves with 1 cm/s. He/H$_2$ falls exponentially, as the exact answer says, within 0.2 % (`::test_a_main_gas_that_goes_to_the_ground_decays_exactly`).
- **A trace of water that forms ice.** The sum of vapour and ice stays uniform within 0.1 %, and the scaling adds only the mass that condensed (`::test_only_the_gas_that_condenses_is_filled_up_after_a_step`).
- **Any column.** For random columns, winds, held gases and sources no layer gains mass by transport (`tests/test_mass_flow.py::test_no_layer_gains_mass`).

**Known limit.** A main gas that condenses is not conserved. In a column with 0.1 % of water, half of it cold, eddy mixing with $K_{zz}$ = 10$^8$ cm$^2$/s and ice grains that grow in 10$^5$ s, the sum of vapour and ice changes by 2×10$^{-7}$ in 1 year of model time. With 10 % of water and grains that grow in 10$^3$ s, the column loses 4.4 % of its water in the same time, and the deep mixing ratio falls from 10 % to 9.2 %. Both columns use the settings of `condensing` in `tests/small_column.py`; the second one has `water=0.1` and a grain radius `atm.r_p['H2O_l_s']` of 0.02 cm. For a main gas use [held water](../Explanations/held_water.md).

[^cite-wogan2023]: N. F. Wogan, D. C. Catling, K. J. Zahnle, R. Lupu, *[Origin-of-life Molecules in the Atmosphere after Big Impacts on the Early Earth](https://doi.org/10.3847/PSJ/aced83)*, The Planetary Science Journal, 4, 169, 2023. [SciX](https://scixplorer.org/abs/2023PSJ.....4..169W/abstract).
