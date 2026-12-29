# Held water in a cloud

## What this page checks

A climate model can rain out the water of a cold cloud. VULCAN then [holds the water of these layers](../Explanations/held_water.md) and must keep
the molecules in the column. Validation here means that we run the solver on columns whose answer follows from an equation, and
compare. If this part were wrong, a PROTEUS run would have too much or too little water in the upper atmosphere, where light makes the
radicals OH, O and H from it. Each case below says why it exists, what it tests, how we know the right answer and why it matters. A plot and
a box with the test details follow.

## The column of both cases

Both cases use the full solver on a column without chemistry. It has 40 layers from 1 bar to 0.3 mbar at 250 K, with a mixing coefficient $K_{zz}$ of
1e7 cm$^2$/s. The dry gas is CO and C$_2$H$_4$, 2 gases of nearly the same mass (28.01 and 28.05 g/mol). There is 10 % of water below the cloud, which falls to 0.24 % at the
cold trap. The [overview](index.md) lists all cases.

## Water above the cold trap follows the diffusion equation

**Why this check exists.** The gas above the cloud gets its water only through the cold trap. If the code held the top of the
cloud 1 layer too low or too high, or did not hold the cloud, the whole upper atmosphere would have the wrong water.

**What it tests.** Water leaves through the top of the column at a constant flux $F$ = 1.5e14 molecules per cm$^2$ and s, as if light destroyed it
there. The run starts with 2 times too much water above the trap and lasts 1e8 s, about 3 years. The mixing ratio $x$ must then follow

$$x(p) = x_\text{trap} - \frac{F\,H\,k_B T}{K_{zz}}\left(\frac{1}{p} - \frac{1}{p_\text{trap}}\right)$$

Here $p$ is the pressure in dyn/cm$^2$, $H$ the scale height in cm, $T$ the temperature in K and $k_B$ the Boltzmann constant. The index "trap" marks
the cold trap. The test takes $x_\text{trap}$ and $p_\text{trap}$ from the layer that the cloud in the settings marks as the cold trap, not from the layers that the solver holds.

**How we know the right answer.** In a steady state the same flux passes every height, so $K_{zz}\,n\,\mathrm{d}x/\mathrm{d}z = -F$, with $n = p/(k_B T)$. In a
column with one temperature, $p$ falls as $\exp(-z/H)$ with the height $z$. The integral from the trap upwards gives the formula.

**Why it matters.** The water above the trap sets how much OH, O and H the light can make.

![Water in the column with a held cloud, against the analytical profile and against 3 wrong clouds](../assets/validation/held_water_above_the_trap.svg#only-light){ width="80%" }
![Water in the column with a held cloud, against the analytical profile and against 3 wrong clouds](../assets/validation/held_water_above_the_trap_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the mixing ratio of water, the vertical axis the pressure in bar. The thin grey lines are the base and
the trap of the cloud. The wide grey line is the formula. The line with dots is the run, and it must lie on the wide line. The broken lines are
2 runs whose cold trap is 1 layer too low or too high, with the same cloud base, and a run that holds nothing. They must miss the formula by
more than 10 %.

??? info "Test details"
    - Reference: the steady solution of the diffusion equation in an isothermal column with a constant flux
    - Tolerance: 1 % in each layer from the trap to the top; the held layers keep their start values to 1e-6; the formula at the top is below 0.6 times its value at the trap; the 3 wrong clouds are more than 10 % above the formula in each layer above the trap
    - Test id: `tests/test_water_hold.py::test_water_above_the_trap_falls_by_the_flux_that_leaves_the_column`
    - Command: `pytest tests/test_water_hold.py::test_water_above_the_trap_falls_by_the_flux_that_leaves_the_column` (add `--validation-plots` to write the plot pair)
    - Related tests in the same file:
        - `test_water_climbs_past_two_clouds_and_the_deep_gas_pays`: the same law above each of 2 clouds, to 1 %
        - `test_the_loss_of_the_deep_water_does_not_depend_on_the_layers`: the deep gas loses the same water with 20, 40 and 80 layers, to 2 %
        - `test_a_column_with_57_percent_of_water_keeps_its_budget`: steam-rich gas

## Dry gas stays where it is

**Why this check exists.** Without a special mixing law, eddies carry dry gas down out of the cloud, because the gas below it has more water. The
step back to a fixed density then removes water from the layers below the cloud. A user would see the deep atmosphere dry out for no physical reason.

**What it tests.** The column has the same ratio of CO to C$_2$H$_4$ in each layer, and nothing enters or leaves. After 1e8 s it must be the same as at
the start. The test runs with steps of up to 3e6 s and up to 3e7 s, because an error of this kind depends on the time step.

**How we know the right answer.** Nothing is out of balance: the 2 dry gases are already mixed, and the vapour that rises falls back as rain. Mass balance
alone gives the answer.

**Why it matters.** The columns of the elements are an input of the climate model. A numerical loss of water would change the planet.

![Water in each layer after 1e8 s over its start value, with and without the mixing law for dry gas](../assets/validation/held_water_dry_columns.svg#only-light){ width="80%" }
![Water in each layer after 1e8 s over its start value, with and without the mixing law for dry gas](../assets/validation/held_water_dry_columns_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the mixing ratio of water after 1e8 s divided by its start value, the vertical axis the pressure in bar.
The thin grey lines are the base and the trap of the cloud. The 2 lines at 1, one solid with circles and one dashed with squares, are the runs with
the 2 step limits. They lie on each other, as they must. The dash-dot line is a run that holds the water but mixes the dry gas by its ratio to
all gas. It loses water below the cloud.

**Known limit.** VULCAN scales each layer back to its fixed density after each solver step, and the budget of the held water does not cover this.
With chemistry in the cloud, `test_the_columns_keep_every_element_with_chemistry` therefore asks for 1e-4 in the columns of H, O and C, not for
round-off. The H column changes by 4e-5 there.

??? info "Test details"
    - Reference: mass balance in a closed column whose dry gas is already mixed
    - Tolerance: 1e-3 for the columns of water and of both dry gases, for the ratio of the dry gases and for the water in each layer; without the mixing law the water column falls by more than 5 % and the dry columns rise by more than 0.5 %
    - Test id: `tests/test_water_hold.py::test_a_held_cloud_keeps_the_columns_and_the_ratios_of_the_dry_gases`
    - Command: `pytest tests/test_water_hold.py::test_a_held_cloud_keeps_the_columns_and_the_ratios_of_the_dry_gases` (add `--validation-plots` to write the plot pair)
    - Related tests in the same file:
        - `test_held_water_moves_no_atom_out_of_the_column`: the 2 rules add no H, O or C to the rates of change of the column, to 1e-12, for each form of the transport; no time step is taken
        - `test_the_matrix_is_the_derivative_of_the_tendency`: the solver matrix against central differences
        - `test_the_columns_keep_every_element_with_chemistry`: H, O and C in a run where chemistry destroys more than 10 % of the water, to 1e-4; the held ratios after each step, to 1e-12
        - `test_a_step_that_overdraws_the_layer_below_is_repeated`: the layer below pays no more water than it has
        - `test_a_particle_in_the_cloud_mixes_like_a_dry_gas_and_falls`: the flux of a particle in the cloud is its fall alone when its ratio to the dry gas is the same in all layers
