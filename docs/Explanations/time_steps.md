# Time steps and the linear solve

How does VULCAN make sure that each gas is right after a time step, also a gas with 1 molecule per cm$^3$ in air of 10$^{21}$ molecules per cm$^3$?

Each step solves 2 linear systems. VULCAN solves them in a way that gives each gas an error that is small compared with its own density, and then it checks the result. A step counts only when the solve is accurate, the time step is short enough, and the column keeps the atoms of each element. If a test fails, VULCAN goes back and takes a shorter step.

The method itself, with its 2 stages, is on the page [basic equations](basic_equations.md#time-integration).

## Why a rare gas needs a special solve

A step solves $A\,x = b$. The matrix $A = I/(\gamma\,\Delta t) - J$ of Eq. (6) in [basic equations](basic_equations.md#time-integration) has a row and a column for each gas in each layer. $I$ is the unit matrix, $\Delta t$ the time step in s, $\gamma = 1 + 1/\sqrt{2}$, and $J$ the Jacobian in s$^{-1}$: how the net production of one gas changes with the density of another. The unknown $x$ is the change of each density in cm$^{-3}$.

The computer solves this system by elimination: it divides by one entry of the matrix after the other. These entries are the pivots. The usual rule takes the largest entry of a column as the pivot and exchanges rows to get it. That rule compares entries that belong to different gases. In a deep, hot layer one row holds rates of water, with 10$^{21}$ molecules per cm$^3$, and another row those of HC$_3$N, with about 1 molecule per cm$^3$. Numbers in the computer have 16 digits. The round-off of the water rates is then larger than the whole density of HC$_3$N, and each exchange can carry it into the row of HC$_3$N.

## How VULCAN solves the system

VULCAN takes the entries on the diagonal of the matrix as pivots and exchanges no rows. The size of such a pivot belongs to the gas itself. If all densities of one gas had another unit, each step of the elimination would scale with it, so the error of a gas follows its own density.

Without the exchange a pivot can be small by accident, and a division by a small number loses digits. VULCAN repairs this with one correction. It inserts the solution into the equations, solves the same system again for what is left over, and adds the result. Higham (1991)[^cite-higham1991] shows that one such correction brings the error of each equation down to round-off if the first solution is not too poor.

**Example.** The [first case](../Validation/rare_gases.md#a-rare-gas-in-steam-has-the-exact-solution) of the validation page replays a stored system for a layer at 65 bar with 57 % water and a step of 100 s. With row exchange, the error for one gas is about 2600 times its density of 0.14 molecules per cm$^3$. With the diagonal as pivots, the error of every gas is below 10$^{-9}$ of its density.

## How the solve is checked

No theorem rules out a small pivot, so VULCAN checks every solution. It computes for the equation of each gas in each layer how well the 2 sides agree, compared with the largest terms in that equation:

$$r_{\text{k}} = \frac{\left|b - A x\right|_{\text{k}}}{\left(|A|\,|x| + |b| + a\right)_{\text{k}}} \tag{1}$$

Here k numbers the equations, $|A|$ holds the absolute values of the entries, and $a$ is the term that a density of `atol` (0.1 cm$^{-3}$) would give. Terms below $a$ do not matter for the result.

- $r_{\text{k}}$ at most 10$^{-12}$ for all equations: the solution counts.
- Larger: VULCAN solves the system again with row exchange, keeps that solution if it passes the same test, and writes a warning.
- Both too large: the step is refused, and VULCAN tries again with half the time step.

With a [held cloud](held_water.md), the equation of the layer below the cloud has terms from all held layers. They are part of the check.

The output file counts the last 2 cases as `linear_solve_repeats` and `steps_refused_by_solve`. Both are 0 in all columns of the [validation page](../Validation/rare_gases.md).

A held cloud adds a small matrix to the solve for the water payment. VULCAN refuses the solution if the estimated relative error from forming that matrix exceeds $10^{-6}$, even if the residual is small.

## How the atoms are counted

Chemistry moves atoms between gases and mixing moves gases between layers, but the number of atoms of an element in a closed column stays the same. VULCAN uses this as a test of each step. It counts the atoms of element a above 1 cm$^2$ of the surface:

$$C_{\text{a}} = \sum_{\text{j}} w_{\text{j}} \sum_{\text{i}} N_{\text{a,i}}\, n_{\text{i,j}} \tag{2}$$

$n_{\text{i,j}}$ is the density of gas i in layer j in cm$^{-3}$, $N_{\text{a,i}}$ the number of atoms of element a in one molecule, and $w_{\text{j}}$ the height in cm that the [transport equations](basic_equations.md#the-molecular-flux-at-an-interface) give layer j. These heights matter: when gas moves from a thin layer to a thick one, its density changes by different amounts in the 2 layers, and only the sum with the heights stays the same.

Atoms that enter or leave through the 2 ends of the column are booked separately. These are the fluxes at the bottom and the top, deposition, escape, and a surface that holds the mixing ratio of a gas. The rest of the change is an error, and VULCAN divides it by $C_{\text{a}}$ plus the atoms of a gas with the density `atol`. The added term lets a column run that has no atoms of an element. While VULCAN holds a gas after its condensation (`fix_species`), this gas supplies atoms, or takes them. A change of its elements below 10 % per step then counts as such a supply, and a larger one as an error.

## How many atoms a step can lose

A correct solve also loses some atoms. The production and loss rates of a gas nearly cancel, and only the term $I/(\gamma\,\Delta t)$ of the matrix holds the atoms. A long step makes this term small compared with the rates, so the round-off of the rates weighs more. In the run of [HD 189733 b](../Validation/hd189733b.md) a step of 5×10$^3$ s loses about 6×10$^{-10}$ of the atoms, and a step of 10$^8$ s about 7×10$^{-6}$.

The limit is `loss_eps`, 10$^{-6}$ of the atoms per step. It also sets the length of the next step: a step that loses 4 times less than the limit lets the next one grow by at most $0.9\sqrt{4} = 1.8$, in the same way as the error of the time step does. The output variable `atom_loss` adds up all steps of the run.

## What happens to a step

Before it builds the network, VULCAN checks that both `rtol` and `loss_eps` are finite positive numbers.

After each step VULCAN sets negative densities to 0, except those of the electrons below. Then it repeats the step with half the time step if one of these is true:

- **The linear solve** was refused.
- **A held cloud** has a layer at a mixing interface without a finite positive dry gas density at the second stage.
- **A layer** has no gas, or a density, a gas total or a mixing ratio is not finite.
- **The error of the time step** is above `rtol`.
- **The atoms** of an element changed by `loss_eps` or more. This includes the atoms that appear when a negative density becomes 0.
- **The layer below a held cloud** (`hold_water_clouds`) has less water than it must pay, see [the budget](held_water.md#the-budget).
- **The electrons** (`use_ion`) got a density below `nega_cut`, -1 cm$^{-3}$, because the step made too few positive ions.

The repeated step starts again from the densities and mixing ratios before it.

At `dt_min` VULCAN keeps the step with a warning only if the sole failure is a finite truncation error above `rtol`. In all other cases it stops.

## Light and layer heights

The rate of a photolysis reaction depends on the light in a layer, and the light depends on the gases above it. The height of a layer depends on the mean molar mass of its gas. VULCAN renews both after each step (`ini_update_photo_frq`, `final_update_photo_frq` and `update_frq` are 1).

A larger number saves some time per step, but it counts steps, not seconds. Near the steady state one step can last 10$^6$ s, so 100 steps with the same light can be longer than the whole evolution before. The run then ends in a state that belongs to old light.

## When to distrust a result

- **A density below `atol`** (0.1 cm$^{-3}$) has no guaranteed accuracy.
- **A gas that holds less than 10$^{-6}$ of the atoms of each of its elements** can become 0 in a step that counts, because the limit is on the atoms of the element. The next steps form it again. All atoms that a run gained this way are part of `atom_loss`.
- **A surface with fixed gases** (`use_fix_sp_bot`). VULCAN does not test the error of the time step in the lowest layer. Compare with a run with a small `dt_max` when this layer matters.
- **`atom_loss` above 10$^{-4}$** for an element means that the run took many steps after its steady state. Look at the time and the number of steps.
- **The run ended at a limit** (`end_case` 2, 3 or 4): it has no steady state.
- **A gas swings.** In some cold columns the sulfur gases rise and fall for a very long time. Long steps can damp such a swing. To test a steady state, start again from it with short steps (`dt_max` = 10$^3$ s) and see if it stays.
- **Condensation with long steps** (`use_condense`). VULCAN holds the condensation rates constant during each step. Where water condenses within seconds, long steps make it swing around saturation. Consider the layer at 8.60 mbar in a 3000 s test on the stored default column. From 500 s onwards, the water vapour ranges from 0.22 to 1.94 times saturation. The first deviation above 10 % in this interval occurs on a step of 17.7 s. With `dt_max` = 1 s it stays between 1.020 and 1.023 times saturation.
- **Gas above a cold cloud with long steps.** VULCAN omits the gases in `condense_sp` from the step error in every layer, even above a cloud. When the steps become longer than the time in which the gas mixes over a layer, $\Delta z^2/K_{zz}$, with $\Delta z$ the thickness of the layer and $K_{zz}$ the eddy diffusion coefficient, the gas above the cold trap can fall to 0, and the run still counts as steady. In the [cold steam column](../Validation/saturation.md#a-cold-steam-column-has-the-water-of-agni) this happens with free steps. The test uses `dt_max` = 5 $\times$ 10$^5$ s, 1/15 of the shortest of these times. Compare the gas profiles above the cold trap with a second run with a smaller `dt_max`.
- **Hot planets with strong ultraviolet light.** After each step VULCAN sets the total density of each layer back to its hydrostatic value. In the upper atmosphere of HD 189733 b the end state then depends on the length of the steps, see the known limit on the page [HD 189733 b](../Validation/hd189733b.md).

**Where this is checked.** [Rare gases and long runs](../Validation/rare_gases.md) and [HD 189733 b](../Validation/hd189733b.md).

[^cite-higham1991]: N. J. Higham, *[Iterative refinement enhances the stability of QR factorization methods for solving linear equations](https://doi.org/10.1007/BF01933262)*, BIT Numerical Mathematics, 31, 447-468, 1991.
