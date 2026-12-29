# Water that a climate model rained out

What does VULCAN do with a cloud whose water has already fallen as rain in the climate model?

It can hold the water of the cloud layers at the value of the climate model, from the cloud base to the cold trap. Without this, mixing
carries the deep water back up through the cloud, and the radicals OH, O and H come out wrong. The cold trap is the top of the cloud,
where the least water passes. It is held too, unlike the trap layer of a gas in `fix_species`
([cold trap of a held gas](condensation.md#the-cold-trap-of-a-held-gas)). All other gases stay free, and so does the water below the cloud
and above the trap.

Two rules keep the number of atoms of each element, up to the error described in [the budget](#the-budget). The setting is
[`hold_water_clouds`](../Reference/config.md#condensation-settling), and it is off by default.

## Why the cloud needs a rule

A climate model such as AGNI lowers the water of a cold layer to saturation. The rain falls and evaporates again below the cloud, so
the atmosphere keeps its water. The model of Hu et al. (2012)[^cite-hu2012] treats a planet with an ocean inside the chemistry: it
fixes the water at the surface and lets it condense above saturation (p. 22 of the preprint). VULCAN has its own law for condensation
(Tsai et al. (2021)[^cite-tsai2021], Eqs. 13 and 14 on p. 9; see [condensation and rainout](condensation.md)).

An atmosphere without an ocean has no fixed supply of water. If VULCAN takes the dry layers of the climate model as a start and nothing else,
eddies carry the deep water back up through the cloud. In the [example](#example-an-atmosphere-from-proteus), the water at 1 mbar rises from
0.2 % to 9 % in 3 years. Ultraviolet light acts there, so the radicals OH, O and H and the gases that
react with them come out wrong.

## Rule 1: the layer below the cloud pays

The held layers lose water in two ways: chemistry destroys it, and some of it leaves through the cold trap. The climate model would
replace it with water from below. VULCAN takes the same number of molecules from the layer below the cloud, in the same time step. If
chemistry makes water in the cloud, that layer receives it.

Water also rises through the cloud base by mixing. This vapour condenses and falls back as rain, so it changes nothing. In the sum
over the held layers and the layer below, the flux through the base cancels exactly. The loss of the deep gas therefore does not depend on
the height of the layers.

The dry gas of a held layer can change in a step: chemistry splits and joins molecules, and gas can flow in, for example through the top of
the column. The layer then gets or gives water until its mixing ratio is the start value again. The layer below pays this difference too.

## Rule 2: dry gas mixes by its ratio to the dry gas

VULCAN keeps the total density of each layer fixed. Its eddies mix each gas by its ratio to the total density. In a cloud this law moves
dry gas: there is less water above, so there is more dry gas, and the eddies carry dry gas down while water goes up. Real rain takes
the water back and the dry gas stays where it is.

In the held layers, eddies and molecular diffusion therefore mix each gas $i$ other than water by its ratio to the gas without water:

$$F_i = -(K_{zz} + D_i)\,(n - n_w)\,\frac{\partial}{\partial z}\left(\frac{n_i}{n - n_w}\right) + S_i$$

Here $F_i$ is the upward flux in cm$^{-2}$ s$^{-1}$, $K_{zz}$ the eddy diffusion coefficient and $D_i$ the molecular diffusion
coefficient in cm$^2$/s. $n_i$, $n_w$ and $n$ are the number densities of gas $i$, of water and of all gases in cm$^{-3}$, and $z$ is the
height in cm. $S_i$ is the part of the molecular flux that gravity and the temperature gradient drive
([Equation 2](basic_equations.md#transport-flux)). The rule does not change it, and it is zero without molecular diffusion. The eddy fluxes
of all dry gases add up to zero, so eddies move no dry gas as a whole through an interface of the cloud.

The law follows from two conditions: the total dry gas does not move, and the total density stays constant. The rising vapour then
carries the gas with it, at a speed that exactly balances the dry gas that eddies bring down. The upward flux of vapour, which the rain
brings back, is $1/(1 - x_w)$ times the eddy flux of water, where $x_w = n_w/n$. With 10 % of water this factor is 1.1, with 57 % it is 2.3.

Particles follow the same law, because gas that rises loses water as rain and keeps its dry gas and its particles. Their fall comes
on top. Rain washes out no particles in VULCAN.

## The budget

The column of an element is the number of its atoms above 1 cm$^2$. The two rules only move atoms between layers, so they keep the columns
of H and O to round-off. The run adds up the sizes of the errors that the rules make, and it stops when this sum is larger than 1e-6 of the
largest column so far and larger than a trace of water, 1e-12 of the gas in the cloud. An atmosphere that starts without H can get it through
the bottom. C, N and S are not checked.

The round-off grows with $K_{zz}\,\Delta t/\Delta z^2$, where $\Delta t$ is the time step and $\Delta z$ the thickness of a layer. Long steps, fast
mixing and thin layers make it larger. In a test with 40 layers at 250 K and $K_{zz}$ = 1e9 cm$^2$ s$^{-1}$, a step of 1e11 s added 6e-10 of the
column, and a run with steps of 1e12 s stopped after 247 steps. If long steps stop your run, reduce `dt_max`; its default is 1e18 s.

Chemistry and transport have a round-off error of their own, with and without a cloud. In a hot column it is larger than that of the rules:
in 600 steps of a column of HD 189733 b, the error of the O column adds up to 2e-6 in both cases. The run does not stop for this error. It
gives a warning at the end when the sum for H or O is larger than 1e-4 of the largest column so far.

At the end the run also writes the mean water below the lowest held cloud at the start and at the end to the log, as a warning when it
changed by more than 10 %.

The layer below a cloud can only pay with the water that it has. When a step needs more, the solver repeats it with a shorter time step. The
run stops when the shortest step still needs more. It also stops when the layer is empty at the start of an accurate step and has to pay
more than flows into it. A shorter step does not help then: each one needs less water, until the payment counts as none, and the run would
hardly move. A step is accurate when its truncation error is within `rtol`. For the water below the cloud, the allowed error is larger:
`rtol` times this water, plus the amount that counts as none (see below).

The comparison with the inflow uses the rates at the start of the step. It counts every payment of rule 1: for water that chemistry
destroys, for water that leaves through the trap, and for new dry gas in the cloud.

A layer counts as empty when its water, in molecules per cm$^2$, is below 1e-13 of the gas in the cloud above it. When the layer lacks
less than this for a payment, the run goes on: the cloud gets its water, the layer keeps none, and the budget counts the missing water as
an error.

The first water that flows into a dry column can be so little that the layer below the cloud counts as empty both before and after the
payment. VULCAN then sets this water to zero and counts the loss in the budget. A total loss below the second limit above, 1e-12 of the gas
in the cloud, never stops the run. This has 2 effects in a column that starts dry:

- **Lost water:** while the column has less water than about 1e-12 of the gas in the cloud, the run can lose a large part of it without a stop.
  In a test with 10 layers and an inflow of 1e6 cm$^{-2}$ s$^{-1}$, 17 % of the water was lost after 1.3e6 s. With more water the same loss is
  a small part.
- **Short steps:** with a small `dt_max`, each step brings so little water that VULCAN clears it again and again. In the same
  column with `dt_max = 100` (seconds) and an inflow of 1e10 cm$^{-2}$ s$^{-1}$, the loss reached the limit after 2e4 s and stopped the run. Use a
  larger `dt_max` for such a column.

Three parts of a VULCAN run lie outside this budget:

- **The fixed density:** after each solver step, VULCAN scales each layer back to its fixed density. Rule 1 takes water from the layer below the
  cloud, while the products of the chemistry stay in the cloud. The scaling then replaces some gas of one layer with gas of the other. The error
  is small when chemistry changes little water in the cloud. In the chemistry test of the
  [validation page](../Validation/held_water.md#dry-gas-stays-where-it-is), the columns of H, O and C stay within 1e-4 of their start values.
  Where chemistry destroys water fast, the run does not come to rest. In a test at 1400 K, much hotter than a water cloud, the water of a layer
  still changed by 0.3 % per step after 300 steps of 1e10 s, against 0.005 % or less without a held cloud.
- **A fixed bottom ratio:** a gas in `use_fix_sp_bot` has an outside supply, as from an ocean. If H$_2$O is such a gas and the cloud starts just
  above the lowest layer, this supply pays for the cloud. The run takes a fixed ratio below 1e-13 as no supply and refuses it there.
- **Negative densities:** VULCAN sets a small negative density to zero after each step, with and without a held cloud. This adds atoms. In a
  test with 1e-8 of water below the cloud, molecular diffusion and a loss of water through the top, it replaced 85 % of the loss in each step.
  The run went on although 4 times as much water had left as lay below the cloud at the start.

## Limits

- **Layers:** a cloud holds the layers whose centre lies between the pressures of its base and its trap.
  At the start, the log gives the layers, the pressures in bar and the temperatures of each held cloud. The setting takes
  dyn cm$^{-2}$ (1 bar is 1e6 dyn cm$^{-2}$), so a cloud near 1e-8 bar in the log can mean that its pressures were given in bar.
- **Refused input:** the run stops when a cloud covers no layer, when a pressure is not between 0 and 1e30 dyn cm$^{-2}$, when the pressure
  of the base is below that of the trap, or when the network has no H$_2$O.
  With `ini_mix = 'table'` or `'vulcan_ini'` it also stops when the file has no H2O.
- **Much water:** a cloud with more than 90 % of water in one of its layers, or in the layer below it, stops the run, also when the layer below
  passes this limit during the run. The rain then carries more than 10 times the eddy flux. In almost pure steam the dry gas $n - n_w$ goes to zero, and the flow of steam sets the profile, not mixing.
- **Lowest layer:** a cloud that reaches the lowest layer has no layer below it that can pay. The run warns and does not hold this cloud.
- **Several clouds:** each cloud pays from the layer below it. At least 1 free layer must lie between 2 clouds, else the run stops. This is
  also true above a cloud in the lowest layer, which the run does not hold: rain evaporates in the free gas below a cloud, not in the next cloud.
- **Ions:** the run refuses `use_ion = True` or a network with charged species because charge balance can change the gas density after the water payment.
- **Transport:** molecular diffusion and falling particles work with both rules. The run stops with `use_vm_mol` and with
  a vertical wind (`use_vz`), which would carry water through the cloud.
- **Condensation in VULCAN:** with `use_condense = True`, the run stops when `condense_sp` contains H2O or when `use_relax` or `fix_species` is not
  empty. Other gases can condense. H2O must be a gas, so it cannot be in `non_gas_sp`.
- **Accuracy in time:** the solver sets the held water back to its ratio after each step. Where chemistry changes the number of molecules in
  the cloud, the error of a run then falls only in proportion to the time step (first order), not to its square. To see how much a
  result depends on the step, compare 2 runs with `use_adapt_rtol = False`, the second with half the `rtol`. With the default `True`, VULCAN
  changes `rtol` during a run, between `rtol_min` and `rtol_max`.
- **Molecular diffusion:** the rule mixes each dry gas with $K_{zz} + D_i$, but the rising vapour carries all gases at 1 speed. The rule is
  therefore right only where $K_{zz}$ is far above $D_i$. Without eddies, it puts 52 % too much H$_2$ above a cloud in CO$_2$ in which the
  water falls from 50 % to 1 %. In the [example](#example-an-atmosphere-from-proteus), $D_i$ of H$_2$ is 0.6 % of $K_{zz}$ at the trap. With the
  $K_{zz}$ of the trap, the two would be equal near 7e-6 bar, above the top of that column at 1e-4 bar.
- **Climate coupling:** the run does not start with a climate model (`agni_call_frq` > 0 or a climate hook), because the cloud would move.
- **Only water:** other gases that rained out in the climate model are not held.

## Example: an atmosphere from PROTEUS

The example is a CO$_2$-rich atmosphere from a PROTEUS run, with 2.2 bar and 890 K at the surface and 10.5 % of water. AGNI has rained out a
cloud from 13 to 1.4 mbar. Both runs use `SNCHO_photo_network_2025.txt` and stop just past 1e8 s, before steady state.
Held water takes 3419 steps and free water 11286. The table uses log interpolation in pressure and mixing ratio.

| Mixing ratio at 1 mbar | Water held | Water free |
|---|---|---|
| H$_2$O | 1.93e-3 | 8.99e-2 |
| O | 3.4e-11 | 2.8e-13 |
| OH | 7.2e-15 | 1.1e-14 |
| H | 2.5e-10 | 3.7e-10 |
| SO$_2$ | 1.5e-10 | 1.4e-12 |

![Water and trace gases as a function of pressure with held and free water](../assets/held_water_example.svg#only-light){ width="100%" }
![Water and trace gases as a function of pressure with held and free water](../assets/held_water_example_dark.svg#only-dark){ width="100%" }

**How to read the plot.** The band marks the cloud. Compare held (solid) and free (dashed) profiles with the initial water profile (thick line in a).
At 1 mbar, held water gives about 100 times as much O and SO$_2$ (b).

We perturb the initial densities by up to 1 part in 10$^{12}$ in 5 further runs with held water.
Over all 6 runs (1.00e8 to 1.11e8 s), the spread at 1 mbar is below 0.1 % for H$_2$O,
2 % for O, OH and H, and 5 % for SO$_2$.

Water at 1 mbar falls from 0.199 % to 0.193 % with the cloud held.
Near 1 mbar, chemical loss takes about 180 times as long as eddy mixing over a pressure scale height.
From 0.16 to 0.1 mbar, chemistry consumes water on balance. Eddy diffusion supplies it from below.

**Where this is checked.** The cases on [held water](../Validation/held_water.md) compare the water above the trap with an analytical profile
and check the columns of the dry gases.

[^cite-hu2012]: R. Hu, S. Seager, W. Bains, *[Photochemistry in Terrestrial Exoplanet Atmospheres. I. Photochemistry Model and Benchmark Cases](https://doi.org/10.1088/0004-637x/761/2/166)*, The Astrophysical Journal, 761, 166, 2012. [SciX](https://scixplorer.org/abs/2012ApJ...761..166H/abstract).
[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
