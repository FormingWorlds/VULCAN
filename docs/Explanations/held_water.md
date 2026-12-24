# Water that a climate model rained out

What does VULCAN do with a cloud whose water has already fallen as rain in the climate model?

It can hold the water of the cloud layers at the value of the climate model, from the cloud base to the cold trap. The cold trap
is the top of the cloud, where the least water passes. All other gases stay free, and so does the water below the cloud and above
the trap. Two rules make sure that no H, O, C, N or S appears or disappears. The setting is
[`hold_water_clouds`](../Reference/config.md#condensation-settling), and it is off by default.

## Why the cloud needs a rule

A climate model such as AGNI lowers the water of a cold layer to saturation. The rain falls and evaporates again below the cloud, so
the column keeps its water. Photochemical models of planets with an ocean do this inside the chemistry: they fix the water at the
surface and let it condense above saturation (Hu et al. (2012)[^cite-hu2012], p. 22 of the preprint). VULCAN has its own law
for that (Tsai et al. (2021)[^cite-tsai2021], Eqs. 13 and 14 on p. 9; see [condensation and rainout](condensation.md)).

A column without an ocean has no fixed supply of water. If VULCAN takes the dry layers of the climate model as a start and nothing else,
eddies carry the deep water back up through the cloud. In the example column at the end of this page, the water at 1 mbar rises from
0.2 % to 9 % in 3 years. Ultraviolet light acts there, so the radicals OH, O and H and the gases that
react with them come out wrong.

## Rule 1: the layer below the cloud pays

The held layers lose water in two ways: chemistry destroys it, and some of it leaves through the cold trap. The climate model would
replace it with water from below. VULCAN takes the same number of molecules from the layer below the cloud, in the same time step. If
chemistry makes water in the cloud, that layer receives it.

Water also rises through the cloud base by mixing. This vapour condenses and falls back as rain, so it changes nothing. In the sum
over the held layers and the layer below, the flux through the base cancels exactly. The loss of the deep gas therefore does not depend on
the height of the layers.

The code uses one operation for this rule. It adds the change of the held layers to the layer below, each weighted by its height, and
sets the held rows to zero. The same operation acts on the tendency and on the matrix of the solver.

## Rule 2: dry gas mixes by its ratio to the dry gas

VULCAN keeps the total density of each layer fixed. Its eddies mix each gas by its ratio to the total density. In a cloud this law moves
dry gas: there is less water above, so there is more dry gas, and the eddies carry dry gas down while water goes up. Real rain takes
the water back and the dry gas stays where it is.

In the held layers, each gas $i$ other than water therefore mixes by its ratio to the gas without water:

$$F_i = -(K_{zz} + D_i)\,(n - n_w)\,\frac{\partial}{\partial z}\left(\frac{n_i}{n - n_w}\right)$$

Here $F_i$ is the upward flux in cm$^{-2}$ s$^{-1}$, $K_{zz}$ the eddy diffusion coefficient and $D_i$ the molecular diffusion
coefficient in cm$^2$/s. $n_i$, $n_w$ and $n$ are the number densities of gas $i$, of water and of all gases in cm$^{-3}$, and $z$ is the
height in cm. The eddy fluxes of all dry gases add up to zero, so eddies change no density.

The law follows from two conditions: the total dry gas does not move, and the total density stays constant. The rising vapour then
carries the gas with it, at a speed that exactly balances the dry gas that eddies bring down. The upward flux of vapour, which the rain
brings back, is $1/(1 - x_w)$ times the eddy flux of water, where $x_w = n_w/n$. With 10 % of water this factor is 1.1, with 57 % it is 2.3.

## The budget

Each solver step closes the columns of H and O to round-off. The run adds up what is left over, and it stops with an error when this
sum is larger than 1e-6 of the column. At the end it writes how much the water below the lowest cloud has changed, as a warning when
the change is above 10 %.

One step of VULCAN lies outside this budget. After each solver step, VULCAN scales each layer back to its fixed density. Rain takes molecules
from the layer below the cloud and chemistry leaves them in the cloud, so this step replaces some gas of one layer with gas of the
other. The error is small when chemistry changes little water in the cloud. It is the reason why the columns of a run agree to 1e-4
and not to 1e-6.

## Limits

- **Much water:** a cloud with more than 90 % of water in one of its layers, or in the layer below it, stops the run. The rain then carries more
  than 10 times the eddy flux. In almost pure steam the dry gas $n - n_w$ goes to zero, and the flow of steam sets the profile, not mixing.
- **Lowest layer:** a cloud that reaches the lowest layer has no layer below it that can pay. The run warns and does not hold this cloud.
- **Several clouds:** each cloud pays from the layer below it. At least 1 free layer must lie between 2 clouds, else the run stops.
- **Transport:** molecular diffusion and falling particles work with both rules. The run stops with `use_vm_mol` and with
  a vertical wind (`use_vz`), which would carry water through the cloud.
- **Condensation in VULCAN:** the run stops when `condense_sp` contains H2O, or when `fix_species` holds a gas. Other gases can condense.
- **Climate coupling:** the run stops when a climate model changes the temperature during the run, because the cloud would move.
- **Only water:** other gases that rained out in the climate model are not held.

## What it changes

The example is a CO$_2$-rich atmosphere from a PROTEUS run, with 2.2 bar and 890 K at the surface and 10.5 % of water. AGNI has rained out a
cloud from 13 to 1.4 mbar. Both runs start from this gas and last 1e8 s with the network `SNCHO_photo_network_2025.txt`.

| Mixing ratio at 1 mbar | Water held | Water free |
|---|---|---|
| H$_2$O | 0.188 % | 8.75 % |
| O | 3.6e-11 | 3.3e-13 |
| OH | 7.3e-15 | 1.1e-14 |
| H | 2.5e-10 | 3.9e-10 |
| SO$_2$ | 1.2e-9 | 2.2e-12 |
| Time steps of the run | 3352 | 17089 |

AGNI leaves 0.199 % of water at 1 mbar, and the run with held water ends at 0.188 %. Light does not destroy this water at 1 mbar: mixing
replaces it there about 180 times faster than chemistry uses it. Photochemistry uses water in the top layers, from 0.16 to 0.1 mbar, and the
flux that feeds these layers needs a gradient. The law of the
[validation case](../Validation/held_water.md#water-above-the-cold-trap-follows-the-diffusion-equation) gives the water of the run at 0.92 mbar
to 0.1 % when it takes this flux.

**Where this is checked.** The cases on [held water](../Validation/held_water.md) compare the water above the trap with an analytical profile
and check the columns of the dry gases.

[^cite-hu2012]: R. Hu, S. Seager, W. Bains, *[Photochemistry in Terrestrial Exoplanet Atmospheres. I. Photochemistry Model and Benchmark Cases](https://doi.org/10.1088/0004-637x/761/2/166)*, The Astrophysical Journal, 761, 166, 2012. [SciX](https://scixplorer.org/abs/2012ApJ...761..166H/abstract).
[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
