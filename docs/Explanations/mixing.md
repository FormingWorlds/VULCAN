# Mixing on a pressure grid

What does mixing do to a gas when light splits the molecules high up, so that the upper gas is lighter than the lower one?

It makes the mass fraction of each gas uniform, not its mixing ratio by number. The layers of VULCAN lie between fixed pressures, so each layer holds a fixed mass of gas. The gas therefore flows slowly as a whole and brings back the mass that the exchange between the layers moves. The routine [`mass_flow`](../Reference/api/mass_flow.md) adds this flow to each time step. It has no parameter and no setting.

This matters on hot planets with strong ultraviolet light. On HD 189733 b, H$_2$O differs by up to 11 times from a published result at pressures below 1 microbar, see [which results depend on this law](#which-results-depend-on-this-law).

## Why each layer keeps its mass

The pressure at a height is the weight of the gas above 1 cm$^2$. The gas between the pressures $p_1$ and $p_2$ thus has the mass $(p_1 - p_2)/g$ above 1 cm$^2$, where $g$ is the gravity. Chemistry changes molecules but no mass, so the mass of a layer can change only by a flux through its faces. Because the mass is fixed, the net mass flux through each face must be zero. The one exception is gas that leaves the column at the top: the same mass then flows up through every face.

The number of molecules in a layer is not fixed. When H$_2$ splits into 2 H, the layer has more particles, takes more room and stays between the same 2 pressures.

## An example with helium

Take a gas with 85 % of H$_2$ and 15 % of He by number, and split all H$_2$ in the upper half of a column.

- The He in the upper half falls to 8.1 % by number, because there are now more particles.
- Its mass fraction stays 26 %, because a parcel of gas keeps its mass and its atoms when molecules split.

An eddy swaps 2 parcels. Both have the same mass fraction of He, so the swap changes nothing. The right mixing law gives no flux of He here. A law that makes the mixing ratio by number uniform would carry He up until the upper half has nearly twice as much He for each H atom as the lower half. No process in the gas does this.

## The law

The [transport routines](basic_equations.md#transport-flux) compute an upward flux $\Phi_i$ of each gas $i$ in cm$^{-2}$ s$^{-1}$. Its eddy part is $-K_{zz}\,n\,\partial X_i/\partial z$, with the eddy diffusion coefficient $K_{zz}$ in cm$^2$/s, the density $n$ of all gases in cm$^{-3}$, the mixing ratio $X_i = n_i/n$ and the height $z$ in cm. Together these fluxes carry the mass

$$M = \sum_i m_i \Phi_i \tag{1}$$

where $m_i$ is the mass of a molecule in g. For the eddy part this is $-K_{zz}\,n\,\partial \bar m/\partial z$, with the mean mass $\bar m$ of a molecule. It is zero only where the mean molar mass is uniform.

The gas flows back as a whole, with its own mixture. The flux of gas $i$ through a pressure surface is then

$$J_i = \Phi_i - \frac{n_i}{\rho}\left(M - M_\mathrm{top}\right) \tag{2}$$

with the mass density $\rho = \sum_i m_i n_i$ in g cm$^{-3}$ and the mass $M_\mathrm{top}$ in g cm$^{-2}$ s$^{-1}$ that leaves the column at the top. The sum of $m_i J_i$ is $M_\mathrm{top}$ at every height, as it must be. For eddies alone, Eq. (2) is the same as

$$J_i = -K_{zz}\,\rho\,\frac{\partial}{\partial z}\left(\frac{n_i}{\rho}\right) + \frac{n_i}{\rho}\,M_\mathrm{top} \tag{3}$$

So eddies mix $n_i/\rho$, the number of molecules in 1 g of gas. Where the mean molar mass is uniform, this is the usual law for the mixing ratio.

Two other fields, where the main gas also changes, use the same law. Models of flames at constant pressure correct the diffusive fluxes so that they carry no net mass (governing equations of [Cantera](https://cantera.org/dev/reference/onedim/governing-equations.html)). The TIE-GCM model of the upper atmosphere of the Earth, which also has a pressure grid, mixes the mass fraction (High Altitude Observatory (2008)[^cite-observatory2008], Eq. 5.193).

## In a time step

`mass_flow` sums the mass that the transport takes from each layer, from the top down. This sum is the flow through each face. The flow carries the mean mixture of the 2 layers at the face, and it is part of both stages of the [solver step](basic_equations.md#time-integration) and of its matrix.

The run stops when the gas carries more mass up through the lower face of a layer than leaves at the top, by more than 10$^{-12}$ of the mass that moves in this layer and in those above it.

After each step VULCAN sets the density of each layer to $n = p/(k_B T)$, because a layer with more molecules takes more room. At the steady state this changes almost nothing: in the closed columns of the tests less than 10$^{-10}$ per step for steps of at most 10$^{10}$ s. In free steps of 10$^{12}$ to 10$^{13}$ s the round-off of the rates leaves up to 10$^{-8}$. So the steady state does not depend on the length of the steps.

## Layers with a rule of their own

- **Fast flow:** a strong loss at the top can drive a flow that is more than twice as fast as the mixing. The mean mixture would then take gas from a layer that has none of it. The part of the flow above this limit takes the mixture of the layer from which it comes. The limit is also reached where the mean molar mass changes by more than a factor of 3 between 2 neighbouring layers.
- **Fluxes at the bottom:** the surface pressure is fixed. The mass of a flux or a deposition at the [bottom](boundary_conditions.md) therefore leaves or enters through the bottom, with the mixture of the lowest layer.
- **Wind:** a wind that you set with `use_vz` stays as it is. Where it brings more mass into a layer than it takes out, the difference leaves the layer sideways. Where it takes out more, the difference enters sideways. Both carry the mixture of the layer.
- **Fixed ratios at the bottom:** if other gases remain free in the lowest layer, this layer is a [reservoir](boundary_conditions.md#fixed-mixing-ratio), and its mass needs no flow.
- **Gases that VULCAN holds:** the density of a gas in `fix_species` stays fixed after its condensation. It has no part in the balance of its layer, and the other gases keep their own mass there. If only the layers below a cold trap are held, some of the gas mixes up through the trap. The other gases then bring the same mass down into the highest held layer, and the scaling after the step takes it out.
- **Held clouds:** through the layers of a [held cloud](held_water.md) flows only dry gas, because the rain brings back the water.

## Limits

- **Condensation:** gas that condenses leaves the gas phase, and the flow does not replace its mass. VULCAN fills the layer with its own mixture after the step. This is right for a trace gas only, see the [known limit](../Validation/mixing.md#further-checks-without-a-plot) on the validation page. For a main gas such as water at 10 %, use [held water](held_water.md).
- **Long first steps:** the flow follows the state at the start of each stage. While the gas changes fast, the mass of a layer is kept only up to the error of the time step.
- **Sharp jumps between 2 layers:** VULCAN takes the height of a layer from the distances to the centres of its neighbours. Where the density or the mean molar mass changes much from one layer to the next, this is not exactly the height that holds the mass $\Delta p/g$. A closed column that starts with 80 % of He in the lowest fortieth of its layers and 5 % above ends with 6 % too much He on 40 layers and with 1 % too much on 160 layers. Use more layers where a profile is steep.
- **Particles:** they have no part in the pressure. The flow of the gas carries them along.

## Which results depend on this law

The law matters where the mean molar mass changes with height and mixing is weak enough to let it change.

- **HD 189733 b:** ultraviolet light turns H$_2$ into H at the top, and the mean molar mass halves. Codes that mix the mixing ratio by number get other abundances there. Compared with the table of Tsai et al. (2021)[^cite-tsai2021], NH$_3$ is up to 3.4 times higher between 1 mbar and 1 microbar, and H$_2$O up to 11 times higher below 1 microbar. At pressures above 1 mbar each main gas agrees within 7 %, see [the validation page](../Validation/hd189733b.md).
- **Atmospheres with strong mixing or little light:** the mean molar mass is uniform and the 2 laws give the same result.

!!! note "Open point"
    Woitke et al. (2022)[^cite-woitke2022] use the law with the mixing ratio by number for discs around young stars. Their footnote 2 raises the question of a changing mean molar mass, and in their Section 2.3.1 the abundances of the elements then change with height. The 2 laws exclude each other. We know of no measurement that decides between them for a planet.

**Where this is checked.** [Mixing where the mean molar mass changes](../Validation/mixing.md) and [HD 189733 b](../Validation/hd189733b.md). To see the law at work, follow the [tutorial](../Tutorials/mixing.md).

[^cite-observatory2008]: High Altitude Observatory, *[TIEGCM V1.8 Model Description Draft](https://fpi.hao.ucar.edu/hao/aim3/emery/mackjr/tiegcm_trunk/doc/description/get_documents/tiegcm_modeldes_17june09_MH.pdf)*, National Center for Atmospheric Research, Boulder, 2008.
[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
[^cite-woitke2022]: P. Woitke, A. M. Arabhavi, I. Kamp, W.-F. Thi, *[Mixing and diffusion in protoplanetary disc chemistry](https://doi.org/10.1051/0004-6361/202244554)*, Astronomy & Astrophysics, 668, A164, 2022.
