# Mixing on a pressure grid

What does mixing do to a gas when light splits the molecules high up, so that the upper gas is lighter than the lower one?

It makes the mass fraction of each gas uniform, that is, the share of this gas in the mass. It does not make the mixing ratio uniform, the share in the number of molecules. The layers of VULCAN lie between fixed pressures, so each layer holds a fixed mass of gas. The gas therefore flows slowly as a whole and brings back the mass that the exchange between the layers moves. The routine [`mass_flow`](../Reference/api/mass_flow.md) adds this flow to each time step. It has no parameter and no setting.

This matters on hot planets with strong ultraviolet light. On HD 189733 b, VULCAN gives up to 11 times more H$_2$O at pressures below 1 microbar than a published result that mixes by number, see [which results depend on this law](#which-results-depend-on-this-law).

## Why each layer keeps its mass

The pressure at a height is the weight of the gas above 1 cm$^2$. The gas between the pressures $p_1$ and $p_2$ thus has the mass $(p_1 - p_2)/g$ above 1 cm$^2$, where $g$ is the gravity. Chemistry changes molecules but no mass, so the mass of a layer can change only by a flux through its faces. Because the mass is fixed, the net mass flux through each face must be zero. The one exception is gas that leaves the column at the top: the same mass then flows up through every face.

The number of molecules in a layer is not fixed. When H$_2$ splits into 2 H, the layer has more particles, takes more room and stays between the same 2 pressures.

## An example with helium

Take a gas with 85 % of H$_2$ and 15 % of He by number, and split all H$_2$ in the upper half of a column.

- The He in the upper half falls to 8.1 % by number, because there are now more particles.
- Its mass fraction stays 26 %, because a parcel of gas keeps its mass and its atoms when molecules split.

An eddy swaps 2 parcels. Both have the same mass fraction of He, so the swap changes nothing. The right mixing law gives no flux of He here. A law that makes the mixing ratio by number uniform would carry He up until the upper half has nearly twice as much He for each H atom as the lower half. No process in the gas does this.

## The law

The [transport routines](basic_equations.md#transport-flux) compute an upward flux of each gas $i$ in cm$^{-2}$ s$^{-1}$. Let $\Phi_i$ be this flux without the wind. Its eddy part is $-K_{zz}\,n\,\partial X_i/\partial z$, with the eddy diffusion coefficient $K_{zz}$ in cm$^2$/s, the density $n$ of all gases in cm$^{-3}$, the mixing ratio $X_i = n_i/n$ and the height $z$ in cm. Together these fluxes carry the mass

$$M = \sum_i m_i \Phi_i \tag{1}$$

where $m_i$ is the mass of a molecule in g. For the eddy part this is $-K_{zz}\,n\,\partial \bar m/\partial z$, with the mean mass $\bar m$ of a molecule. It is zero only where $\bar m$ is uniform.

The gas flows back as a whole, with its own mixture. The flux of gas $i$ through a pressure surface is then

$$J_i = \Phi_i - \frac{n_i}{\rho}\left(M - M_\mathrm{top}\right) \tag{2}$$

with the mass density $\rho = \sum_i m_i n_i$ in g cm$^{-3}$ and the mass $M_\mathrm{top}$ in g cm$^{-2}$ s$^{-1}$ that leaves the column at the top. The sum of $m_i J_i$ is $M_\mathrm{top}$ at every height, as it must be. A wind that you set with `use_vz` comes on top of $J_i$ and stays as it is. For eddies alone, Eq. (2) is the same as

$$J_i = -K_{zz}\,\rho\,\frac{\partial}{\partial z}\left(\frac{n_i}{\rho}\right) + \frac{n_i}{\rho}\,M_\mathrm{top} \tag{3}$$

So eddies mix $n_i/\rho$, the number of molecules in 1 g of gas. Where the mean molar mass is uniform, this is the usual law for the mixing ratio.

Two other fields, where the main gas also changes, use the same law. Models of flames at constant pressure correct the diffusive fluxes so that they carry no net mass (governing equations of [Cantera](https://cantera.org/dev/reference/onedim/governing-equations.html)). The TIE-GCM model of the upper atmosphere of the Earth, which also has a pressure grid, mixes the mass fraction (High Altitude Observatory (2008)[^cite-observatory2008], Eq. 5.193).

## In a time step

`mass_flow` sums the mass that the transport takes from each layer, from the top down. This sum is the flow through each face, the pressure surface between 2 layers. The flow carries the mean mixture of the 2 layers at the face. It is part of both stages of the [solver step](basic_equations.md#time-integration) and of its matrix.

As a check, the run stops when the mass above the lower face of a layer would change by more than 10$^{-12}$ of the mass that moves in this layer and in those above it. The loss at the top does not count as such a change.

After each step VULCAN sets the density of each layer to $n = p/(k_B T)$, because a layer with more molecules takes more room. Here $p$ is the pressure, $k_B$ the Boltzmann constant and $T$ the temperature. This is the scaling after a step. At the steady state it changes almost nothing, so the steady state does not depend on the length of the steps ([measured values](../Validation/mixing.md#further-checks-without-a-plot)).

## Layers with a rule of their own

- **Fast flow:** a strong loss at the top can drive a flow that is more than twice as fast as the mixing. The mean mixture would then take gas from a layer that has none of it. The part of the flow above this limit takes the mixture of the layer from which it comes. The limit is also reached where the mean molar mass changes by more than a factor of 3 between 2 neighbouring layers.
- **Fluxes at the bottom:** the surface pressure is fixed. The mass of a flux or a deposition at the [bottom](boundary_conditions.md) therefore leaves or enters through the bottom, with the mixture of the lowest layer.
- **Fixed ratios at the bottom:** the lowest layer is a [reservoir](boundary_conditions.md#fixed-mixing-ratio) if its fixed ratios add up to less than 0.999 and other gases are free. The free gases then enter or leave through the bottom so that their number of molecules stays. In all other cases the layer keeps its mass like the layers above.
- **Wind:** a wind that you set with `use_vz` stays as it is. Where it brings more mass into a layer than it takes out, the difference leaves the layer sideways. Where it takes out more, the difference enters sideways. Both carry the mixture of the layer.

### Layers in which gas condenses or is held

- **Gas that condenses:** the condensate has no part in the pressure, so new gas replaces the mass that condenses. It enters sideways within the step, with the mixture of the layer. Where condensate evaporates, the same mass leaves. With the relaxation scheme (`use_relax`) VULCAN moves the gas after the step, and the scaling fills the layer.
- **Gases that VULCAN holds:** after condensation, VULCAN can hold the density of each gas in `fix_species` fixed. Such a gas has no part in the balance of its layer, and the other gases keep their own mass there. Mass that reactions move between the held gas and the others leaves or enters sideways, with the mixture of the other gases. With `fix_species_from_coldtrap_lev`, only the layers below the [cold trap](condensation.md#the-cold-trap-of-a-held-gas) are held. Some of the gas then mixes up through the trap. The other gases bring the same mass down into the highest held layer, and the scaling after the step takes it out.
- **Held clouds:** through the layers of a [held cloud](held_water.md) flows only dry gas, because the rain brings back the water.

## Limits

- **A main gas that condenses:** the gas that replaces the condensed mass has the mixture of the layer, so it brings some of the condensing gas with it. The column gains this amount. For a trace gas it is small. For a main gas such as water at 10 %, use [held water](held_water.md) ([measured size](../Validation/mixing.md#known-limit-a-main-gas-that-condenses)).
- **Long first steps:** the flow follows the state at the start of each stage. While the gas changes fast, the mass of a layer is kept only up to the error of the time step.
- **Sharp jumps between 2 layers:** VULCAN takes the height of a layer from the distances to the centres of its neighbours. Where the density or the mean molar mass changes much from one layer to the next, this is not exactly the height that holds the mass $\Delta p/g$. Use more layers where a profile is steep ([measured size](../Validation/mixing.md#known-limit-a-sharp-jump-between-2-layers)).
- **Particles:** they have no part in the pressure. The flow of the gas carries them along.

## Which results depend on this law

The law matters where the mean molar mass changes with height and mixing is weak enough to let it change.

- **HD 189733 b:** ultraviolet light turns H$_2$ into H at the top, and the mean molar mass halves. Codes that mix the mixing ratio by number get other abundances there. Compared with the table of Tsai et al. (2021)[^cite-tsai2021], NH$_3$ is up to 3.4 times higher between 1 mbar and 1 microbar, and H$_2$O up to 11 times higher below 1 microbar. At pressures above 1 mbar each compared gas agrees within 7 %, see [the validation page](../Validation/hd189733b.md).
- **Atmospheres with strong mixing or little light:** the mean molar mass is uniform and the 2 laws give the same result.

!!! note "Open point"
    Woitke et al. (2022)[^cite-woitke2022] use the law with the mixing ratio by number for discs around young stars. Their footnote 2 raises the question of a changing mean molar mass, and in their Section 2.3.1 the abundances of the elements then change with height. The 2 laws exclude each other. We know of no measurement that decides between them for a planet.

**Where this is checked.** [Mixing where the mean molar mass changes](../Validation/mixing.md) and [HD 189733 b](../Validation/hd189733b.md). To see the law at work, follow the [tutorial](../Tutorials/mixing.md).

[^cite-observatory2008]: High Altitude Observatory, *[TIEGCM V1.8 Model Description Draft](https://fpi.hao.ucar.edu/hao/aim3/emery/mackjr/tiegcm_trunk/doc/description/get_documents/tiegcm_modeldes_17june09_MH.pdf)*, National Center for Atmospheric Research, Boulder, 2008.
[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
[^cite-woitke2022]: P. Woitke, A. M. Arabhavi, I. Kamp, W.-F. Thi, *[Mixing and diffusion in protoplanetary disc chemistry](https://doi.org/10.1051/0004-6361/202244554)*, Astronomy & Astrophysics, 668, A164, 2022. [SciX](https://scixplorer.org/abs/2022A%26A...668A.164W/abstract).
