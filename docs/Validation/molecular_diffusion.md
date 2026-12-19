# Atoms in a closed column

## What this page checks

This page checks the molecular diffusion of VULCAN: the slow separation of gases by mass, where heavy molecules sink and light ones rise. With closed boundaries, no molecule enters or leaves the column, so transport may move atoms between layers but never create or destroy them. Validation here means that we run the code on a case where we know the right answer from conservation or from an analytical solution, and check that the code gives it. If this part were wrong, a long run would gain or lose hydrogen, carbon and oxygen with no physical cause, and the composition that PROTEUS reads back would drift. Each case below says why it exists, what it tests, how we know the answer and why it matters, followed by a plot and the test details. The [overview](index.md) lists every case of the tab.

## The column keeps its molecules when gravity falls with height

**Why this check exists.** The molecular flux through the interface between 2 layers is computed twice: once in the equation of the layer below and once in that of the layer above. If the 2 rows use different numbers for one flux, the column gains or loses molecules at that interface. This happens when a boundary row weighs the density of its neighbour with the gravity of its own layer instead of the neighbour's.

**What it tests.** The test takes a column of 10 layers of the default model, with uneven layer thickness, a temperature gradient and 41 species of masses from 1 to 78 g/mol. Gravity $g$ falls with height: it is 2 % lower in layer 1 than in layer 0, and 1 % lower in the top layer than below it. Molecular diffusion is the only transport process. For each species the test sums the tendency $\mathrm{d}n/\mathrm{d}t$ of each layer, times the thickness $w$ that the layer has in the transport equations, over the column. This sum must be zero to round-off, for the operator without settling (`diffdf`) and with settling (`diffdf_settling`).

**How we know the right answer.** With no flux through the top and bottom boundaries, the sum over all layers of a flux difference is zero: each interface flux appears once with a plus sign and once with a minus sign. This follows from the form of the equations alone, for any composition.

**Why it matters.** When PROTEUS couples VULCAN to the AGNI climate model with closed boundaries, any gain or loss of atoms changes the hydrogen to oxygen and carbon to oxygen ratios of the gas that the climate model receives.

![Relative change of the column of each species against its molecular mass, for both operators and for rows that use their own gravity](../assets/validation/molecular_diffusion_column_variable_gravity.svg#only-light){ width="80%" }
![Relative change of the column of each species against its molecular mass, for both operators and for rows that use their own gravity](../assets/validation/molecular_diffusion_column_variable_gravity_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the molecular mass of each species in g/mol. The vertical axis is the change of its column, divided by the sum of the absolute tendencies of its layers. Circles and squares are the two operators that the test checks; values that are exactly zero are drawn at 1e-18. Crosses show the gain that rows using their own gravity at the 2 ends of the column would add, computed in the test from the gravity difference. A pass means that all circles and squares lie below the dashed tolerance line.

??? info "Test details"
    - Reference: the flux form of the transport equations, which conserves each column for zero-flux boundaries
    - Tolerance: relative column change below 1e-13 for every species; the gain of rows with their own gravity must exceed 1e-6 for every species
    - Test id: `tests/test_op.py::test_molecular_diffusion_conserves_column_variable_gravity`
    - Command: `pytest tests/test_op.py::test_molecular_diffusion_conserves_column_variable_gravity` (add `--validation-plots` to write the plot pair)
    - Related tests in the same file: `test_molecular_flux_agrees_across_each_layer_pair` (both layers of every pair compute the same flux, to 1e-13, for 3 random compositions), `test_molecular_jacobian_conserves_column_variable_gravity` (the same sum for every column of the Jacobian of the solver) and `test_boundary_jacobian_entries_match_rhs_coefficients` (the Jacobian entries of the 2 bottom and 2 top layers equal the coefficients of the tendency)

## The flux vanishes in diffusive equilibrium

**Why this check exists.** The first case shows that the 2 rows of each pair agree on one flux. It does not show that they agree on the right flux. A wrong formula used in both rows would still conserve the column.

**What it tests.** The test builds an isothermal column at 1000 K, with gravity $g = g_0 \left(R_0/(R_0+z)\right)^2$, where $z$ is the height, $g_0$ = 2000 cm/s² and $R_0$ is twice the height of the column. The total density follows hydrostatic balance for H$_2$. Three trace species (H, H$_2$O and CO$_2$) each follow their own equilibrium profile, $n_i \propto \exp\left(-m_i \Phi / (N_A k_B T)\right)$. Here $m_i$ is the molar mass, $\Phi = g_0 R_0 z/(R_0+z)$ is the gravitational potential, $N_A$ is the Avogadro number and $k_B$ is the Boltzmann constant. The test computes the molecular flux through every interface, from both layers, on 3 grids of 17, 33 and 65 layers. It divides the flux by the size of the gravity term, $D_i n_i m_i g / (N_A k_B T)$, where $D_i$ is the molecular diffusion coefficient.

**How we know the right answer.** In diffusive equilibrium the downward pull of gravity balances the upward diffusion along the density gradient exactly, so the flux is zero (Tsai et al. (2021)[^cite-tsai2021], Eq. 2, with no wind, no eddy diffusion and no thermal diffusion). The discrete flux is not exactly zero, but the scheme is second order: when the layer spacing halves, the flux must fall by a factor of 4.

**Why it matters.** A boundary row that is only first order makes the error at the 2 ends of the column fall much more slowly with resolution than in the rest of the column, so a finer grid does not remove it.

![Molecular flux in diffusive equilibrium, relative to the gravity term, against the layer spacing](../assets/validation/molecular_flux_diffusive_equilibrium.svg#only-light){ width="80%" }
![Molecular flux in diffusive equilibrium, relative to the gravity term, against the layer spacing](../assets/validation/molecular_flux_diffusive_equilibrium_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the largest layer spacing of each grid in cm. The vertical axis is the largest flux of the 3 trace species, divided by the gravity term. The lines show the bottom pair, the top pair and the worst pair inside the column. The dashed line has slope 2, the order of the scheme. The crosses show the error that a bottom row with its own gravity adds; it falls with slope 1. A pass means that the 3 lines of the code fall with slope 2.

??? info "Test details"
    - Reference: the analytical diffusive equilibrium of an isothermal column, whose molecular flux is zero
    - Tolerance: the order of convergence, log2 of the ratio of the errors of 2 successive grids, above 1.8 for the bottom pair, the top pair and the worst inner pair; the bottom-row error with its own gravity falls with an order below 1.2 and is more than 2 times the error of the code on 65 layers
    - Test id: `tests/test_op.py::test_molecular_flux_vanishes_in_diffusive_equilibrium`
    - Command: `pytest tests/test_op.py::test_molecular_flux_vanishes_in_diffusive_equilibrium` (add `--validation-plots` to write the plot pair)

[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
