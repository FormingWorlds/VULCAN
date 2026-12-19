# Atoms in a closed column

## What this page checks

This page checks the molecular diffusion of VULCAN: the slow separation of gases by mass, in which gravity pulls heavy molecules down more strongly than light ones, so that each gas tends towards its own scale height. Transport with closed boundaries moves molecules between layers but must never create or destroy them. Validation here means that we run the code on a case where we know the right answer, from conservation or from an analytical solution, and check that the code gives it. The first case checks that the column keeps its molecules, and the second checks that the flux goes to zero in diffusive equilibrium. If this part were wrong, a long run would gain or lose molecules with no physical cause, and the composition that PROTEUS reads back would drift. Each case below says why it exists, what it tests, how we know the answer and why it matters, followed by a plot and the test details; the [overview](index.md) lists every case of the tab.

## The column keeps its molecules when gravity falls with height

**Why this check exists.** The molecular flux through the interface between 2 layers is computed twice: once in the equation of the layer below and once in that of the layer above. If the 2 rows use different numbers for one flux, the column gains or loses molecules at that interface. This happens when a boundary row weighs the density of its neighbour with the gravity of its own layer instead of the neighbour's.

**What it tests.** The test takes a column of 10 layers built from the default network and atmosphere, with uneven layer thickness, a temperature gradient and a random composition of 41 species with molar masses from 1 to 78 g/mol. Gravity $g$ falls with height in every layer: it is 2.3 % lower in layer 1 than in layer 0, and 1.6 % lower in the top layer than below it. Eddy diffusion, wind and settling are off, so molecular diffusion is the only transport. For each species the test multiplies the tendency $\mathrm{d}n/\mathrm{d}t$ of each layer, with the number density $n$ in cm$^{-3}$, by the width $w$ in cm that the transport equations give the layer, and sums over the column. This sum must be zero to round-off, for the operator without settling (`diffdf`) and the operator with settling (`diffdf_settling`).

**How we know the right answer.** With no flux through the top and bottom boundaries, the sum over all layers of a flux difference is zero: each interface flux appears once with a plus sign and once with a minus sign. This follows from the form of the equations alone, for any composition. The widths $w$ are those of the transport equations ([basic equations](../Explanations/basic_equations.md#the-molecular-flux-at-an-interface)); they differ from the layer thicknesses of the grid, most near the ends of the column, and this test does not check a sum over the layer thicknesses.

**Why it matters.** When PROTEUS couples VULCAN to the AGNI climate model with closed boundaries, a numerical gain or loss that differs between species would shift elemental ratios such as hydrogen to oxygen and carbon to oxygen in the gas that the climate model receives.

![Relative change of the column of each species against its molar mass, for both operators and for rows that use their own gravity](../assets/validation/molecular_diffusion_column_variable_gravity.svg#only-light){ width="80%" }
![Relative change of the column of each species against its molar mass, for both operators and for rows that use their own gravity](../assets/validation/molecular_diffusion_column_variable_gravity_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the molar mass of each species in g/mol. The vertical axis is the absolute value of the column sum, divided by the sum of the absolute values of $w\,\mathrm{d}n/\mathrm{d}t$ over the layers. Circles and squares are the 2 operators that the test checks; values below the round-off level of 1e-15 are drawn at 1e-15. Crosses show the gain that rows using their own gravity at the 2 ends of the column would add, computed in the test from the gravity difference. A pass means that all circles and squares lie below the dashed tolerance line and all crosses lie above 1e-5.

??? info "Test details"
    - Reference: the flux form of the transport equations, which conserves each column for zero-flux boundaries
    - Tolerance: relative column change below 1e-13 for every species and both operators; the gain of rows with their own gravity above 1e-5 for every species (measured: 9.8e-5 to 8.3e-3)
    - Test id: `tests/test_op.py::test_molecular_diffusion_conserves_column_variable_gravity`
    - Command: `pytest tests/test_op.py::test_molecular_diffusion_conserves_column_variable_gravity` (add `--validation-plots` to write the plot pair)
    - Related tests in the same file:
        - `test_molecular_flux_agrees_across_each_layer_pair`: both layers of every pair compute the same flux, to 1e-13, for 3 random compositions
        - `test_molecular_flux_pairs_each_density_with_its_own_gravity`: a 1 % change of the gravity of one layer changes the flux of the bottom, a middle and the top pair by the term of that layer's density alone, to 1e-8
        - `test_molecular_jacobian_conserves_column_variable_gravity`: the same sum for every column of the 3 solver Jacobians, with no coupling between species; the Jacobian with a fixed bottom layer has zero columns for that layer
        - `test_boundary_jacobian_entries_match_rhs_coefficients`: the Jacobian entries of the 2 bottom and 2 top layers equal the coefficients of the tendency

## The flux vanishes in diffusive equilibrium

**Why this check exists.** The first case shows that the column keeps its molecules, and a related test shows that the 2 rows of each pair agree on one flux. Neither shows that they agree on the right flux: a wrong formula used in both rows would still conserve the column.

**What it tests.** The test builds an isothermal column at 1000 K, with gravity $g = g_0 \left(R_0/(R_0+z)\right)^2$, where $z$ is the height in cm, $g_0$ = 2000 cm/s² and $R_0$ is twice the height of the column. The total density follows hydrostatic balance for H$_2$. In this H$_2$ background, 3 trace species (H, H$_2$O and CO$_2$) each follow their own equilibrium profile, $n_i \propto \exp\left(-m_i \Phi / (k_B T)\right)$. Here $m_i$ is the mass of one molecule, $\Phi = g_0 R_0 z/(R_0+z)$ is the gravitational potential and $k_B$ is the Boltzmann constant. The test computes the molecular flux of each trace species through every interface, from both layers, on 3 grids of 17, 33 and 65 layers. It divides the flux by the gravity term of the code, $D_i m_i (n_{i,j} g_j + n_{i,j+1} g_{j+1})/(2 k_B T)$, where $D_i$ is the molecular diffusion coefficient in cm²/s.

**How we know the right answer.** In diffusive equilibrium the downward pull of gravity balances the upward diffusion along the density gradient of each trace species exactly, so its flux is zero (Tsai et al. (2021)[^cite-tsai2021], Eq. 2, with no wind, no eddy diffusion and no thermal diffusion). The H$_2$ background is not itself in diffusive equilibrium, so the test checks only the trace species. The discrete flux is not exactly zero, but the scheme is second order: when the layer spacing halves, the flux must fall by a factor of 4.

**Why it matters.** An end row that weighs its neighbour with its own gravity is only first order: its error falls by a factor of 2 when the layer spacing halves, against 4 in the rest of the column. On a fine grid this error at the 2 ends then dominates the error of the whole column.

![Molecular flux in diffusive equilibrium, relative to the gravity term, against the layer spacing](../assets/validation/molecular_flux_diffusive_equilibrium.svg#only-light){ width="80%" }
![Molecular flux in diffusive equilibrium, relative to the gravity term, against the layer spacing](../assets/validation/molecular_flux_diffusive_equilibrium_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the largest layer spacing of each grid in cm. For each trace species the test divides the flux by its gravity term; the vertical axis is the largest of these ratios over the 3 species. The lines show the bottom pair, the top pair and the worst pair inside the column, each with the larger flux of its 2 layers. The dashed line has slope 2, the order of the scheme. The crosses and plus signs show the flux of a bottom row and a top row that weigh their neighbour with their own gravity; they fall with a slope near 1. A pass means that the 3 lines of the code fall with slope 2 for every species.

??? info "Test details"
    - Reference: the analytical diffusive equilibrium of trace species in an isothermal column, whose molecular flux is zero
    - Tolerance: for each trace species, the order of convergence, log2 of the ratio of the errors of 2 successive grids, above 1.8 for the bottom pair, the top pair and the worst inner pair (measured: 1.97 to 2.03); for the end rows with their own gravity, an order below 1.5 from 33 to 65 layers (measured: 0.77 to 1.23) and an error on 65 layers more than 2 times that of the code
    - Test id: `tests/test_op.py::test_molecular_flux_vanishes_in_diffusive_equilibrium`
    - Command: `pytest tests/test_op.py::test_molecular_flux_vanishes_in_diffusive_equilibrium` (add `--validation-plots` to write the plot pair)

[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
