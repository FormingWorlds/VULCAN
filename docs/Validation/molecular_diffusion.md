# Atoms in a closed column

## What this page checks

This page checks the molecular diffusion of VULCAN: gravity pulls heavy molecules down more strongly than light ones, so each gas tends towards its own scale height. Transport with closed boundaries moves molecules between layers but must never create or destroy them. We run the code on cases with a known answer, from conservation or an analytical solution. The first case checks that the column keeps its molecules, the second checks that the flux goes to zero in diffusive equilibrium, and the third shows stored long runs. If the 2 layers of one interface used different numbers for its flux, transport would create or destroy molecules with no physical cause. The [overview](index.md) lists every case of the tab.

## The column keeps its molecules when gravity falls with height

**Why this check exists.** The molecular flux through the interface between 2 layers is computed twice: once in the equation of the layer below and once in that of the layer above. If the 2 rows use different numbers for one flux, the column gains or loses molecules at that interface. This happens when a boundary row weighs the density of its neighbour with the gravity of its own layer instead of the neighbour's.

**What it tests.** The test takes a column of 10 layers built from the default network and atmosphere, with uneven layer thickness, a temperature gradient and a random composition of 41 species with molar masses from 1 to 78 g/mol. Gravity $g$ falls with height in every layer: it is 2.3 % lower in layer 1 than in layer 0, and 1.6 % lower in the top layer than below it. Eddy diffusion, wind and settling are off, so molecular diffusion is the only transport. For each species the test multiplies the tendency $\mathrm{d}n/\mathrm{d}t$ of each layer, with the number density $n$ in cm$^{-3}$, by the width $w$ in cm that the transport equations give the layer, and sums over the column. This sum must be zero to round-off, for the operator without settling (`diffdf`) and the operator with settling (`diffdf_settling`).

**How we know the right answer.** With no flux through the top and bottom boundaries, the sum over all layers of a flux difference is zero: each interface flux appears once with a plus sign and once with a minus sign. This follows from the form of the equations alone, for any composition. The widths $w$ are those of the transport equations ([basic equations](../Explanations/basic_equations.md#the-molecular-flux-at-an-interface)); they differ from the layer thicknesses of the grid, most near the ends of the column, and this test does not check a sum over the layer thicknesses.

**Why it matters.** When PROTEUS couples VULCAN to the AGNI climate model with closed boundaries, a numerical gain or loss that differs between species can shift elemental ratios such as hydrogen to oxygen and carbon to oxygen. How much of it reaches the gas that the climate model receives depends on the species and on the chemistry.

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
        - `test_molecular_flux_pairs_each_density_with_its_own_gravity`: a 1 % change of the gravity of any one layer, with temperature, scale heights and densities held fixed, changes the flux of its 2 pairs by the term of that layer's density alone, to 1e-8 of that term plus 1e-13 of the old flux, and leaves every other pair unchanged
        - `test_molecular_flux_thermal_term_follows_eq2`: a change of the thermal diffusion factor $\alpha_T$ changes the flux of every pair by the thermal term of Tsai et al. (2021)[^cite-tsai2021] Eq. 2, $-D\,n\,\alpha_T\,T^{-1}\,\mathrm{d}T/\mathrm{d}z$, to 1e-8 of that term plus 1e-13 of the old flux
        - `test_molecular_jacobian_conserves_column_variable_gravity`: the same sum for every column of the 3 solver Jacobians. These hold the total density fixed, and at fixed total density transport couples no species; the tendency itself recomputes the total density, so its full derivative has cross-species terms that the solver leaves out. For `lhs_jac_fix_all_bot` the solver matrix has zero columns for the bottom layer, and the test checks the other columns
        - `test_jacobian_entries_match_rhs_coefficients`: at fixed total density, the Jacobian entries of every layer that is not held fixed equal the coefficients of the tendency, also with a settling velocity that differs at every interface

## The flux vanishes in diffusive equilibrium

**Why this check exists.** The first case shows that the column keeps its molecules, and a related test shows that the 2 rows of each pair agree on one flux. Neither shows that they agree on the right flux: a wrong formula used in both rows would still conserve the column.

**What it tests.** The test builds an isothermal column at 1000 K, with gravity $g = g_0 \left(R_0/(R_0+z)\right)^2$, where $z$ is the height in cm, $g_0$ = 2000 cm/s² and $R_0$ is twice the height of the column. The total density follows hydrostatic balance for H$_2$. In this H$_2$ background, 3 trace species (H, H$_2$O and CO$_2$) each follow their own equilibrium profile, $n_i \propto \exp\left(-m_i \Phi / (k_B T)\right)$. Here $m_i$ is the mass of one molecule, $\Phi = g_0 R_0 z/(R_0+z)$ is the gravitational potential and $k_B$ is the Boltzmann constant. The test computes the molecular flux of each trace species through every interface, from both layers, on 3 grids of 17, 33 and 65 layers. It divides the flux by the gravity term of the code, $D_i m_i (n_{i,j} g_j + n_{i,j+1} g_{j+1})/(2 k_B T)$, where $D_i$ is the molecular diffusion coefficient in cm²/s.

**How we know the right answer.** In diffusive equilibrium the downward pull of gravity balances the upward diffusion along the density gradient of each trace species exactly, so its flux is zero (Tsai et al. (2021)[^cite-tsai2021], Eq. 2, with no wind, no eddy diffusion and no thermal diffusion). The H$_2$ background is not itself in diffusive equilibrium, so the test checks only the trace species. The discrete flux is not exactly zero, but the scheme is second order: as the layer spacing goes to zero, halving it divides the flux by a factor that tends to 4. The test gives each layer the gravity at its centre height. The grid builder of VULCAN evaluates the gravity of a layer at its lower interface above the reference pressure and at its upper interface below it, which adds an error of first order in the layer spacing; this page does not check that case.

**Why it matters.** An end row that weighs its neighbour with its own gravity is only first order: as the spacing goes to zero, halving it divides its error by a factor that tends to 2, against 4 in the rest of the column. On a fine grid this error at the 2 ends then dominates the error of the whole column.

![Molecular flux in diffusive equilibrium, relative to the gravity term, against the layer spacing](../assets/validation/molecular_flux_diffusive_equilibrium.svg#only-light){ width="80%" }
![Molecular flux in diffusive equilibrium, relative to the gravity term, against the layer spacing](../assets/validation/molecular_flux_diffusive_equilibrium_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the largest layer spacing of each grid in cm. For each trace species the test divides the flux by its gravity term; the vertical axis is the largest absolute value of these ratios over the 3 species, an envelope that hides the species with smaller errors. The lines show the bottom pair, the top pair and the worst pair inside the column, each with the larger flux of its 2 layers. The dashed line has slope 2, the order of the scheme. The crosses and plus signs show the flux of a bottom row and a top row that weigh their neighbour with their own gravity; they fall with a slope near 1. A pass means that for every species on its own, which the plot does not show, the order of the 3 pairs of the code is above 1.8.

??? info "Test details"
    - Reference: the analytical diffusive equilibrium of trace species in an isothermal column, whose molecular flux is zero
    - Tolerance: for each trace species, the order of convergence, log2 of the ratio of the errors of 2 successive grids (each with twice the intervals of the one before), above 1.8 for the bottom pair, the top pair and the worst inner pair (measured: 1.97 to 2.03); for the end rows with their own gravity, an order below 1.5 from 33 to 65 layers (measured: 0.77 to 1.23) and an error on 65 layers more than 2 times that of the code
    - Test id: `tests/test_op.py::test_molecular_flux_vanishes_in_diffusive_equilibrium`
    - Command: `pytest tests/test_op.py::test_molecular_flux_vanishes_in_diffusive_equilibrium` (add `--validation-plots` to write the plot pair)

## The element columns over long runs

The 2 cases above check one evaluation of the flux; a small loss per step can add up over a long run. The runs take hours, so the tests read stored results and run no VULCAN code.

### A chemistry replay on one atmosphere

**What it tests.** VULCAN runs alone on one stored AGNI atmosphere (CHO network, photochemistry on) until its stop criterion: with the boundary rows of the code, with boundary rows that use their own gravity, and with molecular diffusion off. For each element $E$ it records $B_E = \sum_j \Delta p_j N_{E,j}/\rho_j$, with $\Delta p_j$ the pressure thickness, $N_{E,j}$ the atoms of $E$ per volume and $\rho_j$ the mass density of layer $j$, relative to the state before the first step.

**How we know the right answer.** Since $\Delta p_j/\rho_j = g_j \Delta z_j$, $B_E$ weights each layer with its gravity, while the transport conserves the column without that weight. So $B_E$ can change when atoms move between layers, also with exact conservation. The run with molecular diffusion off shows how much it changes from the rest of the model.

**Why it matters.** A loss of atoms at the boundary rows changes the composition of a long run.

![Change of the H measure against model time for the 2 operators and with molecular diffusion off](../assets/validation/molecular_diffusion_long_replay.svg#only-light){ width="80%" }
![Change of the H measure against model time for the 2 operators and with molecular diffusion off](../assets/validation/molecular_diffusion_long_replay_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the model time in s, the vertical axis the absolute change of $B_\mathrm{H}$ in percent; values below $10^{-6}$ % are drawn there. The dashed vertical line is at $4.4 \times 10^{15}$ s. With their own gravity (solid) the rows lose 4.0 % of H and gain 4.1 % of C by about $1.16 \times 10^{15}$ s, and 27 % and 29 % by the end. With the gravity of each layer (dashed) H, C and O stay within 0.01 % up to $4.4 \times 10^{15}$ s, and first pass it at $8.7 \times 10^{15}$ s.

**Known limit.** After $10^{16}$ s the run with the gravity of each layer changes $B_\mathrm{H}$ by up to 3.1 % (at $9.3 \times 10^{18}$ s), and by up to 2.8 % before $6.6 \times 10^{18}$ s, the end of the run without molecular diffusion, which changes it by up to 0.34 %. Molecular diffusion moves atoms between layers of different gravity, so part of this can come from the weight in $B_E$; the cause is not known. 17 of the 31 levels of this atmosphere lie below 200 K, and VULCAN warns that this is outside the range of its Gibbs free energy data.

### Coupled runs

**What it tests.** 20 stored PROTEUS runs couple VULCAN to AGNI: the 2 operators, each with the largest chemistry step limited to $10^{11}$ s (on PROTEUS `tl/agni-continuum`) or to $10^{-4}$ times the run time, and 5 starts each whose surface pressures differ by 1 part in $10^{12}$. Each run records the relative change of its column H/O and C/O ratios and its largest CO mixing ratio.

**How we know the right answer.** If every element column is kept, H/O and C/O stay fixed.

**Why it matters.** A drift of one element against another changes the gas that the climate model receives.

![Relative change of H/O at the end of each of 20 coupled runs against its model time](../assets/validation/molecular_diffusion_coupled_runs.svg#only-light){ width="80%" }
![Relative change of H/O at the end of each of 20 coupled runs against its model time](../assets/validation/molecular_diffusion_coupled_runs_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each marker is one run; the 5 squares overlap. The horizontal axis is the model time at the stop, the vertical axis the absolute relative change of H/O. With the step limit both operators stop at $5.7 \times 10^{12}$ s, with the same CO maximum to 3 parts in $10^5$; H/O changes by at most $2.1 \times 10^{-8}$ with the gravity of each layer and by $1.5 \times 10^{-4}$ with own gravity.

**Known limit.** Without the step limit the runs go on to $10^{16}$ to $3 \times 10^{19}$ s, and H/O changes by up to 78 % with own gravity and 9.1 % with the gravity of each layer. These runs differ from the limited ones in step size and in run time, so they do not show which causes the change.

??? info "Test details"
    - Reference: conservation of each element; molecular diffusion off as a control
    - Checks: file sha256 against the provenance, ordered finite times, the 5 starts and code version of each group, the numbers on this page
    - Data: `tests/validation/data/vulcan_moldiff_replay.csv`, `vulcan_moldiff_coupled.csv` and `vulcan_moldiff_long_runs_provenance.json` (inputs, settings, code versions, hosts, measures, row selection)
    - Test id: `tests/test_moldiff_long_runs.py` (unit tier)
    - Command: `pytest tests/test_moldiff_long_runs.py` (add `--validation-plots` to write the plot pairs)

[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
