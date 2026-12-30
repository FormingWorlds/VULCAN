# Atoms in a closed column

## What this page checks

This page checks how VULCAN mixes gases between layers. Molecular diffusion separates light and heavy gases, and eddies are turbulent motions of the gas. In a closed column without reactions, diffusion must conserve each species. If two layers assign different fluxes to their shared interface, PROTEUS can pass a different gas mixture to the AGNI climate model.

Validation means that we run the code on a case with a known answer. The [overview](index.md) lists all cases; those on this page ask:

- Is each species conserved, and does the flux vanish in diffusive equilibrium? (cases 1 and 2)
- Does a heavy gas sink at the speed that a measured diffusion coefficient gives? (case 3)
- Do the coefficients in 4 background gases agree with measurements? (case 4)
- Do 2 laws for the mixing by eddies have their published values? (case 5)
- What did stored chemistry and climate runs of earlier versions give? These 2 cases do not test the present code. (cases 6 and 7)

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
        - `test_molecular_flux_pairs_each_density_with_its_own_gravity` changes one gravity by 1 %. Only the corresponding density term changes, at one interface for an end layer and two for an interior layer.
        - `test_molecular_flux_thermal_term_follows_eq2` varies the thermal diffusion factor and checks the thermal term in Eq. 2 of Tsai et al. (2021)[^cite-tsai2021].
        - `test_molecular_jacobian_conserves_column_variable_gravity` checks the column sum of each solver Jacobian. It excludes the prescribed bottom columns of `lhs_jac_fix_all_bot`.
        - `test_jacobian_entries_match_rhs_coefficients` compares the free entries with tendency differences at fixed total density, including a case with settling. The solver Jacobians omit derivatives of the total density.
    - Related test in `tests/test_build_atm.py`: `test_helium_keeps_its_own_thermal_diffusion_factor_in_hydrogen` checks the thermal diffusion factors in an H$_2$ background: $-0.1$ for H, 0 for H$_2$, 0.145 for He and 0.25 for every gas heavier than He.

## The flux vanishes in diffusive equilibrium

**Why this check exists.** Both rows can agree on an incorrect flux. Here the exact flux is zero. The test supplies gravity at layer centres. Its convergence rate applies only to this choice.

**What it tests.** The test builds an isothermal column at 1000 K, with gravity $g = g_0 \left(R_0/(R_0+z)\right)^2$, where $z$ is the height in cm, $g_0$ = 2000 cm/s² and $R_0$ is twice the height of the column. The total density follows hydrostatic balance for H$_2$. In this H$_2$ background, 3 trace species (H, H$_2$O and CO$_2$) each follow their own equilibrium profile, $n_i \propto \exp\left(-m_i \Phi / (k_B T)\right)$. Here $m_i$ is the mass of one molecule, $\Phi = g_0 R_0 z/(R_0+z)$ is the gravitational potential and $k_B$ is the Boltzmann constant. The test computes the molecular flux of each trace species through every interface, from both layers, on 3 grids of 17, 33 and 65 layers. It divides the flux by the gravity term of the code, $D_i m_i (n_{i,j} g_j + n_{i,j+1} g_{j+1})/(2 k_B T)$, where $D_i$ is the molecular diffusion coefficient in cm²/s.

**How we know the right answer.** In diffusive equilibrium the downward pull of gravity balances the upward diffusion along the density gradient of each trace species exactly, so its flux is zero (Tsai et al. (2021)[^cite-tsai2021], Eq. 2, with no wind, no eddy diffusion and no thermal diffusion). The H$_2$ background is not itself in diffusive equilibrium, so the test checks only the trace species. With centre values, halving the layer spacing reduces the leading error by a factor of four. The VULCAN grid builder evaluates gravity at an interface towards the reference pressure. That displacement introduces a first-order error which this test excludes.

**Why it matters.** An end row that weighs its neighbour with its own gravity is only first order: as the spacing goes to zero, halving it divides its error by a factor that tends to 2, against 4 in the rest of the column. On a fine grid this error at the 2 ends then dominates the error of the whole column.

![Molecular flux in diffusive equilibrium, relative to the gravity term, against the layer spacing](../assets/validation/molecular_flux_diffusive_equilibrium.svg#only-light){ width="80%" }
![Molecular flux in diffusive equilibrium, relative to the gravity term, against the layer spacing](../assets/validation/molecular_flux_diffusive_equilibrium_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the largest layer spacing of each grid in cm. For each trace species the test divides the flux by its gravity term; the vertical axis is the largest absolute value of these ratios over the 3 species, an envelope that hides the species with smaller errors. The lines show the bottom pair, the top pair and the worst pair inside the column, each with the larger flux of its 2 layers. The dashed line has slope 2, the order of the scheme. The crosses and plus signs show the flux of a bottom row and a top row that weigh their neighbour with their own gravity; they fall with a slope near 1. Each species must converge at order above 1.8 and have a relative flux magnitude below 0.002 on the finest grid. The settling operator at zero velocity must give the same flux. A local excess of trace gas at fixed total density must diffuse away on both sides.

??? info "Test details"
    - Reference: the analytical diffusive equilibrium of trace species in an isothermal column, whose molecular flux is zero
    - Tolerance: for each trace species, the order of convergence, log2 of the ratio of the errors of 2 successive grids (each with twice the intervals of the one before), above 1.8 for the bottom pair, the top pair and the worst inner pair (measured: 1.97 to 2.03); for the end rows with their own gravity, an order below 1.5 from 33 to 65 layers (measured: 0.77 to 1.23) and an error on 65 layers more than 2 times that of the code
    - Test id: `tests/test_op.py::test_molecular_flux_vanishes_in_diffusive_equilibrium`
    - Command: `pytest tests/test_op.py::test_molecular_flux_vanishes_in_diffusive_equilibrium` (add `--validation-plots` to write the plot pair)

## A heavy gas sinks at the measured rate

**Why this check exists.** The first two cases hold for any size of the diffusion coefficient. If the coefficient were 10 % too large, both would still pass, but heavy and light gases would separate too fast.

**What it tests.** The column has 10 layers with the default temperatures. Its gas, mostly H$_2$ and He with $4.6\times10^{-4}$ CO, is well mixed at the start. The chemistry and the thermal diffusion are off. CO is heavier than the mean gas, so it sinks out of the top layer. The solver takes one step of $\Delta t$ = 100 s, once in the form of the equations without settling and once in the form with settling, where no species falls. The density $n$ of CO in the top layer must change by the fraction

$$\frac{\Delta n}{n} = \frac{D\,x}{n}\left(\frac{N}{H} - \frac{m\,\overline{N g}}{R\,T}\right)\frac{\Delta t}{\Delta z}.$$

Here $D$ is the diffusion coefficient of CO in cm$^2$/s, $x$ its mixing ratio and $m$ its molar mass in g/mol. $N$ is the total number density in cm$^{-3}$, $g$ the gravity in cm/s$^2$ and $\overline{N g}$ the mean of their product over the 2 layers. $H$ is the pressure scale height in cm, $T$ the temperature in K, $R$ the gas constant in erg/(mol K) and $\Delta z$ the width in cm that the transport equations give the top layer. $D$, $N$, $H$ and $T$ belong to the interface below the top layer. The expected change is $-6.4\times10^{-4}$. The 6 lowest layers must keep their CO, because diffusion is slow in dense gas.

**How we know the right answer.** Marrero & Mason (1972)[^cite-marrero1972] reviewed the measured diffusion coefficients of gas pairs and fitted them. For CH$_4$ in H$_2$ they give $pD = 3.13\times10^{-5}\,T^{1.765}$ atm cm$^2$/s from 293 to 10,000 K, where $p$ is the pressure. The test scales this value to CO with the inverse square root of the reduced mass, and it computes the flux with its own code.

**Why it matters.** Molecular diffusion sets the abundances above the homopause, the height where it becomes faster than the mixing by eddies.

This case compares one number, so it has no plot.

**Known limit.** The case does not test the scaling with the reduced mass, because the test uses the same rule as VULCAN, and it covers only CO in a gas of H$_2$ and He.

??? info "Test details"
    - Reference: Marrero & Mason (1972)[^cite-marrero1972], Table 13, H$_2$-CH$_4$, scaled to CO
    - Tolerance: `rel=1e-3` on the change in the top layer, because the fluxes change by about $6\times10^{-4}$ during the step (measured difference: $5.8\times10^{-4}$); below $10^{-6}$ of this change in the 6 lowest layers
    - Test id: `tests/test_op_smoke.py::test_molecular_diffusion_lets_the_heavy_gas_sink_at_the_known_rate`
    - Command: `make` in `fastchem_vulcan/`, then `pytest tests/test_op_smoke.py::test_molecular_diffusion_lets_the_heavy_gas_sink_at_the_known_rate`

## Gases diffuse at the measured rate in each background gas

**Why this check exists.** The gas that fills most of the atmosphere, set by `atm_base`, decides how fast the other gases diffuse. VULCAN has one law for each background gas, with its own numbers. If the law of one gas stood in place of another, a run would give no error message.

**What it tests.** The test sets up H$_2$, N$_2$, O$_2$ and CO$_2$ as background gas, each at 1 atm. It reads the diffusion coefficient $D$ that VULCAN computes for CH$_4$ in the first 3 gases and for H$_2$ in CO$_2$, at 6 temperatures over the range of the measurements. The product $p\,D$ of pressure and coefficient must agree with the reference within 3 %, and within 5 % for H$_2$ in CO$_2$. At 500 K, CH$_4$ must diffuse more than 2.8 times as fast in H$_2$ as in the 3 other gases.

**How we know the right answer.** Marrero & Mason (1972)[^cite-marrero1972] reviewed the measured coefficients of gas pairs. They fitted them with $p\,D = A\,T^s \exp(-S/T)$. Here $T$ is the temperature in K, and $A$, $s$ and $S$ are 3 fitted numbers for each pair of gases, from their Table 13.

**Why it matters.** The coefficient sets the height above which light and heavy gases separate. In an atmosphere of CO$_2$ or N$_2$ this height differs from that in H$_2$: at 500 K, CH$_4$ diffuses about 3 times as fast in H$_2$ as in the other gases.

![Diffusion coefficient times pressure against temperature for 4 pairs of gases, and the difference between VULCAN and the measurements](../assets/validation/diffusion_background_gases.svg#only-light){ width="80%" }
![Diffusion coefficient times pressure against temperature for 4 pairs of gases, and the difference between VULCAN and the measurements](../assets/validation/diffusion_background_gases_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the temperature in K. The upper panel shows $p\,D$ in atm cm$^2$/s on a logarithmic scale: the lines are the fits to the measurements and the circles are VULCAN. The lower panel shows the difference in % between VULCAN and each fit, with dashed lines at 3 and 5 %. The test compares the temperatures of the circles. A pass means that H$_2$ in CO$_2$ stays between the lines of 5 % and the other 3 pairs between those of 3 %.

**Known limit.** For CH$_4$ in H$_2$ and in N$_2$ the code has the numbers of the same paper, so this part can only find a wrong number, a wrong unit or an exchange of 2 gases. For CH$_4$ in O$_2$ and H$_2$ in CO$_2$ the code has other fits, which differ from those of Marrero & Mason by up to 1.8 % and 4.7 %. VULCAN scales the coefficients of all other gases with their masses. No test compares the scaled values with measurements, and the error can be large: at 300 K the fits of the same paper give a value for H$_2$ in O$_2$ that VULCAN misses by 32 % (too low), and for H$_2$O in CO$_2$ by 43 % (too high). The unit test `test_light_gases_diffuse_faster_and_towards_the_warm_side` checks only 1 ratio: the coefficient of H$_2$ divided by that of CO$_2$, each in N$_2$, O$_2$ or CO$_2$. It must follow the inverse square root of the reduced mass, as in case 3.

??? info "Test details"
    - Reference: Marrero & Mason (1972)[^cite-marrero1972], Eq. (4.3-2) with Table 13
    - Tolerance: `rtol=0.03` for CH$_4$ in H$_2$ and N$_2$ (293 or 298 to 3000 K) and in O$_2$ (294 to 1100 K); `rtol=0.05` for H$_2$ in CO$_2$ (200 to 550 K); at 500 K, CH$_4$ in H$_2$ more than 2.8 times as fast as in the 3 other gases
    - Test id: `tests/test_build_atm.py::test_gases_diffuse_at_the_measured_rate_in_each_background_gas`
    - Command: `pytest tests/test_build_atm.py::test_gases_diffuse_at_the_measured_rate_in_each_background_gas` (add `--validation-plots` to write the plot pair)

## Eddies mix at the rate of 2 published laws

**Why this check exists.** Eddies are turbulent motions that mix the gas. Below the top of the atmosphere they mix it much faster than molecular diffusion does. Their strength is the eddy diffusion coefficient $K_{zz}$ in cm$^2$/s. Without a climate model, $K_{zz}$ comes from a file or from a law. The pressure in VULCAN is in dyn/cm$^2$ and the settings are in bar, so a mistake in the unit changes the mixing without a message.

**What it tests.** The test sets up 5 layers from 1 bar to 0.1 mbar and reads $K_{zz}$ at the 4 interfaces between them, at 10$^{-0.5}$, 10$^{-1.5}$, 10$^{-2.5}$ and 10$^{-3.5}$ bar. It does this for 2 laws:

- `JM16` with `K_deep` = 2 × 10$^5$ cm$^2$/s. Here only the lowest interface takes this smallest value.
- `Pfunc` with `K_max` = 10$^6$ cm$^2$/s and `K_p_lev` = 0.02 bar. The 2 lowest interfaces are at a higher pressure than `K_p_lev`.

**How we know the right answer.** `JM16` is the form that Moses et al. (2016)[^cite-moses2016] use, $K_{zz} = 10^5\,(300\,\text{mbar}/p)^{0.5}$ cm$^2$/s at the pressure $p$, but at least `K_deep`. `Pfunc` is Eq. (28) of Tsai et al. (2021)[^cite-tsai2021]: $K_{zz}$ is `K_max` at pressures above `K_p_lev` and `K_max` × (`K_p_lev`$/p)^{0.4}$ at lower pressures. So `K_max`, despite its name, is the smallest value of this law. The values of both laws at the 4 interfaces are worked out by hand.

**Why it matters.** $K_{zz}$ sets the height up to which the gases keep the ratios of the deep, hot layers.

![Eddy diffusion coefficient against pressure for the 2 laws, and the values of VULCAN at the interfaces](../assets/validation/eddy_mixing_laws.svg#only-light){ width="80%" }
![Eddy diffusion coefficient against pressure for the 2 laws, and the values of VULCAN at the interfaces](../assets/validation/eddy_mixing_laws_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is $K_{zz}$ in cm$^2$/s, the vertical axis the pressure in bar with the deep gas at the bottom, both on a logarithmic scale. The lines are the 2 laws and the circles are VULCAN at the 4 interfaces. A pass means that the circles lie on the line of their law.

**Known limit.** The case checks that the code has the published laws. It does not check that they describe the mixing in a real atmosphere.

??? info "Test details"
    - Reference: Moses et al. (2016)[^cite-moses2016]; Tsai et al. (2021)[^cite-tsai2021], Eq. (28)
    - Tolerance: `rtol=1e-4`
    - Test id: `tests/test_build_atm.py::test_the_two_mixing_laws_have_their_published_values`
    - Command: `pytest tests/test_build_atm.py::test_the_two_mixing_laws_have_their_published_values` (add `--validation-plots` to write the plot pair)

## Pressure-weighted changes in a chemistry replay

**Why this check exists.** A small difference in flux can affect the composition after many steps. This test reads stored results from an earlier version of VULCAN. It does not test the current code. The original drivers and inputs are separate from the repository.

**What it tests.** VULCAN runs CHO photochemistry on one AGNI atmosphere with three choices for molecular diffusion. The boundary rows use each layer's gravity or their own gravity for both densities, or molecular diffusion is off. For element $E$ the replay records the percentage change from the initial value of

$$
B_E = \sum_j \frac{\Delta p_j N_{E,j}}{\sum_i n_{ij} M_i}.
$$

Here $\Delta p_j$ is the pressure thickness of layer $j$, $N_{E,j}$ its number density of atoms of $E$, $n_{ij}$ the number density of species $i$ and $M_i$ its molar mass in g/mol.

**How we know the right answer.** The reference is the stored time series. The denominator equals $N_A\rho_j$, where $N_A$ is the Avogadro constant and $\rho_j$ the mass density. Hydrostatic balance gives $\Delta p_j/\rho_j \simeq g_j\Delta z_j$ for a thin layer. The ratio $\Delta p_j/(N_A\rho_j w_j)$ varies between layers. Redistribution can therefore change $B_E$ even when transport conserves $\sum_j w_j N_{E,j}$ exactly.

**Why it matters.** A change in $B_E$ alone cannot establish atom loss. Suppressing molecular diffusion changes the chemical trajectory, so the difference between runs cannot isolate the cause.

![Change of the H measure against model time for the 2 operators and with molecular diffusion off](../assets/validation/molecular_diffusion_long_replay.svg#only-light){ width="80%" }
![Change of the H measure against model time for the 2 operators and with molecular diffusion off](../assets/validation/molecular_diffusion_long_replay_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The curves show the magnitude of the percentage change in $B_\mathrm{H}$ from its initial value against time in seconds, with a floor of $10^{-6}$ %. The vertical line marks the last sample (rounded to $4.4\times10^{15}$ s) before the H and C changes first exceed 0.01 % in magnitude with each layer's gravity. With each layer's gravity (dashed), the first samples beyond 0.01 % occur at $8.74\times10^{15}$ s for H and C and $1.75\times10^{16}$ s for O. With the boundary row's gravity (solid), the H and C measures change by −4.04 % and +4.14 % at $1.16\times10^{15}$ s and by −27.18 % and +29.04 % at the last step.

Between $10^{16}$ s and the end of the run without molecular diffusion ($6.63\times10^{18}$ s), the largest absolute H changes are 2.77 % with each layer's gravity and 0.338 % without molecular diffusion (dotted). The dashed curve reaches 3.082 % at $9.31\times10^{18}$ s. The chemistry input has 18 of 31 levels below 200 K (minimum 180 K), outside the Gibbs data range. The AGNI input has 17 (minimum 127 K).

??? info "Test details"
    - Reference: `tests/validation/data/vulcan_moldiff_replay.csv` and `vulcan_moldiff_long_runs_provenance.json` in the same directory.
    - Tolerance: 0.001 percentage points for the quoted changes against the stored values, relative tolerance $10^{-6}$ for sample times before rounding for display.
    - Test id: `tests/test_moldiff_long_runs.py::test_the_replay_pressure_weighted_changes`
    - Command: `pytest tests/test_moldiff_long_runs.py -k pressure_weighted --validation-plots`

## Atom ratios in coupled runs

**Why this check exists.** Changes in relative abundances can affect the composition that AGNI receives. This test reads stored results from earlier versions of the coupled models. It does not test the current code.

**What it tests.** PROTEUS couples VULCAN to AGNI for both gravity choices. Each uses maximum chemistry steps of $10^{11}$ and $10^{18}$ s, each with five starts at $10(1+i\times10^{-12})$ bar for $i=0,\ldots,4$.

**How we know the right answer.** The initial mixture contains 60 % water, 30 % carbon dioxide and 10 % hydrogen by volume. The driver takes H/O and C/O from the top AGNI layer. For this uniform mixture they equal the column ratios, 7/6 and 1/4. The final ratios use the column sums of atomic abundances per molecule weighted by $p_j\Delta z_j/T_j$. Here $p_j$ is pressure, $T_j$ temperature and $\Delta z_j$ geometric thickness. The ideal gas law gives the number density $p_j/(k_B T_j)$. The factor $1/k_B$ cancels in the ratio, where $k_B$ is the Boltzmann constant. Each result is the final ratio divided by its initial reference, minus one.

**Why it matters.** The geometric thickness differs from the transport width. Even a closed transport budget cannot guarantee constant ratios under this measure.

![Relative change of H/O at the end of each of 20 coupled runs against its model time](../assets/validation/molecular_diffusion_coupled_runs.svg#only-light){ width="80%" }
![Relative change of H/O at the end of each of 20 coupled runs against its model time](../assets/validation/molecular_diffusion_coupled_runs_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each marker gives the magnitude of the relative H/O change as a fraction at the stop time. The ranges below give signed percentage changes. The five squares overlap. With the shorter step limit both operators stop near $5.70\times10^{12}$ s. The maximum CO mixing ratios differ by less than 3 parts in $10^5$ per start. The relative H/O change has magnitude below $2.2\times10^{-6}$ % with each layer's gravity and is about −0.0149 % with the boundary row's gravity.

With the relaxed limit the relative H/O changes range from −1.74 % to +9.07 % and −78.4 % to −32.8 %. Stop times range from $2.36$ to $3.36\times10^{19}$ s for the first group and $1.11$ to $3.76\times10^{16}$ s for the second. Both the step size and duration differ, so the comparison cannot separate their effects.

??? info "Test details"
    - Reference: `tests/validation/data/vulcan_moldiff_coupled.csv` and the same provenance record.
    - Tolerance: the bounds above for the shorter steps, 0.1 % for their stop times and own-gravity ratio changes. For relaxed steps the relative tolerance is $10^{-6}$ on the stored extrema of both ratio changes and stop times.
    - Test id: `tests/test_moldiff_long_runs.py::test_the_coupled_atom_ratios_at_two_step_limits`
    - Command: `pytest tests/test_moldiff_long_runs.py -k coupled --validation-plots`

[^cite-marrero1972]: T. R. Marrero, E. A. Mason, *[Gaseous Diffusion Coefficients](https://doi.org/10.1063/1.3253094)*, Journal of Physical and Chemical Reference Data, 1, 3-118, 1972. [SciX](https://scixplorer.org/abs/1972JPCRD...1....3M/abstract).
[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
[^cite-moses2016]: J. I. Moses, M. S. Marley, K. Zahnle, M. R. Line, J. J. Fortney, T. S. Barman, C. Visscher, N. K. Lewis, M. J. Wolff, *[On the Composition of Young, Directly Imaged Giant Planets](https://doi.org/10.3847/0004-637X/829/2/66)*, The Astrophysical Journal, 829, 66, 2016. [SciX](https://scixplorer.org/abs/2016ApJ...829...66M/abstract).
