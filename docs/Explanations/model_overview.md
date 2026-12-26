# VULCAN model overview

VULCAN is an open-source, one-dimensional chemical kinetics code for planetary and
exoplanetary atmospheres. It solves the coupled set of vertical continuity equations
for every chemical species, accounting for thermochemical reactions, photochemistry,
vertical transport (advection, eddy diffusion, molecular and thermal diffusion),
condensation and particle settling. The code was introduced in Tsai et al. (2017)[^cite-tsai2017]
with a reduced C–H–O thermochemical network and extended in Tsai et al. (2021)[^cite-tsai2021]
to C–H–N–O–S networks with photochemistry, condensation, advection, flexible boundary
conditions and temperature-dependent UV cross sections.

A reference for configuration parameters can be found [here](../Reference/config.md).

## Governing equation

VULCAN integrates the Eulerian continuity equation for the number density $n_\text{i}$ (cm$^{-3}$) of each species $\text{i}$:

$$\frac{\partial n_\text{i}}{\partial t} = P_\text{i} - L_\text{i} - \frac{\partial \Phi_\text{i}}{\partial z} \tag{1}$$

where $P_\text{i}$ and $L_\text{i}$ are the chemical production and loss rates (cm$^{-3}$ s$^{-1}$)
from both thermochemical and photochemical reactions, and $\Phi_\text{i}$ is the vertical
transport flux. The transport flux combines advection, eddy diffusion, and molecular
plus thermal diffusion; its form and discretization are described in
[basic equations and numerics](basic_equations.md).

The system is integrated forward in time with a second-order Rosenbrock solver
until a steady state is reached, rather than being solved as a boundary-value problem.
This makes the same machinery usable from hot, thermochemistry-dominated deep
atmospheres down to cold, photochemistry-dominated stratospheres.

## Scope and validation

Tsai et al. (2021)[^cite-tsai2021] validate the released model against three reference cases spanning a wide
range of temperature and oxidation state: the hot Jupiter HD 189733b
(intercompared with Moses et al. (2011)[^cite-moses2011] and Venot et al. (2012)[^cite-venot2012]), Jupiter (low-temperature
hydrocarbon and condensation chemistry), and present-day Earth (an oxidizing atmosphere
with surface sources and sinks). The default configuration shipped in `config.py`
reproduces the HD 189733b setup ($R_\star = 0.805\,R_\odot$, $R_p = 1.138\,R_\mathrm{J}$,
$a = 0.03142$ au, $g = 2140$ cm s$^{-2}$).

## Code structure

The physics described in the Methods pages maps onto the source code, located in [src/vulcan](https://github.com/FormingWorlds/VULCAN/tree/main/src/vulcan), as follows.

| Module | Role |
|---|---|
| `vulcan.py` | Top-level driver (`run_vulcan`): builds the atmosphere, reads rates, runs the integration loop, saves output |
| `config.py` | The `Config` class holding every run parameter (replaces the legacy `vulcan_cfg.py`) |
| `store.py` | `Variables`, `AtmData`, `Parameters` containers for state, atmospheric structure, and numerical counters |
| `build_atm.py` | `InitialAbun` (initial mixing ratios, FastChem equilibrium, cold-trap setup) and `Atm` (T–P, $K_{zz}$, scale heights, molecular diffusion $D_{zz}$, settling, saturation pressures) |
| `make_chem_funs.py` | Parses the network file and **generates** `chem_funs.py` (the `chemdf` source term, the `Gibbs` reversal function, and the analytic Jacobians) |
| `op.py` | `ReadRate` (rate constants and cross sections), `Integration` (time stepping, condensation), `ODESolver`/`Ros2` (transport discretization, radiative transfer, photolysis, step control), `Output` (plots and saving) |
| `linear_solve.py` | `LinearSolve`: the linear systems of one step, with a check of each equation |
| `mass_flow.py` | `mass_flow`: the flow of the gas that keeps the mass of each layer |
| `water_hold.py` | `WaterHold`: keeps the water of clouds that a climate model rained out, and its budget, inside the solver step (off by default) |
| `agni.py` | Optional coupling to the AGNI radiative–convective solver for self-consistent $T(p)$ (post-2021 addition; off by default) |
| `phy_const.py`, `paths.py`, `logs.py` | Physical constants (cgs), path resolution, logging |

## Model pages

1. [Basic equations and numerics](basic_equations.md)
2. [Mixing on a pressure grid](mixing.md)
3. [Time steps and the linear solve](time_steps.md)
4. [Boundary conditions](boundary_conditions.md)
5. [Chemical networks](chemical_networks.md)
6. [Computing photochemistry](photochemistry.md)
7. [Temperature-dependent UV cross sections](uv_cross_sections.md)
8. Condensation: [condensation and rainout](condensation.md), [water that a climate model rained out](held_water.md)
9. [Chemistry of Ti and V compounds](titanium_vanadium.md)
10. [Photochemical haze precursors](haze_precursors.md)

[^cite-tsai2017]: S.-M. Tsai, J. R. Lyons, L. Grosheintz, P. B. Rimmer, D. Kitzmann, K. Heng, *[VULCAN: An Open-source, Validated Chemical Kinetics Python Code for Exoplanetary Atmospheres](https://doi.org/10.3847/1538-4365/228/2/20)*, The Astrophysical Journal Supplement Series, 228, 20, 2017. [SciX](https://scixplorer.org/abs/2017ApJS..228...20T/abstract).
[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
[^cite-moses2011]: J. I. Moses, C. Visscher, J. J. Fortney, A. P. Showman, N. K. Lewis, C. A. Griffith, S. J. Klippenstein, M. Shabram, A. J. Friedson, M. S. Marley, R. S. Freedman, *[Disequilibrium Carbon, Oxygen, and Nitrogen Chemistry in the Atmospheres of HD 189733b and HD 209458b](https://doi.org/10.1088/0004-637x/737/1/15)*, The Astrophysical Journal, 737, 15, 2011. [SciX](https://scixplorer.org/abs/2011ApJ...737...15M/abstract).
[^cite-venot2012]: O. Venot, E. Hébrard, M. Agúndez, M. Dobrijevic, F. Selsis, F. Hersant, N. Iro, R. Bounaceur, *[A chemical model for the atmosphere of hot Jupiters](https://doi.org/10.1051/0004-6361/201219310)*, Astronomy & Astrophysics, 546, A43, 2012. [SciX](https://scixplorer.org/abs/2012A%26A...546A..43V/abstract).
