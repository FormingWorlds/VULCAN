# Boundary conditions

What enters and leaves at the top and the bottom of the column, and what is held fixed there? These boundary conditions
complete the system of ordinary differential equations (ODEs, Eq. 1 in [basic equations](basic_equations.md)). VULCAN supports the three standard
quantities used in photochemical models (Hu et al. (2012)[^cite-hu2012]): **flux**, **velocity**,
and **mixing ratio**, plus a diffusion-limited escape option (Section 2.2 of
Tsai et al. (2021)[^cite-tsai2021]).

## Flux boundary conditions

Because the discretized flux at an interface depends on the layers above and below, the
fluxes at the very top and bottom are otherwise unspecified and must be prescribed.
Constant fluxes represent, for example, surface emission for rocky planets at the bottom,
or meteoritic infall / escape outflow at the top.

Without additional constraints the flux is set to **zero**, i.e. no net material exchange.
Zero flux is the default lower boundary condition for gas giants, where the bottom is placed
deep enough to lie in the thermochemical-equilibrium region.

## Diffusion-limited escape

For light escaping species, the top flux can instead be set to the diffusion-limited value

$$\Phi_{\text{i},\mathrm{top}} = -D_\text{i}\left(\frac{1}{H_\text{i}} - \frac{1}{H_0}\right) n_\text{i} \tag{9}$$

where diffusion into the exosphere limits escape. All quantities refer to the top layer.
$D_{\text{i}}$ is the molecular diffusion coefficient (cm$^2$ s$^{-1}$) and $n_{\text{i}}$ the number density (cm$^{-3}$).
$H_{\text{i}}$ and $H_0$ are the scale heights (cm) of the species and the atmosphere, respectively.

Set `use_topflux = True` and `use_moldiff = True` and list the species in `diff_esc` (default `['H']`).
Without molecular diffusion the escape flux is zero without a warning.
`max_flux` limits the magnitude of the escape flux to $10^{13}$ molecules cm$^{-2}$ s$^{-1}$ by default. A flux into the atmosphere has no limit.

**Where this is checked.** [Hydrogen escapes as fast as it can diffuse](../Validation/settling_and_escape.md#hydrogen-escapes-as-fast-as-it-can-diffuse).

## Velocity boundary conditions

Sources and sinks that scale with abundance are represented by a velocity. A (dry/wet)
**deposition velocity** $v_\mathrm{dep}$ parameterizes surface uptake at the bottom. In principle, an
upward velocity at the top can represent escape or other outflow; VULCAN has a velocity condition
at the bottom only.

## Fixed mixing ratio

When the detailed exchange is complex but the abundance is known, a constant mixing ratio
can be prescribed (e.g. surface water set by relative humidity on an ocean world). Because a
fixed mixing ratio does not allow the composition at the boundary to change, do not combine it
with flux or velocity conditions for the same species. The code does not refuse such a
combination: the fixed value then replaces the result of the flux in the bottom layer.

## Implementation in VULCAN

[`build_atm.Atm.BC_flux`](../Reference/api/build_atm.md#vulcan.build_atm.Atm.BC_flux) reads the fluxes and deposition velocities from files that you
give, and the transport operator and Jacobian apply them. The configuration supplies fixed mixing ratios.

Start each data row in either file with a species name from the network. Lines that start with `#` are comments.
At both boundaries a positive flux (molecules cm$^{-2}$ s$^{-1}$) adds molecules to the atmosphere. Escape at the top therefore has a negative sign.
Give the deposition velocity in cm s$^{-1}$.

| Condition | Config flag | Input file column(s) | Applied in |
|---|---|---|---|
| Constant top flux | `use_topflux` | `top_BC_flux_file`: species, flux | `diff[-1] += top_flux/dzi[-1]` |
| Constant bottom flux | `use_botflux` | `bot_BC_flux_file`: species, flux, $v_\mathrm{dep}$ | `diff[0] += (bot_flux - y[0]·bot_vdep)/dzi[0]` |
| Deposition velocity | `use_botflux` | `bot_BC_flux_file` (3rd column) | `lhs_jac_*` diagonal term `+bot_vdep/dzi[0]` |
| Diffusion-limited escape | `use_topflux`, `diff_esc`, `use_moldiff` | `top_BC_flux_file` must exist. Without constant fluxes, a file with only comment lines is enough | `op.Integration.update_phi_esc` |
| Fixed bottom mixing ratio | `use_fix_sp_bot` (e.g. `{'H2O': 0.00894}`) | none | `op.Ros2.solver` sets the listed species in the bottom layer, `sol[0]`, to the mixing ratio times `atm.n_0[0]` |

The diffusion-limited flux in `update_phi_esc` is computed as
`-Dzz[-1]·y[-1]·(1/Hp[-1] - ms·g[-1]/(Navo·kb·Tco[-1]))`, which is Eq. (9) with the opposite sign, because `top_flux` counts escape as negative. Without `use_topflux = True`, no top flux enters the transport equations. The bottom fluxes depend only on `use_botflux`.

### How a fixed mixing ratio is applied

After each step the solver sets the fixed values. It then divides each mixing ratio in the bottom layer by the sum of the
gases, so a fixed ratio reaches its target over several steps.

**Example.** Take a layer of pure H$_2$ in which only H$_2$O is fixed, at 0.00894. After the first step the sum is 1.00894,
so the ratio is 0.00886. After 3 steps it is 0.00894. A larger target takes more steps, about 10 for a target of 0.5.

A small error remains, from 2 causes:

- The chemistry and the transport change the number of molecules in the layer during a step, so the ratio ends off its target. This error grows with the
  time step. In a column of H$_2$ with 1 % of CO at 1500 K, with the bottom at 100 bar, the ratio 0.00894 ends 0.1 % too high.
- If the fixed values add up to 1, no room is left for other gases. All fixed ratios then stay low by the share of the other
  gases that the chemistry forms, 0.2 % for a gas of H$_2$O, CO$_2$, CO and H$_2$ at 2500 K and 100 bar.

### A double entry in the Earth file

The file `atm/BC_bot_Earth.txt` lists H$_2$SO$_4$ twice, as the original VULCAN does. The second row
replaces the first: H$_2$SO$_4$ gets no prescribed flux, and it leaves the bottom layer with a deposition velocity of 1 cm s$^{-1}$.

### Boundary terms in the Jacobian

A constant-flux term contributes nothing to the Jacobian, but the deposition term **does**
and is therefore included on the diagonal of the left-hand-side matrix in every `lhs_jac_*`
variant that lets the bottom layer change. The code
also has methods that hold the whole bottom layer (`solver_fix_all_bot`, `lhs_jac_fix_all_bot` and
`lhs_jac_no_mol_fix_all_bot`), but no setting selects them.

[^cite-hu2012]: R. Hu, S. Seager, W. Bains, *[Photochemistry in Terrestrial Exoplanet Atmospheres. I. Photochemistry Model and Benchmark Cases](https://doi.org/10.1088/0004-637x/761/2/166)*, The Astrophysical Journal, 761, 166, 2012. [SciX](https://scixplorer.org/abs/2012ApJ...761..166H/abstract).
[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
