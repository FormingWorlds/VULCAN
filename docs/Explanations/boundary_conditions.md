# Boundary conditions

The solution of the ODE system (Eq. 1 in [basic equations](basic_equations.md)) requires
boundary conditions at the top and bottom of the column. VULCAN supports the three standard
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

which assumes escape is throttled by diffusion into the exosphere.

## Velocity boundary conditions

Sources and sinks that scale with abundance are represented by a velocity. A (dry/wet)
**deposition velocity** $v_\mathrm{dep}$ parameterizes surface uptake at the bottom; an
upward velocity at the top can represent escape or other outflow.

## Fixed mixing ratio

When the detailed exchange is complex but the abundance is known, a constant mixing ratio
can be prescribed (e.g. surface water set by relative humidity on an ocean world). Because a
fixed mixing ratio does not allow the composition at the boundary to change, it cannot be
combined with flux or velocity conditions for the same species.

If the fixed ratios add up to less than 0.999 and other gases are free, the bottom layer is in contact with a reservoir, as the air above an
ocean. The reservoir gives or takes the fixed gases, and the other gases react and mix as in every layer. A fixed gas does not change during a
step. After the step the solver sets its density so that its mixing ratio is the fixed one:

$$n_i = \frac{X_i}{1 - S}\,n_\mathrm{free}.$$

Here $n_i$ is the density of fixed gas $i$ in cm$^{-3}$, $X_i$ its fixed mixing ratio, $S$ the sum of the fixed ratios and $n_\mathrm{free}$ the
density of all free gases in cm$^{-3}$. The ratio holds from the first step on, for steps of any length.

The layer keeps its pressure, so $n_\mathrm{free}$ must stay the same. Where reactions or a flow to the layers above change it, the free gases enter
or leave through the bottom, with their own mixture. This happens within the step, so it does not depend on the length of the step.

### Fixed ratios that describe the whole gas

If the fixed ratios add up to 0.999 or more, they describe the whole gas, and no room is left for the gases that the chemistry forms. The
fixed gases then keep their proportions and fill what those gases leave. Each fixed ratio ends low by the share of the other gases, 0.2 % for a gas
of H$_2$O, CO$_2$, CO and H$_2$ at 2500 K and 100 bar. In this case the layer is not a reservoir: it keeps its mass like the layers above.

A run stops at its start when a fixed ratio is negative or when the ratios of the gases add up to more than 1.001.

## The bottom layer keeps its mass

The surface pressure is fixed, so the lowest layer keeps its mass. A reservoir does this by itself. In all other cases the mass of a flux or a
deposition at the bottom leaves or enters through the bottom with the mixture of the lowest layer, see
[mixing on a pressure grid](mixing.md#layers-with-a-rule-of-their-own). A loss at the top draws the same mass up through the bottom.

## Implementation in VULCAN

[`build_atm.Atm.BC_flux`](../Reference/api/build_atm.md#vulcan.build_atm.Atm.BC_flux) reads the fluxes and deposition velocities from files that you
give, and the transport operator and Jacobian apply them. A fixed mixing ratio comes from the configuration, not from a file:

| Condition | Config flag | Input file column(s) | Applied in |
|---|---|---|---|
| Constant top flux | `use_topflux` | `top_BC_flux_file`: species, flux | `diff[-1] += top_flux/dzi[-1]` |
| Constant bottom flux | `use_botflux` | `bot_BC_flux_file`: species, flux, $v_\mathrm{dep}$ | `diff[0] += (bot_flux - y[0]·bot_vdep)/dzi[0]` |
| Deposition velocity | `use_botflux` | `bot_BC_flux_file` (3rd column) | `lhs_jac_*` diagonal term `+bot_vdep/dzi[0]` |
| Diffusion-limited escape | `diff_esc` (e.g. `['H']`) | none | `op.Integration.update_phi_esc` |
| Fixed bottom mixing ratio | `use_fix_sp_bot` (e.g. `{'H2O': 0.00894}`) | none | `op.Ros2.solver` sets the listed species in the bottom layer, `sol[0]`, see [Fixed mixing ratio](#fixed-mixing-ratio) |

The diffusion-limited flux in `update_phi_esc` is computed as
`-Dzz[-1]·y[-1]·(1/Hp[-1] - ms·g[-1]/(Navo·kb·T[-1]))`, which is Eq. (9) with the opposite sign, because `top_flux` counts escape as negative; its magnitude is
capped at `max_flux` to keep the escape rate bounded.

The file `atm/BC_bot_Earth.txt` lists H$_2$SO$_4$ twice, as the original VULCAN does. The second row
replaces the first: H$_2$SO$_4$ gets no prescribed flux, and it leaves the bottom layer with a deposition velocity of 1 cm s$^{-1}$.

A constant-flux term contributes nothing to the Jacobian, but the deposition term **does**
and is therefore included on the diagonal of the left-hand-side matrix in every `lhs_jac_*`
variant. The row of a species with a fixed bottom ratio has only the entry $1/(\gamma\,\Delta t)$ on the diagonal. What the
species would gain or lose there counts as a flux through the bottom in the [budget of the atoms](time_steps.md#how-the-atoms-are-counted).

[^cite-hu2012]: R. Hu, S. Seager, W. Bains, *[Photochemistry in Terrestrial Exoplanet Atmospheres. I. Photochemistry Model and Benchmark Cases](https://doi.org/10.1088/0004-637x/761/2/166)*, The Astrophysical Journal, 761, 166, 2012. [SciX](https://scixplorer.org/abs/2012ApJ...761..166H/abstract).
[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
