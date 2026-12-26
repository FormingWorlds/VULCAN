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

## Implementation in VULCAN

[`build_atm.Atm.BC_flux`](../Reference/api/build_atm.md#vulcan.build_atm.Atm.BC_flux) reads the fluxes and deposition velocities from files that you
give, and the transport operator and Jacobian apply them. A fixed mixing ratio comes from the configuration, not from a file:

| Condition | Config flag | Input file column(s) | Applied in |
|---|---|---|---|
| Constant top flux | `use_topflux` | `top_BC_flux_file`: species, flux | `diff[-1] += top_flux/dzi[-1]` |
| Constant bottom flux | `use_botflux` | `bot_BC_flux_file`: species, flux, $v_\mathrm{dep}$ | `diff[0] += (bot_flux - y[0]·bot_vdep)/dzi[0]` |
| Deposition velocity | `use_botflux` | `bot_BC_flux_file` (3rd column) | `lhs_jac_*` diagonal term `+bot_vdep/dzi[0]` |
| Diffusion-limited escape | `use_topflux` and `diff_esc` (e.g. `['H']`) | `top_BC_flux_file` must exist, but can be empty | `op.Integration.update_phi_esc` |
| Fixed bottom mixing ratio | `use_fix_sp_bot` (e.g. `{'H2O': 0.00894}`) | none | `op.Ros2.solver` sets the listed species in the bottom layer, `sol[0]`, to the mixing ratio times `atm.n_0[0]` |

### How VULCAN applies escape

The diffusion-limited flux in `update_phi_esc` is computed as
`-Dzz[-1]·y[-1]·(1/Hp[-1] - ms·g[-1]/(Navo·kb·T[-1]))`, which is Eq. (9) with the opposite sign, because `top_flux` counts escape as negative. The escape
flux is at most `max_flux`. A positive value, a flow into the column, has no limit.

- The transport adds `top_flux` only with `use_topflux = True`. With the defaults (`diff_esc = ['H']`, `use_topflux = False`) no
  gas escapes, and VULCAN gives a warning.
- Escape needs molecular diffusion. With `use_moldiff = False`, $D_{zz}$ and the escape flux are 0.
- VULCAN calculates the escape flux after the first step and then every `update_frq` steps. It replaces the flux that the file gives for a
  species in `diff_esc`, so in a run without climate updates the file value acts in the first step only.

### How fixed mixing ratios reach their targets

The solver sets the fixed values after each step and then divides each mixing ratio in the bottom layer by their sum. Take a layer
of pure H$_2$ in which only H$_2$O is fixed, at 0.00894. After the first step the sum is 1.00894, so the ratio is 0.00886. After 3 steps
it is 0.00894. A larger target takes more steps, about 10 for a target of 0.5. The chemistry and the transport also change the number of molecules
in the layer during a step, so a small error remains. It grows with the time step. In a column of H$_2$ with 1 % of CO at 1500 K, with the
bottom at 100 bar, the ratio 0.00894 ends 0.1 % too high. If the fixed values add up to 1, no room is left for other gases. All fixed ratios then stay
low by the share of the other gases that the chemistry forms, 0.2 % for a gas of H$_2$O, CO$_2$, CO and H$_2$ at 2500 K and 100 bar.

### Deposition and the Jacobian

The file `atm/BC_bot_Earth.txt` lists H$_2$SO$_4$ twice, as the original VULCAN does. The second row
replaces the first: H$_2$SO$_4$ gets no prescribed flux, and it leaves the bottom layer with a deposition velocity of 1 cm s$^{-1}$.

A constant-flux term contributes nothing to the Jacobian, but the deposition term **does**
and is therefore included on the diagonal of the left-hand-side matrix in every `lhs_jac_*`
variant that lets the bottom layer change. When all bottom-layer species are held fixed (`solver_fix_all_bot`,
`lhs_jac_*_fix_all_bot`), the entire bottom column of the Jacobian is zeroed and the layer
is reset to its initial (equilibrium) composition each step.

[^cite-hu2012]: R. Hu, S. Seager, W. Bains, *[Photochemistry in Terrestrial Exoplanet Atmospheres. I. Photochemistry Model and Benchmark Cases](https://doi.org/10.1088/0004-637x/761/2/166)*, The Astrophysical Journal, 761, 166, 2012. [SciX](https://scixplorer.org/abs/2012ApJ...761..166H/abstract).
[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
