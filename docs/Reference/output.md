# Output files

VULCAN writes its final state to `output_dir` when the integration ends. The format is chosen
with `save_type` in `config.py`, and the file name with `out_name`:

| `save_type` | File(s) | Contents |
|---|---|---|
| `'netcdf'` | `<out_name>.nc` | Self-describing NetCDF4 file, described below. |
| `'pickle'` | `<out_name>.pkl` | Python pickle of `{'variable', 'atm', 'parameter'}` dicts. Required by `ini_mix = 'vulcan_ini'`, `atm_type = 'vulcan_ini'` and the scripts in `tools/`. |
| `'plain'` | `<out_name>.var`, `.atm`, `.par` | Human-readable text dumps (`str()` of each field). Not intended for parsing. |

`save_type` may also be a list to write several formats from one run; the default
`['pickle', 'netcdf', 'plain']` writes all three. The configuration is always dumped to
`vulcan_cfg.txt` as well. The time evolution saved with `save_evolution = True` is only
written to the pickle and plain-text outputs.

A script that calls `run_vulcan` also gets the final state as the return value. Its `t_time` [s] and
`y_time` [cm$^{-3}$] (step, layer, species) hold every step, or every `save_evo_frq`-th step with
`save_evolution = True`.

## NetCDF file

The file can be read with any NetCDF library, for example:

```python
import xarray as xr

ds = xr.open_dataset('output/example.nc')
ds.x_gas.sel(species='CH4')
```

or with `netCDF4.Dataset('output/example.nc')`.

All quantities are in the **CGS units** used inside VULCAN, and every variable carries
`units` and `long_name` attributes. Along the vertical dimensions, **index 0 is the bottom of
the atmosphere** (highest pressure).

### Dimensions

| Dimension | Size | Present |
|---|---|---|
| `layer` | `nz` (layer centres) | always |
| `level` | `nz + 1` (layer interfaces) | always |
| `species` | number of species in the network | always |
| `reaction` | number of reactions `nr`, forward and reverse | always |
| `atom` | `len(atom_list)` | always |
| `wavelength` | number of spectral bins | `use_photo = True` |

### Atmospheric structure

| Variable | Dimensions | Units | Description |
|---|---|---|---|
| `p` | layer | dyn cm-2 | Pressure at layer centres. |
| `pl` | level | dyn cm-2 | Pressure at interfaces. |
| `tmp` | layer | K | Temperature at layer centres. |
| `z` | layer | cm | Altitude at layer centres. |
| `zl` | level | cm | Altitude at interfaces. Zero at the 1 bar level for gas giants, at the surface if `rocky`. |
| `Kzz` | level | cm2 s-1 | Eddy diffusion coefficient. Defined on interior interfaces only; the two boundary levels are fill values. |
| `vz` | level | cm s-1 | Vertical advection velocity, as `Kzz`. |
| `mean_molecular_weight` | layer | g mol-1 | Mean molecular weight. |
| `number_density_total` | layer | cm-3 | Total number density. |
| `third_body_density` | layer | cm-3 | Third-body density M used in the rate equations. |

### Species

| Variable | Dimensions | Units | Description |
|---|---|---|---|
| `species` | species | | Species names (strings). |
| `molecular_mass` | species | g mol-1 | Molar mass of each species. |
| `N_gas` | layer, species | cm-3 | Final number densities. |
| `x_gas` | layer, species | 1 | Final volume mixing ratios. |
| `N_gas_ini` | layer, species | cm-3 | Initial number densities. |

### Reactions

Reactions are numbered 1 to `nr` as in the (renumbered) network file. Odd IDs are forward
reactions, and each even ID is the reverse of the reaction before it.

| Variable | Dimensions | Units | Description |
|---|---|---|---|
| `reaction_id` | reaction | | Reaction index. |
| `reaction_equation` | reaction | | Equation string, e.g. `H + H + M -> H2 + M`, written explicitly for reverse reactions too. |
| `reaction_type` | reaction | | `thermal`, `photolysis`, `photoionisation` or `condensation`. Reverse reactions inherit the type of their forward reaction. |
| `reaction_is_reverse` | reaction | | Character `'y'` for reverse reactions, else `'n'`. |
| `reaction_order` | reaction | | Number of reactants including M. |
| `rate_coefficient` | layer, reaction | s-1, cm3 s-1 or cm6 s-1 | Rate coefficient k, with units set by `reaction_order` (1, 2 or 3). Photolysis coefficients include `f_diurnal`. Removed and unused reverse reactions are zero. |
| `reaction_rate` | layer, reaction | cm-3 s-1 | Rate k × Π(reactant number densities), with M taken from `third_body_density`. |

The net chemical tendency of each species is recovered by summing `reaction_rate` weighted by
its stoichiometric coefficients (products minus reactants). This reproduces the chemical
source term that VULCAN integrates.

### Radiation (`use_photo = True`)

| Variable | Dimensions | Units | Description |
|---|---|---|---|
| `wavelength` | wavelength | nm | Spectral grid (non-uniform: `dbin1` below `dbin_12trans`, `dbin2` above). |
| `ba_actinic` | layer, wavelength | photons cm-2 s-1 nm-1 | Actinic flux at layer centres. |
| `ba_D_SW` | level, wavelength | erg cm-2 s-1 nm-1 | Attenuated direct stellar beam, not multiplied by cos(zenith angle). |
| `ba_U_LW` | level, wavelength | erg cm-2 s-1 nm-1 | Upward diffuse (scattered) flux. |
| `ba_D_LW` | level, wavelength | erg cm-2 s-1 nm-1 | Downward diffuse (scattered) flux. |
| `optdepth` | level, wavelength | 1 | Vertical optical depth from the top of the atmosphere. |

### Element conservation

| Variable | Dimensions | Units | Description |
|---|---|---|---|
| `atom` | atom | | Element names. |
| `atom_initial` | atom | cm-3 | Initial element number density, summed over layers. |
| `atom_sum` | atom | cm-3 | Final element number density, summed over layers. |
| `atom_loss` | atom | 1 | Fraction of the atoms in the column that the steps of the run lost or made in total, with the layer heights as weights; positive when atoms were made. Fluxes through the ends of the column do not count. See [time steps](../Explanations/time_steps.md#how-the-atoms-are-counted). |
| `atom_conden` | atom | cm-3 | Element number density in condensates. |

### Global attributes

| Attribute | Description |
|---|---|
| `title` | Short description of the file. |
| `vulcan_version`, `date_created` | Code version and UTC creation time. |
| `hostname`, `username` | Machine and user that wrote the file. |
| `network`, `atom_list` | Chemical network file and elements. |
| `end_case`, `termination` | How the run ended: 1 converged, 2 `runtime` limit, 3 `count_max` limit, 4 `agni_max_calls` reached with the temperature still changing. |
| `climate_updates`, `climate_max_rel_dT` | Number of climate updates, and $\max \lvert \Delta T \rvert / T$ of each (the second only when there was one). |
| `steps`, `model_time_s`, `dt_s` | Number of steps, final model time and step size. |
| `linear_solve_repeats` | Linear solves that were repeated with row exchange, see [time steps](../Explanations/time_steps.md#how-the-solve-is-checked). |
| `steps_refused_by_solve` | Steps that were repeated because the linear system had no accurate solution. |
| `longdy`, `longdydt` | The change of the gases and its rate (s$^{-1}$) in the last test for a [steady state](../Explanations/basic_equations.md#when-a-run-counts-as-steady) that had a complete window. After a climate update they can be from before it. `longdy / longdydt` is the length of this window in s. Both are 1 when no test had one, and 0 when no gas changed. |
| `wall_time_s` | Wall-clock run time. |
| `Rp`, `gs`, `r_star`, `orbit_radius`, `sl_angle`, `f_diurnal`, `nz`, `P_b`, `P_t` | Planet, star and grid configuration values, in the units of `Config`. |
| `rocky`, `use_photo`, `use_ion`, `use_condense`, `use_moldiff` | Configuration switches, stored as the characters `'y'` or `'n'`. |

The full configuration is written separately to `vulcan_cfg.txt`.

!!! note "Consistency of rate coefficients"
    The photolysis rate coefficients belong to the composition at the start of the last step. With
    `final_update_photo_frq` above 1 they can be older. With a climate model, every climate
    update re-evaluates the rate coefficients at the new temperature.
