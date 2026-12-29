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

## NetCDF file

The file can be read with any NetCDF library, for example:

```python
import xarray as xr

ds = xr.open_dataset('output/example.nc')
ds.x_gas.sel(species='CH4')
```

or with `netCDF4.Dataset('output/example.nc')`.

All quantities are in the **CGS units** used inside VULCAN, with wavelengths in nm. Every variable
has a `long_name` attribute, and every variable that holds a physical quantity has `units`. Along the vertical dimensions, **index 0 is the bottom of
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
| `zl` | level | cm | Altitude at interfaces. Zero at the interface closest to 1 bar in log pressure, or at the bottom if `rocky` or if `P_b` is less than 1 bar. |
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
| `rate_coefficient` | layer, reaction | cm^(3*(reaction_order-1)) s-1 | Rate coefficient k: s-1, cm3 s-1 or cm6 s-1 for `reaction_order` 1, 2 or 3. Photolysis coefficients include `f_diurnal`. Removed and unused reverse reactions are zero. With molecular diffusion, [condensation](../Explanations/condensation.md) can restore a removed rate only for a matching reaction of a gas in `condense_sp` outside `use_relax`. |
| `reaction_rate` | layer, reaction | cm-3 s-1 | Rate k × Π(reactant number densities), with M taken from `third_body_density`. |

The net chemical tendency of each species is recovered by summing `reaction_rate` weighted by
its stoichiometric coefficients (products minus reactants). This reproduces the chemical
source term that VULCAN integrates.

### Radiation (`use_photo = True`)

| Variable | Dimensions | Units | Description |
|---|---|---|---|
| `wavelength` | wavelength | nm | Spectral grid: spacing `dbin1` below `dbin_12trans` and `dbin2` above, or `dbin1` throughout when `dbin_12trans` lies outside the grid. |
| `ba_ACTINIC` | layer, wavelength | photons cm-2 s-1 nm-1 | Actinic flux at layer centres. |
| `ba_D_DIRECT` | level, wavelength | erg cm-2 s-1 nm-1 | Attenuated direct stellar beam, not multiplied by cos(zenith angle). |
| `ba_U_DIFFUSE` | level, wavelength | erg cm-2 s-1 nm-1 | Upward diffuse (scattered) flux. |
| `ba_D_DIFFUSE` | level, wavelength | erg cm-2 s-1 nm-1 | Downward diffuse (scattered) flux. |
| `optdepth` | level, wavelength | 1 | Vertical optical depth from the top of the atmosphere. |

### Element conservation

| Variable | Dimensions | Units | Description |
|---|---|---|---|
| `atom` | atom | | Element names. |
| `atom_initial` | atom | cm-3 | Initial element number density, summed over layers. |
| `atom_sum` | atom | cm-3 | Final element number density, summed over layers. |
| `atom_loss` | atom | 1 | Fractional change, (`atom_sum` − `atom_initial`) / `atom_initial`. |
| `atom_conden` | atom | cm-3 | Placeholder for the elements in condensates: always 0, no part of the code fills it. |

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
| `longdy`, `longdydt` | Final values of the convergence measures. |
| `wall_time_s` | Wall-clock run time. |
| `Rp`, `gs`, `r_star`, `orbit_radius`, `sl_angle`, `f_diurnal`, `nz`, `P_b`, `P_t` | Planet, star and grid configuration values, in the units of `Config`. |
| `rocky`, `use_photo`, `use_ion`, `use_condense`, `use_moldiff` | Configuration switches, stored as the characters `'y'` or `'n'`. |

The full configuration is written separately to `vulcan_cfg.txt`.

!!! note "Consistency of rate coefficients"
    Photolysis rate coefficients are not updated at every step, but when the number of the step is a multiple of
    `ini_update_photo_frq`. Once the run is close to steady state, the interval is `final_update_photo_frq` instead.
    The coefficients can therefore lag the final abundances by some steps. Just after the change of the interval, the
    lag can exceed `final_update_photo_frq` steps. A climate update changes the thermal rates at once, but active condensation rates change only after the next step, if the run continues.
