# API overview

This is an overview of VULCAN's API for reference while developing or extending the code.
If you want to understand the underlying model rather than the code structure, see the
[model overview](../../Explanations/model_overview.md).

## Source tree

```text
src/vulcan
├── __init__.py        # package entry point: exposes Config, run_vulcan, __version__
├── vulcan.py           # CLI driver: run_vulcan / run_cli (the `-n` flag skips network regeneration)
├── config.py           # Config class: every run parameter (see Configuration parameters)
├── store.py            # Variables, AtmData, Parameters: the runtime state containers
├── build_atm.py        # InitialAbun, Atm: atmosphere setup, composition, diffusion coefficients
├── make_chem_funs.py   # parses the network file and generates chem_funs.py
├── chem_funs.py         # generated: chemdf, Gibbs, symjac/neg_symjac, spec_list, ni, nr
├── op.py                # ReadRate, Integration, ODESolver, Ros2, Output: the numerical core
├── water_hold.py        # WaterHold: the water of clouds that a climate model rained out
├── climate.py           # climate-hook interface: ClimateUpdate, regridding, composition map
├── agni.py              # AgniClimate: the climate hook for the AGNI radiative-convective model
├── netcdf.py            # write_netcdf: the NetCDF output file
├── plot.py              # live, final, T-P and time evolution plots
├── phy_const.py         # physical constants (cgs; hc in erg nm)
├── paths.py             # VULCAN_DIR, THERMO_DIR, CROSS_DIR and other path resolution
└── logs.py              # logging setup
```

!!! warning "`chem_funs.py` is generated, not version-controlled source"
    `chem_funs.py` does not contain hand-written code. It is (re)written by
    `make_chem_funs.make_all` from the active reaction network at every run without `-n`,
    also when the network did not change. If you are reading the API reference for
    this module, keep in mind its contents depend on `config.network`.

## Modules by role

### Running a model

| Module | Key entry points | Reference |
|---|---|---|
| `vulcan` | `run_vulcan`, `run_cli` | [API](vulcan.md) |
| `config` | `Config` | [API](config.md) · [Parameter reference](../config.md) |
| `make_chem_funs` | `make_all` (and the lower-level `make_chemdf`, `make_jac`, `make_neg_jac`, `make_Gibbs`, `check_conserv`, `check_duplicate`) | [API](make_chem_funs.md) |

### State and atmosphere

| Module | Key classes | Reference |
|---|---|---|
| `store` | `Variables`, `AtmData`, `Parameters` | [API](store.md) |
| `build_atm` | `InitialAbun`, `Atm` | [API](build_atm.md) |
| `chem_funs` *(generated)* | `chemdf`, `Gibbs`, `symjac`, `neg_symjac`, `spec_list` | - |

### Numerical core

| Module | Key classes | Reference |
|---|---|---|
| `op` | `ReadRate`, `Integration`, `ODESolver`, `Ros2`, `Output` | [API](op.md) |
| `water_hold` | `WaterHold`, `cloud_layers`, `check_hold_config` | [API](water_hold.md) |
| `climate` | `ClimateUpdate`, `regrid_temperature`, `regrid_kzz`, `map_composition` | [API](climate.md) |
| `agni` | `AgniClimate` (optional, used when `agni_call_frq > 0` and no hook is given) | [API](agni.md) |

### Output

| Module | Key entry points | Reference |
|---|---|---|
| `netcdf` | `write_netcdf`, `compute_reaction_rates` | [API](netcdf.md) · [Output files](../output.md) |
| `plot` | `plot_TP` and the plots of the mixing ratios | - |

### Utilities

| Module | Contents | Reference |
|---|---|---|
| `phy_const` | Physical constants in cgs units, except `hc` in erg nm (`kb`, `Navo`, `hc` and others) | [API](phy_const.md) |
| `paths` | `VULCAN_DIR`, `THERMO_DIR`, `CROSS_DIR` and related path constants | [API](paths.md) |
| `logs` | Logger configuration (`fwl.*` loggers) | [API](logs.md) |
