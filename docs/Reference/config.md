# Configuration parameters

Every VULCAN run is controlled by the `Config` class in `src/vulcan/config.py`. Each setting
is an attribute (`self.<name>`); edit the file, then run the model. The defaults shown below
are the shipped configuration, which describes the hot Jupiter **HD 189733b**.

!!! info "Conventions"
    - **Units are cgs** unless stated otherwise: pressure in dyne cm$^{-2}$ (1 bar = $10^6$ dyne
      cm$^{-2}$), gravity in cm s$^{-2}$, $K_{zz}$ and diffusion in cm$^2$ s$^{-1}$, fluxes in
      molecules cm$^{-2}$ s$^{-1}$, number density in cm$^{-3}$, time in seconds.
    - Stellar/orbital quantities are the exception: `r_star` in $R_\odot$, `orbit_radius` in au,
      `Rp` in cm, `sl_angle` in radians.
    - Calling `vulcan_cfg.write_file()` dumps the **active** configuration to
      `output/vulcan_cfg.txt`, which is the surest record of what a run actually used.

---

## Chemistry & network

| Parameter | Default | Description |
|---|---|---|
| `atom_list` | `['H', 'O', 'C']` | Elements tracked by the run. **Must match the network and composition file.** |
| `network` | `thermo/CHO_photo_network.txt` | Path to the reaction network file (the default is prefixed with `VULCAN_DIR`). |
| `use_lowT_limit_rates` | `False` | If `True`, apply low-temperature limits to the reaction rate coefficients. |
| `remove_list` | `[]` | Reaction indices to switch off, given in forward/reverse pairs, e.g. `[1, 2]`. |

!!! warning "Keep `atom_list` and `network` consistent"
    VULCAN uses `atom_list` for the totals of each element that it follows during a run and for
    the FastChem setup with `use_solar = False`. A network with more elements (for example N or S)
    needs an updated `atom_list` and, with `use_solar = False`, the abundances of these elements.
    `ini_mix = 'eq'` always needs `'H'` in the list.

---

## Atmospheric grid & background

| Parameter | Default | Description |
|---|---|---|
| `nz` | `50` | Number of vertical layers. Higher = finer resolution but slower. |
| `P_b` | `1e8` | Pressure at the bottom boundary (dyne cm$^{-2}$); default $\approx$ 100 bar. |
| `P_t` | `1e-2` | Pressure at the top boundary (dyne cm$^{-2}$); default $\approx 10^{-8}$ bar. |
| `atm_base` | `'H2'` | Background gas (`'H2'`, `'N2'`, `'O2'`, `'CO2'`); sets the molecular-diffusion reference coefficients and viscosity. `'H2O'` has a viscosity but no diffusion coefficients, so it needs `use_moldiff = False`. |
| `rocky` | `False` | If `False`, `gs` is the gravity at the interface closest to 1 bar in log pressure (gas giants); if `True`, `gs` is the surface gravity. With `P_b` less than 1 bar, `gs` applies at the bottom in both cases. |
| `gs` | `2140.0` | Gravitational acceleration (cm s$^{-2}$) at the surface or at 1 bar, see `rocky`. |
| `Rp` | `1.138  R_J` | Planetary radius (cm). |

---

## Temperature-pressure profile

| Parameter | Default | Description |
|---|---|---|
| `atm_type` | `'file'` | T-P source: `'file'`, `'analytical'`, `'isothermal'`, `'vulcan_ini'`, `'table'`. |
| `atm_file` | `atm/atm_HD189_Kzz.txt` | Atmosphere file (P, T, and optionally $K_{zz}$, $v_z$) when `atm_type='file'`. |
| `Tiso` | `1000.0` | Isothermal temperature (K) when `atm_type='isothermal'`. |
| `para_anaTP` | `[120, 1500, 0.1, 0.02, 1.0, 1.0]` | Analytic T(P) parameters `[T_int, T_irr, ka_0, ka_s, beta_s, beta_l]` (Heng et al. (2014)[^cite-heng2014]) when `atm_type='analytical'`. |

---

## Input files

| Parameter | Default | Description |
|---|---|---|
| `sflux_file` | `atm/stellar_flux/sflux-HD189_Moses11.txt` | Stellar flux at the stellar surface (scaled to the planet internally). |
| `top_BC_flux_file` | `atm/BC_top.txt` | Top boundary-condition file (read only if `use_topflux`): species, flux. The default file does not exist; give your own or one of `atm/BC_top_*.txt`. |
| `bot_BC_flux_file` | `atm/BC_bot.txt` | Bottom boundary-condition file (read only if `use_botflux`): species, flux, deposition velocity; further columns are ignored. The name of every species must be in the network. The default file does not exist; give your own or one of `atm/BC_bot_*.txt`. |

---

## Initialization & elemental abundances

| Parameter | Default | Description |
|---|---|---|
| `ini_mix` | `'eq'` | Initial composition: `'eq'` (FastChem equilibrium), `'const_mix'`, `'const_lowt'`, `'vulcan_ini'`, `'table'`. |
| `const_mix` | `{...}` | Well-mixed initial mixing ratios, used when `ini_mix='const_mix'`. |
| `vul_ini` | `'_unset_'` | Path to a previous run (pickle/table) for `ini_mix='vulcan_ini'`/`'table'` and `atm_type='vulcan_ini'`/`'table'`. |
| `use_solar` | `True` | If `True`, FastChem uses built-in protosolar abundances; the custom `*_H` values below are ignored. Read only with `ini_mix='eq'`. |
| `fastchem_met_scale` | `1.0` | Factor on the solar abundances of the elements that are not in `atom_list`, helium excluded (used only when `ini_mix='eq'` and `use_solar=False`). |
| `O_H`, `C_H`, `N_H`, `S_H` | `5.37e-4`, `2.95e-4`, `7.08e-5`, `1.41e-5` | Custom elemental abundances relative to H, for the elements in `atom_list`. Used when `ini_mix='eq'` and `use_solar=False`; `ini_mix='const_lowt'` reads `O_H`, `C_H`, `N_H` and `He_H` whatever the value of `use_solar`. |
| `He_H` | `0.0838` | Helium-to-hydrogen ratio. With `ini_mix='eq'` and `use_solar=False` it is used only when `'He'` is in `atom_list`; otherwise helium keeps its solar abundance. `ini_mix='const_lowt'` always reads it. |

!!! warning "Custom abundances require `use_solar = False`"
    With `ini_mix = 'eq'` and the default `use_solar = True`, FastChem starts from solar abundances
    and `C_H`, `O_H`, `N_H`, `S_H` and `He_H` are not used. With `use_solar = False`, the C/O ratio
    is `C_H / O_H`.

---

## Photochemistry & radiation

| Parameter | Default | Description |
|---|---|---|
| `use_photo` | `True` | Enable photochemistry (optical depth, actinic flux, photolysis). |
| `use_ion` | `False` | Enable photoionization and charge balance. |
| `r_star` | `0.805` | Stellar radius ($R_\odot$), for flux scaling. |
| `orbit_radius` | `0.03142` | Orbital distance (au), for flux scaling. |
| `sl_angle` | $48^\circ$ (rad) | Stellar zenith angle $\theta$ (radians). |
| `f_diurnal` | `1.0` | Diurnal-averaging factor (`1.0` tidally locked, `0.5` rotating, e.g. Earth). |
| `scat_sp` | `['H2', 'He']` | Species included in Rayleigh scattering. |
| `T_cross_sp` | `[]` | Species using temperature-dependent UV cross sections (need per-temperature files; a species without them stops the run). |
| `edd` | `0.5` | First Eddington coefficient $\bar\epsilon$ for the two-stream radiative transfer. |
| `dbin1` | `0.1` | Wavelength bin width (nm) below `dbin_12trans`. |
| `dbin2` | `2.0` | Wavelength bin width (nm) above `dbin_12trans`. |
| `dbin_12trans` | `240.0` | Wavelength (nm) where the bin width switches from `dbin1` to `dbin2`. |
| `ini_update_photo_frq` | `100` | Initial step interval for recomputing the actinic flux/optical depth. |
| `final_update_photo_frq` | `5` | Step interval near convergence. |

---

## Vertical mixing & transport

| Parameter | Default | Description |
|---|---|---|
| `use_Kzz` | `True` | Enable eddy diffusion. |
| `Kzz_prof` | `'file'` | $K_{zz}$ source: `'file'`, `'const'`, `'Pfunc'` (Tsai et al. (2021)[^cite-tsai2021] form), `'JM16'` (Moses et al. (2016)[^cite-moses2016] form), `'climate'` (from the climate model at each climate update; needs a climate hook or `agni_call_frq > 0`). |
| `const_Kzz` | `1e10` | Constant $K_{zz}$ (cm$^2$ s$^{-1}$), used **only** when `Kzz_prof='const'`. |
| `K_max`, `K_p_lev` | `1e5`, `0.1` | Parameters for `Kzz_prof='Pfunc'`. |
| `use_vz` | `True` | Enable vertical advection. |
| `vz_prof` | `'const'` | Vertical-wind source: `'const'` or `'file'`. |
| `const_vz` | `0.0` | Constant vertical velocity (cm s$^{-1}$) when `vz_prof='const'`. |
| `use_moldiff` | `True` | Include molecular + thermal diffusion. |
| `use_vm_mol` | `False` | Upwind molecular-diffusion scheme -- **under development, must stay `False`** (raises an error otherwise). |
| `update_frq` | `100` | Step interval for updating mean molecular weight and layer thicknesses. |

!!! warning "`const_Kzz` only applies with `Kzz_prof = 'const'`"
    Under the default `Kzz_prof = 'file'`, the value comes from `atm_file` and `const_Kzz` is
    ignored. (The `'JM16'` profile additionally expects a `K_deep` value to be set.)

---

## Boundary conditions

| Parameter | Default | Description |
|---|---|---|
| `use_topflux` | `False` | Apply constant top-boundary fluxes from `top_BC_flux_file`. |
| `use_botflux` | `False` | Apply bottom fluxes and deposition velocities from `bot_BC_flux_file`. |
| `use_fix_sp_bot` | `{}` | Mixing ratios of the listed species in the bottom layer, e.g. `{'H2O': 0.00894}`. |
| `diff_esc` | `['H']` | Species given diffusion-limited escape at the top boundary. Needs `use_topflux = True`. |
| `max_flux` | `1e13` | Cap on the diffusion-limited escape flux (molecules cm$^{-2}$ s$^{-1}$). |

---

## Condensation & settling

| Parameter | Default | Description |
|---|---|---|
| `use_condense` | `False` | Enable condensation/evaporation. |
| `use_settling` | `False` | Enable gravitational particle settling. With a species in `non_gas_sp`, a run without `use_moldiff = True` is refused. |
| `use_ini_cold_trap` | `False` | Lower the start composition of each species in `condense_sp` to its saturation mixing ratio, and give the layers above the cold trap the value of the trap. Needs `use_condense = True`. Not used with `ini_mix = 'table'` or `'vulcan_ini'`. |
| `use_relax` | `[]` | Species that condense by relaxation in place of the growth rate: `'H2O'`, `'NH3'`, each also in `condense_sp`. Any other name is refused. Needs `use_condense = True` and `use_moldiff = True`. |
| `condense_sp` | `[]` | Species allowed to condense (e.g. `'H2O'`, `'NH3'`, `'S2'`, `'S8'`). |
| `non_gas_sp` | `[]` | Condensate (non-gaseous) species, excluded from gas-phase mixing ratios. |
| `r_p` | `{'H2O_l_s': 5e-3}` | Particle radius (cm) per condensate. |
| `rho_p` | `{'H2O_l_s': 1}` | Particle density (g cm$^{-3}$) per condensate. |
| `humidity` | `1.0` | Relative-humidity multiplier on the H$_2$O saturation. |
| `hold_water_clouds` | `[]` | Clouds whose water a climate model rained out: one pair of pressures (base, cold trap) for each cloud in dyn cm$^{-2}$, base first. The layers whose centre lies between them keep the water of the start, see the [limits](../Explanations/held_water.md#limits). Not possible with `use_ion`, with a network that has charged species, with a climate update, with a vertical wind (`use_vz` with `vz_prof = 'file'` or a nonzero `const_vz`), with `use_vm_mol`, with H$_2$O in `non_gas_sp`, or, with `use_condense = True`, with H$_2$O in `condense_sp` or a non-empty `use_relax` or `fix_species`. |
| `start_conden_time` | `0.0` | Condensation starts with the first step that begins at this time (s) or later; its rates act from the next step on. |
| `stop_conden_time` | `1e5` | Time (s). It acts only with a non-empty `fix_species`: after it, these species are held, and settling, relaxation and the update of the condensation rates stop. A condensation reaction without relaxation keeps its last rate coefficient where its species are not held. Without `fix_species`, condensation continues to the end of the run. |
| `fix_species` | `[]` | Condensable species to hold fixed once `stop_conden_time` is reached. |
| `fix_species_from_coldtrap_lev` | `False` | If `True`, hold each gas in `fix_species` fixed only below its cold-trap level, and each condensate in all layers; otherwise fix the whole column. Each species must be in `condense_sp` or `non_gas_sp`. |

---

## AGNI climate coupling (optional)

| Parameter | Default | Description |
|---|---|---|
| `agni_call_frq` | `0` | Solver steps between climate updates. Without a climate hook, `0` disables the coupling and a value $> 0$ couples to AGNI. With a hook passed to `run_vulcan`, `0` updates the climate once before the integration and at each steady state. |
| `agni_T_rtol` | `1e-2` | The run ends when the climate update made at a steady state changes the temperature by at most this fraction in every layer, $\max \lvert \Delta T \rvert / T$; it saves the state from before that update. A larger change restarts the step size from `dttry`. |
| `agni_max_calls` | `10` | Climate updates made at steady states before the run stops with `end_case = 4`. |
| `agni_dir` | `''` | AGNI folder; empty means `VULCAN/AGNI`. When AGNI is already loaded in the Julia session, the loaded code is used and this folder gives only the data files, such as `spectral_file`. |
| `agni_sol_type` | `3` | AGNI surface condition: 1 fixed surface temperature, 2 conductive skin, 3 internal flux `agni_flux_int`, 4 target OLR. |
| `agni_flux_int` | `0.0` | Internal flux for `agni_sol_type = 3` (W m$^{-2}$). |
| `solve_rce` | `False` | If `True`, AGNI solves radiative-convective equilibrium; else VULCAN's temperature is kept and AGNI only fills $K_{zz}$ from it. |
| `spectral_file` | `'greygas'` | AGNI spectral file (or grey-gas solution). |
| `use_rayleigh` | `False` | Include Rayleigh scattering in AGNI. |
| `surf_albedo` | `0.0` | Surface albedo. |
| `Tsurf_guess` | `2000.0` | Initial surface-temperature guess (K). |
| `agni_atol`, `agni_rtol` | `1e-3`, `1e-3` | AGNI convergence tolerances. |
| `agni_nlev` | `60` | Number of AGNI atmospheric levels. |

---

## Steady-state & convergence

| Parameter | Default | Description |
|---|---|---|
| `yconv_cri` | `0.01` | Threshold on the long-term relative change of mixing ratios. |
| `slope_cri` | `1e-4` | Threshold on the rate of that change. |
| `yconv_min` | `0.1` | Relaxed convergence threshold (paired with an internal minimum slope). |
| `flux_cri` | `0.1` | Threshold on the actinic-flux change for convergence (photochemistry runs). |
| `flux_atol` | `1.0` | Actinic-flux floor below which changes are ignored (photons cm$^{-2}$ s$^{-1}$ nm$^{-1}$). |
| `st_factor` | `0.5` | The convergence test looks back to this fraction of the current simulation time. |
| `conv_step` | `500` | The convergence test looks back over at most this number of saved steps. |
| `conver_ignore` | `[]` | Species excluded from the convergence test (e.g. sinkless species like HC$_3$N). |

---

## ODE solver & time stepping

| Parameter | Default | Description |
|---|---|---|
| `dttry` | `1e-6` | Initial time step (s). |
| `dt_min`, `dt_max` | `1e-8`, `1e18` | Bounds on the time step (s). |
| `dt_var_min`, `dt_var_max` | `0.5`, `2.0` | Per-step shrink/grow factors. |
| `trun_min` | `1e2` | Minimum simulated time (s) before convergence is allowed. |
| `runtime` | `1e22` | Maximum simulated time (s). |
| `count_min`, `count_max` | `120`, `30000` | Minimum/maximum number of steps. |
| `rtol` | `0.25` | Relative tolerance controlling Rosenbrock step size. |
| `use_adapt_rtol` | `True` | Adapt `rtol` from element loss during the run. |
| `rtol_min`, `rtol_max` | `0.02`, `2.5` | Bounds for the adaptive `rtol`. |
| `post_conden_rtol` | `0.1` | With `use_condense = True`, VULCAN sets `rtol` to this value once when it fixes the species in `fix_species` at `t >= start_conden_time` and `t > stop_conden_time`. The default `use_adapt_rtol = True` allows further changes. |
| `atol` | `1e-1` | Absolute number-density floor for error control. |
| `mtol` | `1e-22` | Minimum mixing ratio considered. |
| `mtol_conv` | `1e-20` | Minimum mixing ratio considered for convergence. |
| `pos_cut`, `nega_cut` | `0`, `-1.0` | Each step sets densities in `[nega_cut, pos_cut)` to zero, along with other negative densities where the total gas density is positive (see [the electron exception](../Explanations/basic_equations.md)). |
| `loss_eps` | `1e-1` | Per-step element-conservation tolerance (steps exceeding it are rejected). |

---

## Output, logging & plotting

| Parameter | Default | Description |
|---|---|---|
| `output_dir` | `output/` | Output directory (created at runtime). |
| `plot_dir` | `output/plot/` | Plot directory. |
| `out_name` | `'example'` | Output file stem; the extension is set by `save_type`. A trailing `.pkl` or `.nc` is stripped. |
| `clean_output` | `True` | Wipe the output directory at startup. |
| `save_type` | `['pickle', 'netcdf', 'plain']` | Output format(s): `'netcdf'` (`.nc`, see [Output files](output.md)), `'pickle'` (`.pkl`), `'plain'` (human-readable `.var`/`.atm`/`.par` text), or a list such as `['netcdf', 'pickle']`. Replaces the deprecated `output_humanread`. |
| `save_evolution` | `False` | Save the time evolution (`y_time`, `t_time`), in the pickle and plain-text outputs only. NumPy shortens large arrays in the plain-text output, so use the pickle for these values. |
| `save_evo_frq` | `10` | Step interval for storing evolution data. |
| `log_level` | `'INFO'` | Logging verbosity (`'DEBUG'`, `'INFO'`, `'WARNING'`, `'ERROR'`). |
| `use_print_prog`, `print_prog_num` | `True`, `20` | Print progress, and how often (steps). |
| `use_print_delta` | `False` | Print the largest truncation error each progress step. |
| `plot_TP` | `True` | Plot the T-P/$K_{zz}$ profile at startup. |
| `use_live_plot`, `live_plot_frq` | `True`, `50` | Live mixing-ratio plotting and its step interval. |
| `use_plot_end`, `use_plot_evo` | `True`, `True` | Plot final profiles / time evolution at the end. |
| `plot_height` | `False` | Plot against height instead of pressure. |
| `plot_fmt` | `'png'` | File format of the plots, a name that matplotlib knows. |
| `plot_spec` | `['H2','H','H2O','CH4','CO','CO2','C2H2']` | Species to plot. |
| `plot_dpi` | `130` | Figure resolution. |

!!! warning "`clean_output` on networked filesystems"
    On NFS home directories (e.g. HPC clusters), `clean_output = True` can fail with
    `OSError: [Errno 39] Directory not empty` because the open log file is silly-renamed during
    the directory wipe. Set `clean_output = False`, or point `output_dir`/`plot_dir` at local
    scratch.

[^cite-heng2014]: K. Heng, J. M. Mendonça, J.-M. Lee, *[Analytical Models of Exoplanetary Atmospheres. II. Radiative Transfer via the Two-stream Approximation](https://doi.org/10.1088/0067-0049/215/1/4)*, The Astrophysical Journal Supplement Series, 215, 4, 2014. [SciX](https://scixplorer.org/abs/2014ApJS..215....4H/abstract).
[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
[^cite-moses2016]: J. I. Moses, M. S. Marley, K. Zahnle, M. R. Line, J. J. Fortney, T. S. Barman, C. Visscher, N. K. Lewis, M. J. Wolff, *[On the Composition of Young, Directly Imaged Giant Planets](https://doi.org/10.3847/0004-637x/829/2/66)*, The Astrophysical Journal, 829, 66, 2016. [SciX](https://scixplorer.org/abs/2016ApJ...829...66M/abstract).
