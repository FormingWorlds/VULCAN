# VULCAN in PROTEUS

PROTEUS models how the interior and the atmosphere of a rocky planet evolve. Its climate model AGNI gives a profile of
temperature and pressure. On that profile VULCAN integrates the thermal chemistry, the light and the mixing towards a
steady state. It does this for each selected snapshot, a state of the PROTEUS run saved at one time. This page explains how PROTEUS
prepares the inputs, starts VULCAN and stores the results. It also shows how VULCAN can update the climate during a run.
To enable the chemistry, follow [Use VULCAN in PROTEUS](../How-to/use_in_proteus.md).
The [PROTEUS framework](https://proteus-framework.org/PROTEUS) has its own documentation.

Two functions in PROTEUS connect the codes. The
[chemistry wrapper](https://github.com/FormingWorlds/PROTEUS/blob/main/src/proteus/atmos_chem/wrapper.py)
(`run_chemistry`) calls the
[VULCAN dispatcher](https://github.com/FormingWorlds/PROTEUS/blob/main/src/proteus/atmos_chem/vulcan.py)
(`run_vulcan`) for each selected snapshot. The PROTEUS documentation describes the
[wider architecture](https://proteus-framework.org/PROTEUS/Explanations/code_architecture.html) and includes a
[flowchart](https://proteus-framework.org/PROTEUS/Explanations/code_architecture.html#architecture-diagram).

!!! info "When the chemistry runs"
    `atmos_chem.mode` and `atmos_chem.times` select the runs:

    - **`mode = "none"`** (the default): the simulation runs no chemistry. The command `proteus offchem`
      starts it later on the saved output, also after a run with another mode.
    - **`mode = "offline"`**: the chemistry runs after the main PROTEUS loop has ended.
    - **`mode = "online"`**: not implemented yet; PROTEUS refuses the config.

    `times` selects the snapshots: `"end"` (the latest one, the default), `"all"`, a list of times in years or a
    table of helpfile columns. VULCAN runs once for each, but not for a snapshot without an atmosphere or with a surface
    pressure below `atmos_clim.agni.psurf_thresh`. See
    [Atmospheric chemistry with VULCAN](https://proteus-framework.org/PROTEUS/How-to/usage_postprocessing.html#atmospheric-chemistry-with-vulcan)
    in the PROTEUS documentation.

!!! warning "AGNI-only support"
    VULCAN chemistry is only supported when `atmos_clim.module = "agni"`. With any other climate module
    the dispatcher logs a warning and returns `False`, and PROTEUS then stops the chemistry with an error.

---

## Step-by-step flow

The flowchart shows how the dispatcher handles one snapshot. A VMR is a volume mixing ratio, the fraction of gas molecules of one species.
With `proteus offchem --grid`, if any VULCAN case sets `make_funs = true`, PROTEUS compiles the shared network once before the cases start.
The dispatcher then skips compilation for every snapshot.

```mermaid
flowchart TD
    Start([<b>Start of the chemistry of one snapshot</b>])

    Guard1{"AGNI used?"}
    Abort1["<b>Abort</b> with warning"]

    ReadAtmos["<b>Read atmosphere data:</b>\nRead <em>p</em>, <em>T</em>, <em>VMR</em>s, <em>Kzz</em>\nfrom AGNI output at <code>hf_row['Time']</code>"]

    WriteInputs["<b>Write VULCAN input files</b> to <code>offchem/</code>:\n<code>star.dat</code> (stellar spectrum)\n<code>profile.dat</code> (<em>T</em>-<em>P</em>-<em>Kzz</em>)\n<code>vmrs.dat</code> (mixing ratios)"]

    BuildConfig["<b>Build VULCAN config:</b>\nSet network, species, boundary\nconditions, transport, convergence\nand time-stepping parameters"]

    MakeFuns{"<code>make_funs = true</code> <b>and</b> first snapshot\n<b>and</b> no prior grid compilation?"}
    Compile["<b>vulcan.make_chem_funs.make_all</b>\nCompile the network"]

    RunVULCAN["<b>vulcan.run_vulcan</b>\nIntegrate chemical kinetics to steady state"]

    CheckOutput{"NetCDF output\nexists?"}
    Fail["<b>Fail</b> with warning"]

    ParseOutput["<b>Move the output</b> to <code>data/&lt;time&gt;_chem.nc</code>\nRead <em>T</em>, <em>p</em>, <em>z</em>, <em>Kzz</em> and per-species <em>VMR</em> arrays"]

    WriteCSV["<b>Write human-readable CSV</b>\n<code>offchem/vulcan_&lt;time&gt;.csv</code>"]

    Done([<b>Success</b>])

    Start --> Guard1
    Guard1 -->|no| Abort1
    Guard1 -->|yes| ReadAtmos
    ReadAtmos --> WriteInputs
    WriteInputs --> BuildConfig
    BuildConfig --> MakeFuns
    MakeFuns -->|yes| Compile
    MakeFuns -->|no| RunVULCAN
    Compile --> RunVULCAN
    RunVULCAN --> CheckOutput
    CheckOutput -->|no| Fail
    CheckOutput -->|yes| ParseOutput
    ParseOutput --> WriteCSV
    WriteCSV --> Done

```

PROTEUS clears the folder `offchem/` once, before the first snapshot.

---

## Inputs read from PROTEUS

!!! warning "Unit conventions"
    VULCAN uses CGS units internally. On the way in, the dispatcher converts pressures (Pa → dyn cm$^{-2}$,
    $\times$10), the planet radius and the surface gravity (m → cm, $\times$100), and eddy diffusivities
    (m$^{2}$ s$^{-1}$ → cm$^{2}$ s$^{-1}$, $\times$10$^{4}$). In the CSV file that it writes, the pressure is in Pa and
    the height in m, and the eddy diffusivity stays in cm$^{2}$ s$^{-1}$.

At each call, the dispatcher reads the current atmospheric state produced by AGNI via
`read_atmosphere_data`, requesting the following keys:

| Key | Description | Treatment |
|---|---|---|
| `pl` | Pressure at level edges (Pa) |$\times$10 → dyn cm$^{-2}$ |
| `p` | Pressure at layer centres (Pa) | Grid of the mixing ratios, $\times$10 → dyn cm$^{-2}$ |
| `tmpl` | Temperature at level edges (K) | Raised to 180 K where it is colder |
| `Kzz` | Eddy diffusivity profile (m$^{2}$ s$^{-1}$) | $\times$10$^{4}$ → cm$^{2}$ s$^{-1}$ |
| `{gas}_vmr` | Per-species VMR profile | Interpolated in log pressure onto the grid of VULCAN and written to `vmrs.dat` |

!!! info "VMRs"
    VMRs are stored as individual `{gas}_vmr` keys (e.g. `H2O_vmr`, `CH4_vmr`) that
    are iterated when writing `vmrs.dat`. The `x_gas` entry in `extra_keys` requests
    this family of keys from PROTEUS.

### Stellar spectrum

The dispatcher takes the `.sflux` file in `data/` that the climate of the snapshot used. If this file is missing, it takes
the latest spectrum that is not newer than the snapshot, or else the earliest one. It then writes `star.dat`:

1. It scales the spectrum from the orbital distance of the planet to the surface of the star.
2. It keeps only the wavelengths where the flux is above `clip_fl`.

VULCAN scales the spectrum from the surface of the star back to the orbital distance. Both steps use the flux-weighted
distance of the orbit.

---

## PROTEUS → VULCAN configuration

The dispatcher translates several PROTEUS config attributes into VULCAN config
attributes. The key mappings are:

| PROTEUS config | Effect on VULCAN config |
|---|---|
| `atmos_chem.vulcan.network` | Selects network file and `atom_list` (see table below) |
| `atmos_chem.photo_on` | `vcfg.use_photo`; also selects photo vs thermo network for CHO/NCHO |
| `atmos_chem.vulcan.ini_mix = "profile"` | `vcfg.ini_mix = 'table'`, with the climate profile in `vmrs.dat` |
| `atmos_chem.vulcan.ini_mix = "previous"` | `vcfg.ini_mix = 'table'`, with the chemistry result of the latest earlier snapshot in `vmrs.dat`, or the climate profile when there is none. Needs `fix_surf = true` |
| `atmos_chem.vulcan.ini_mix = "outgas"` | `vcfg.ini_mix = 'const_mix'`: the surface VMRs above `clip_vmr` at every level |
| `atmos_chem.vulcan.fix_surf = true` | `vcfg.use_fix_sp_bot = const_mix` (surface VMRs above `clip_vmr` [held fixed](boundary_conditions.md#how-a-fixed-mixing-ratio-is-applied)) |
| `atmos_chem.vulcan.fix_surf = false` | `vcfg.use_fix_sp_bot = {}` (free lower boundary) |
| `atmos_chem.vulcan.escape_bc = true` | `vcfg.use_topflux = True`: each element leaves the top as atoms, at the PROTEUS escape rate. The atoms of each element start with a VMR of about 1e-10 or more. Needs `fix_surf = true` |
| `atmos_chem.Kzz_const` (a number) | `vcfg.Kzz_prof = 'const'`; `vcfg.const_Kzz = Kzz_const` |
| `atmos_chem.Kzz_const = "none"` | `vcfg.Kzz_prof = 'file'` (reads from `profile.dat`), or `'climate'` with `couple_agni = true` |
| `atmos_chem.moldiff_on` | `vcfg.use_moldiff` |
| `atmos_chem.vulcan.use_vz` | `vcfg.use_vz` (default `false`: no vertical wind) |
| `atmos_chem.updraft_const` | `vcfg.const_vz` |
| `atmos_chem.vulcan.use_condense` | `vcfg.use_condense`, for every gas that the network and the dispatcher can condense |
| `atmos_chem.vulcan.couple_agni` | Passes a climate hook to VULCAN, see [below](#climate-coupling-during-the-chemistry). Needs `atmos_clim.agni.solve_energy = true` |
| `orbit.zenith_angle` | `vcfg.sl_angle` (converted to radians) |
| `orbit.s0_factor` | `vcfg.f_diurnal` |
| `atmos_chem.vulcan.yconv_cri` | `vcfg.yconv_cri` |
| `atmos_chem.vulcan.slope_cri` | `vcfg.slope_cri` |

The background gas (`vcfg.atm_base`) is chosen automatically as the most abundant of
H$_2$, N$_2$, O$_2$, and CO$_2$ at the surface.

### Network options

| `config.atmos_chem.vulcan.network` | Network file | Elements |
|---|---|---|
| `'CHO'` | `CHO_photo_network.txt` or `CHO_thermo_network.txt` | H, O, C |
| `'NCHO'` | `NCHO_photo_network.txt` or `NCHO_thermo_network.txt` | H, O, C, N |
| `'SNCHO'` (default) | `SNCHO_photo_network.txt`; needs `photo_on = true` | H, O, C, N, S |

---

## Output files

The paths are relative to the output folder of the run. `<time>` is the simulation time of the snapshot in years with 3 decimals
and `p` for the decimal point, for example `100p000`. PROTEUS also keeps the result of a chemistry run that stops at a limit of time
or steps: the attribute `termination` of its NetCDF file says how the run ended.

| File | Contents |
|---|---|
| `data/<time>_chem.nc` | The [NetCDF output](../Reference/output.md) of VULCAN. PROTEUS switches the pickle output off |
| `data/<time>_chematm.nc` | The AGNI atmosphere after the chemistry run with `couple_agni = true` |
| `offchem/vulcan_<time>.csv` | T, p, z, Kzz, and per-species VMRs (human-readable) |
| `offchem/vulcan.csv` | A copy of the CSV file of the latest snapshot |

### CSV column order

Columns appear in this order: `tmp`, `p`, `z`, `Kzz`, then one column per chemical
species (excluding any species whose name contains `_`, i.e. condensates and excited states). The rows go
from the top of the atmosphere down, as in AGNI. The NetCDF file of VULCAN goes from the bottom up.

| Column | Units | Source in the NetCDF file |
|---|---|---|
| `tmp` | K | `tmp` |
| `p` | Pa | `p` ÷ 10 |
| `z` | m | `zl` at the bottom of each layer ÷ 100 |
| `Kzz` | cm$^{2}$ s$^{-1}$ | `Kzz` at the bottom of each layer; the lowest layer takes the value of the interface above it |
| `{species}` | VMR | `x_gas` of each gas |

---

## Climate coupling during the chemistry

By default VULCAN keeps the temperature profile it starts from. A chemistry run can also
change the temperature, because the gases it makes or destroys absorb and emit radiation
differently. To follow this, VULCAN can call a climate model during its integration.

The climate model is given to `vulcan.run_vulcan` as a *climate hook*. This is a function that receives
VULCAN's pressures, temperatures, species names and mixing ratios. It returns a new temperature profile,
and optionally a new eddy diffusion profile $K_{zz}$ (`vulcan.climate.ClimateUpdate`).
`vulcan.agni.AgniClimate` is the hook for AGNI in a run of VULCAN alone. PROTEUS passes its own hook, built on its
AGNI setup, so the climate matches the one in the planet's evolution.

In a run of VULCAN alone, `AgniClimate` also works with `solve_rce = False`. AGNI then does not solve for the
temperature: the hook returns VULCAN's own temperature, and only $K_{zz}$ comes from AGNI.

### When VULCAN calls the climate model

VULCAN calls the hook once before it integrates and whenever the chemistry reaches a steady
state. With `agni_call_frq` above its default of 0, it also calls the hook every `agni_call_frq` steps.

[AGNI climate coupling](../Reference/config.md#agni-climate-coupling-optional) lists the defaults for `agni_call_frq`, `agni_T_rtol` and `agni_max_calls`.

### What happens after a call

1. VULCAN takes the new temperature, and the new $K_{zz}$ when `Kzz_prof = 'climate'` and `use_Kzz = True`. It interpolates both in log
   pressure onto its own grid. It interpolates the logarithm of $K_{zz}$, or $K_{zz}$ itself if the profile has a zero.
2. It keeps the mixing ratios and sets the number densities to $n = p / (k_B T)$ at the fixed
   pressures.
3. It updates the thermal rates, molecular diffusion, saturation pressures, scale heights and, with `use_photo`, photolysis rates.
   While condensation is active, the rate coefficients for growth and evaporation at the new temperature first act in the second step after the call.
4. If the temperature changed by more than `agni_T_rtol` in some layer, VULCAN sets the time step
   back to its initial value `dttry`, because such a change starts a fast chemical transient. It then tests for a steady
   state again only when more than `count_min` steps have passed since this call. A smaller change does neither, so frequent updates of a climate that has settled do not hold the run back.

### When a coupled run ends

The run ends when a steady state is reached and the climate update made at that steady
state changes the temperature by no more than `agni_T_rtol` in any layer. The chemistry and
the climate then agree with each other. That last update is not integrated, so the run
saves the state from before it: the temperature, $K_{zz}$ and rates that the chemistry is
steady for. If the temperature has not settled within `agni_max_calls` such updates, the
run stops with `end_case = 4`.

### Settings that do not work with a climate

- Fixed species (`fix_species`): the held amounts belong to the temperature at which VULCAN fixed them.
- Temperature-dependent cross sections (`T_cross_sp`): VULCAN reads them once, at the start.
- [Held water](held_water.md) (`hold_water_clouds`): the clouds are set once, at the start.

