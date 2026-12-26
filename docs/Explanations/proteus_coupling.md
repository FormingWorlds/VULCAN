# VULCAN in PROTEUS

In [PROTEUS](https://proteus-framework.org/PROTEUS), VULCAN calculates the mixing ratios that
photochemistry, thermochemistry and mixing give in an atmosphere, from the temperatures and pressures of AGNI.
This page explains how PROTEUS prepares each snapshot of the atmosphere, sets up VULCAN and reads its results.

The source code for this coupling lives in the
[vulcan dispatcher](https://github.com/FormingWorlds/PROTEUS/blob/main/src/proteus/atmos_chem/vulcan.py)
(`run_vulcan`) and the outer
[chemistry wrapper](https://github.com/FormingWorlds/PROTEUS/blob/main/src/proteus/atmos_chem/wrapper.py)
(`run_chemistry`) inside PROTEUS. A description and
[flowchart](https://proteus-framework.org/PROTEUS/Explanations/code_architecture.html#architecture-diagram)
of the broader PROTEUS architecture can be found
[here](https://proteus-framework.org/PROTEUS/Explanations/code_architecture.html).

!!! info "When the chemistry runs"
    With `atmos_chem.mode = 'offline'`, PROTEUS runs VULCAN after the evolution. With the default, `'none'`,
    run it with the command `proteus offchem`. Set `atmos_chem.times` to `'end'` (the default), `'all'`,
    a list of times in years or a table of target values for helpfile columns.
    For each time in a list, PROTEUS selects the first row at or after that time.
    For a table, it selects each row where a column reaches or crosses a target in either direction.
    Add `end = true` to the table to include the final state.
    PROTEUS takes the latest snapshot at or before each selected row. It runs each snapshot once, in time order.
    It leaves out a snapshot without an atmosphere, and one with a surface pressure below
    `psurf_thresh` of AGNI.
    A run that fails stops the sequence, and the results before it stay.

    The flowchart below describes `run_vulcan`, which runs 1 snapshot.

!!! warning "AGNI-only support"
    VULCAN chemistry is only supported when `atmos_clim.module = "agni"`. Using any
    other climate module causes `run_vulcan` to log a warning and return `False` without
    running.

---

## Step-by-step flow

The following flowchart describes each chemistry run in PROTEUS step-by-step. The source code for this diagram can be found in the [VULCAN dispatcher](https://github.com/FormingWorlds/PROTEUS/blob/main/src/proteus/atmos_chem/vulcan.py) in PROTEUS.  

```mermaid
flowchart TD
    Start([<b>Start of chemistry step</b>])

    Guard1{"AGNI used?"}
    Abort1["<b>Abort</b> with warning"]

    PrepDir["Prepare output directory\n<code>output/offchem/</code>"]

    ReadAtmos["<b>Read atmosphere data:</b>\nRead <em>p</em>, <em>T</em>, <em>VMR</em>s, <em>Kzz</em>\nfrom AGNI output at <code>hf_row['Time']</code>"]

    WriteInputs["<b>Write VULCAN input files</b>:\n<code>star.dat</code> (stellar spectrum)\n<code>profile.dat</code> (<em>T</em>-<em>P</em>-<em>Kzz</em>)\n<code>vmrs.dat</code> (mixing ratios)"]

    BuildConfig["<b>Build VULCAN config:</b>\nSet network, species, boundary\nconditions, transport, convergence\nand time-stepping parameters"]

    MakeFuns{"<code>make_funs = true</code> <b>and</b> not already compiled?"}
    Compile["<b>vulcan.make_chem_funs.make_all</b>\n(for the first snapshot only)"]

    RunVULCAN["<b>vulcan.run_vulcan</b>\nIntegrate until a steady state or a limit"]

    CheckOutput{"Output file\nexists?"}
    Fail["<b>Fail</b> with warning"]

    Settled{"Steady state reached?"}
    Unsettled["Warning, the run goes on"]

    ParseOutput["<b>Read NetCDF file:</b>\nExtract <em>T</em>, <em>p</em>, <em>z</em>, <em>Kzz</em> and per-species <em>VMR</em> arrays"]

    WriteCSV["<b>Write human-readable CSV</b>\n<code>vulcan_{time}.csv</code>"]

    Done([<b>Output written</b>])

    Start --> Guard1
    Guard1 -->|no| Abort1
    Guard1 -->|yes| PrepDir
    PrepDir --> ReadAtmos
    ReadAtmos --> WriteInputs
    WriteInputs --> BuildConfig
    BuildConfig --> MakeFuns
    MakeFuns -->|yes| Compile
    MakeFuns -->|no| RunVULCAN
    Compile --> RunVULCAN
    RunVULCAN --> CheckOutput
    CheckOutput -->|no| Fail
    CheckOutput -->|yes| ParseOutput
    ParseOutput --> Settled
    Settled -->|yes| WriteCSV
    Settled -->|no| Unsettled
    Unsettled --> WriteCSV
    WriteCSV --> Done

```

---

## Inputs read from PROTEUS

!!! warning "Unit conventions"
    VULCAN uses CGS units. PROTEUS multiplies the pressures by 10 (Pa to dyn cm$^{-2}$) and the eddy diffusivities by
    10$^{4}$ (m$^{2}$ s$^{-1}$ to cm$^{2}$ s$^{-1}$). VULCAN calculates the altitudes itself, in cm. In the CSV table the pressure is in Pa
    and the altitude in m, but the eddy diffusivity stays in cm$^{2}$ s$^{-1}$.

At each call, the dispatcher reads the current atmospheric state produced by AGNI via
`read_atmosphere_data`, requesting the following keys:

| Key | Description | Treatment |
|---|---|---|
| `p` | Pressure at layer centres (Pa) | $\times$10 → dyn cm$^{-2}$ |
| `pl` | Pressure at level edges (Pa) | $\times$10 → dyn cm$^{-2}$ |
| `tmpl` | Temperature at level edges (K) | Clipped to ≥ 180 K |
| `Kzz` | Eddy diffusivity profile (m$^{2}$ s$^{-1}$) | $\times$10$^{4}$ → cm$^{2}$ s$^{-1}$ |
| `{gas}_vmr` | Per-species VMR profile | Interpolated in log pressure to the layers of VULCAN, then written to `vmrs.dat` |

!!! info "VMRs"
    VMRs are stored as individual `{gas}_vmr` keys (e.g. `H2O_vmr`, `CH4_vmr`) that
    are iterated when writing `vmrs.dat`. The `x_gas` entry in `extra_keys` requests
    this family of keys from PROTEUS.

The stellar spectrum is the one that the snapshot of the atmosphere used. If the snapshot does not name it, PROTEUS takes the
latest `.sflux` file in `output/data/` at or before the snapshot, or the earliest file if all are later. It multiplies the flux by
$(d/R_\star)^2$, where $d = a(1-e^2)^{1/4}$ is the distance that gives the mean flux of the orbit, removes the values below
`clip_fl` and writes `star.dat`. VULCAN scales the spectrum back to the distance $d$.

---

## PROTEUS → VULCAN configuration

The dispatcher translates several PROTEUS config attributes into VULCAN config
attributes. The key mappings are:

| PROTEUS config | Effect on VULCAN config |
|---|---|
| `atmos_chem.vulcan.network` | Selects network file and `atom_list` (see table below) |
| `atmos_chem.photo_on` | `vcfg.use_photo`; also selects photo vs thermo network for CHO/NCHO |
| `atmos_chem.vulcan.ini_mix = 'profile'` | `vcfg.ini_mix = 'table'` (reads the climate profile from `vmrs.dat`) |
| `atmos_chem.vulcan.ini_mix = 'previous'` | `vcfg.ini_mix = 'table'`, from the latest earlier chemistry result, or from the climate profile if there is none; needs `fix_surf = true` |
| `atmos_chem.vulcan.ini_mix = 'outgas'` | `vcfg.ini_mix = 'const_mix'` |
| `atmos_chem.vulcan.fix_surf = True` | `vcfg.use_fix_sp_bot = const_mix` (surface VMRs held fixed) |
| `atmos_chem.vulcan.fix_surf = False` | `vcfg.use_fix_sp_bot = {}` (free lower boundary) |
| `atmos_chem.Kzz_const` (not None) | `vcfg.Kzz_prof = 'const'`; `vcfg.const_Kzz = Kzz_const` |
| `atmos_chem.Kzz_const = None` | `vcfg.Kzz_prof = 'file'` (reads from `profile.dat`), or `'climate'` with `couple_agni = True` |
| `atmos_chem.moldiff_on` | `vcfg.use_moldiff` |
| `atmos_chem.updraft_const` | `vcfg.const_vz` |
| `orbit.zenith_angle` | `vcfg.sl_angle` (converted to radians) |
| `orbit.s0_factor` | `vcfg.f_diurnal` |
| `atmos_chem.vulcan.yconv_cri` | `vcfg.yconv_cri` |
| `atmos_chem.vulcan.slope_cri` | `vcfg.slope_cri` |

The background gas (`vcfg.atm_base`) is chosen automatically as the most abundant of
H$_2$, N$_2$, O$_2$, and CO$_2$ in the current atmosphere.

### Network options

| `config.atmos_chem.vulcan.network` | Network file | Elements |
|---|---|---|
| `'CHO'` | `CHO_photo_network.txt` or `CHO_thermo_network.txt` | H, O, C |
| `'NCHO'` | `NCHO_photo_network.txt` or `NCHO_thermo_network.txt` | H, O, C, N |
| `'SNCHO'` | `SNCHO_photo_network_2025.txt` (always) | H, O, C, N, S |
| `'SNCHO_2024'` | `SNCHO_photo_network.txt` (always) | H, O, C, N, S |

---

## Output files

`{time}` is the time of the snapshot in years with 3 decimals and `p` for the decimal point: 12.32 years gives `12p320`.
PROTEUS clears the folder `output/offchem/` when at least 1 snapshot can run. It stops before that if a `*_chem.nc` file that it would keep comes
from another network than the one in the configuration.

| File | Contents |
|---|---|
| `data/{time}_chem.nc` | Full VULCAN result, see [Output](../Reference/output.md) |
| `data/{time}_chematm.nc` | The atmosphere of AGNI after the last climate update, only with `couple_agni = True` |
| `offchem/vulcan_{time}.csv` | Table of T, p, z, K$_{zz}$ and the mixing ratios |
| `offchem/vulcan.csv` | Copy of the latest table, written when all snapshots have run |
| `offchem/mix.*`, `offchem/evo.*` | Plots of the latest run |

### CSV column order

The columns are `tmp`, `p`, `z` and `Kzz`, then 1 column per gas. Species with `_` in the name (condensates and
excited states) are left out. The first row is the top of the column, as in AGNI.

| Column | Units | Source in the NetCDF file |
|---|---|---|
| `tmp` | K | `tmp` |
| `p` | Pa | `p` ÷ 10 |
| `z` | m | `zl` ÷ 100, the lower edge of each layer |
| `Kzz` | cm$^{2}$ s$^{-1}$ | `Kzz` at the lower edge of each layer; the lowest layer repeats the first value |
| `{species}` | VMR | `x_gas` |

---

## Climate coupling during the chemistry

By default VULCAN keeps the temperature profile it starts from. A chemistry run can also
change the temperature, because the gases it makes or destroys absorb and emit radiation
differently. To follow this, VULCAN can call a climate model during its integration.

The climate model is given to `run_vulcan` as a *climate hook*: a function that receives
VULCAN's pressures, temperatures and mixing ratios and returns a new temperature profile,
and optionally a new eddy diffusion profile $K_{zz}$ (`vulcan.climate.ClimateUpdate`).
`vulcan.agni.AgniClimate` is the hook for AGNI; PROTEUS passes its own hook, built on its
AGNI setup, so the climate matches the one in the planet's evolution.

### What a climate update changes

VULCAN calls the hook once before it integrates, every `agni_call_frq` steps, and whenever
the chemistry reaches a steady state. After each call it:

1. takes the new temperature, and the new $K_{zz}$ when `Kzz_prof = 'climate'`, both
   interpolated in log pressure onto its own grid;
2. keeps the mixing ratios and sets the number densities to $n = p / (k_B T)$ at the fixed
   pressures;
3. recomputes the rate coefficients, the molecular diffusion, the saturation pressures,
   the scale heights and the photolysis rates at the new temperature. The condensation rates keep
   their values until the next step sets them;
4. if the update changed the temperature by more than `agni_T_rtol` in some layer, restarts
   from the initial step size `dttry`, because such a change starts a fast chemical
   transient, and tests for a steady state only on the steps after it. A smaller change
   does neither, so frequent updates of a climate that has settled do not hold the run
   back.

### When a run with a climate ends

The run ends when a steady state is reached and the climate update made at that steady
state changes the temperature by no more than `agni_T_rtol` in any layer. The chemistry and
the climate then agree with each other. That last update is not integrated, so the run
saves the state from before it: the temperature, $K_{zz}$ and rates that the chemistry is
steady for. If the temperature has not settled within `agni_max_calls` such updates, the
run stops with `end_case = 4`.

### Settings with limits

With `solve_rce = False`, AGNI does not solve for the temperature: the hook returns
VULCAN's own temperature unchanged, and only $K_{zz}$ comes from AGNI. Fixed species
(`fix_species`), temperature-dependent cross sections (`T_cross_sp`) and
[held water](held_water.md) (`hold_water_clouds`) cannot be used with a climate, because each
is set once, at the start.
