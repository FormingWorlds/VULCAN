# Tutorial: first VULCAN run

This tutorial walks through your first VULCAN computation. The default configuration is the
hot Jupiter **HD 189733b**, a hydrogen-dominated atmosphere with photochemistry, so by the
end you will have run a full photochemical-kinetics model and produced vertical mixing-ratio
profiles.

If you haven't installed VULCAN yet, follow the [installation guide](../How-to/installation.md) first, and make sure FastChem is compiled (the default initialization uses it).

!!! info "What you'll do"
    - Run the default HD 189733b model with `run_vulcan.py`
    - Find and inspect the output
    - Change a few configuration parameters (mixing, C/O ratio, plotting)
    - Plot the resulting profiles

---

## 1. Run the default model

Run all commands from the top-level `VULCAN/` directory.

```sh
python run_vulcan.py
```

This will:

- generate `chem_funs.py` from the default reaction network,
- initialize the composition at chemical equilibrium with FastChem (`ini_mix = 'eq'`),
- integrate the atmosphere to steady state, with live plotting of the mixing ratios on by
  default.

It runs until the convergence criteria are met, typically a few minutes. When it finishes, check the output directory:

```sh
ls output/
```

You should find the results `example.nc`, `example.pkl` and the text dumps `example.var`,
`.atm` and `.par` (the name is set by `out_name`, the formats by `save_type`; see
[Output files](../Reference/output.md)), the
diagnostic plots under `output/plot/` and a copy of the configuration `vulcan_cfg.txt`. The
run log goes to the terminal; with `clean_output = True` (the default) the wipe of `output/`
deletes the log file that the run opened before it.

!!! note "The default model is a hot Jupiter, not Earth"
    The defaults in `config.py` describe HD 189733b: the T–P and $K_{zz}$ profile come from
    `atm/atm_HD189_Kzz.txt`, the stellar spectrum from `atm/stellar_flux/sflux-HD189_Moses11.txt`, with
    $g = 2140$ cm s$^{-2}$, $R_p = 1.138\,R_\mathrm{J}$, and an orbital distance of 0.03142 au.
    To model a different planet you change the atmosphere file, stellar flux, and planetary
    parameters.

---

## 2. Modify the configuration

Simulation parameters live in the `Config` class in `config.py` (each as `self.<name>`).
Edit a value, then re-run `python run_vulcan.py`.

### Weaker vertical mixing

The eddy diffusion profile source is chosen by `Kzz_prof`. The default reads $K_{zz}$ from the
atmosphere file (`Kzz_prof = 'file'`), in which case `const_Kzz` is **ignored**. To impose a
single constant value you must set both:

```python
self.Kzz_prof  = 'const'
self.const_Kzz = 1.E7      # cm^2 s^-1
```

!!! warning "`const_Kzz` only applies when `Kzz_prof = 'const'`"
    Setting `const_Kzz` alone has no effect under the default `Kzz_prof = 'file'`. Change `Kzz_prof` as well.

### Carbon-rich atmosphere (C/O ratio)

The C/O ratio is just `C_H / O_H`. But the custom elemental abundances are only used when
solar abundances are switched **off**:

```python
self.use_solar = False     # otherwise FastChem uses built-in solar abundances
self.O_H       = 5.37e-4
self.C_H       = 5.37e-4   # C/O = 1.0  (raise C_H above O_H for C/O > 1)
```

`ini_mix = 'eq'` (the default) reads your `*_H` values only with `use_solar = False`. `ini_mix = 'const_lowt'` always reads `O_H`, `C_H`, `N_H` and `He_H` and requires H2, H2O, CH4, NH3 and He in the network.

### Disable live plotting (faster)

```python
self.use_live_plot = False
```

---

## 3. Plot the results

A plotting helper lives in `tools/`. It reads the pickle output, which the default `save_type`
writes:

```sh
python tools/plot_vulcan.py <vulcan_output.pkl> <species> <plot_name> [-h for height axis]
```

For example, to plot the default species from the HD 189733b run:

```sh
python tools/plot_vulcan.py output/example.pkl H2,H,H2O,CH4,CO,CO2,C2H2 hd189b
```

This reads the pickled output and writes `hd189b.png` to `plot_dir`, showing mixing ratio
versus pressure (or height with `-h`), with the initial (equilibrium) abundances shown as
dotted lines. Keep the matching `vulcan_cfg.txt` beside the pickle, especially if several runs share a directory.
A column with zero initial density for every non-gas species needs no settings file.
If any particle density is nonzero and the pickle lacks particle and saturation data, the script needs the file to choose the density sum.
The log axis starts at 1e-14 or four orders of magnitude below the smallest positive peak among the initial and final profiles, whichever is lower. At least one value must be positive.

---

## 4. Speed tips

- **Skip chemistry regeneration.** Reuse the `chem_funs.py` of the last run:
  ```sh
  python run_vulcan.py -n
  ```
  Only use `-n` if `network`, `use_photo` and the reactions in the network file, with their order, are the same as
  in the last run without `-n`, see
  [editing the chemical network](../How-to/chem_network.md).
  Every reaction needs an integer before the opening bracket, so run without `-n` after you restore a network file.
- **Turn off live plotting:** `self.use_live_plot = False`.
- **Lower the vertical resolution.** The number of layers is `nz` (default 50). Fewer layers
  run faster at the cost of vertical detail; more layers, for example 100, run slower and resolve more:
  ```python
  self.nz = 40
  ```

---

## Troubleshooting

!!! failure "FastChem not found"
    Compile it once, then re-run:
    ```sh
    make -C fastchem_vulcan
    ```
    VULCAN looks for the `fastchem` binary inside `fastchem_vulcan/`.

!!! failure "Missing Python modules"
    Reinstall the package (and its dependencies) in editable mode from `VULCAN/`:
    ```sh
    pip install -e .
    ```

!!! failure "`OSError: [Errno 39] Directory not empty` on a cluster"
    On NFS home directories, the automatic wipe of `output/` collides with the open log file.
    Either set `self.clean_output = False` in `config.py`, or point `self.output_dir` (and
    `self.plot_dir`) at local scratch.

!!! failure "Simulation too slow"
    Disable live plotting (`self.use_live_plot = False`) and/or reduce `self.nz`.

---

## Things to try from here

- **Switch planet:** change `atm_file`, `sflux_file`, and the planetary parameters in
  `config.py` to model a different target.
- **Compare mixing strengths:** run with `Kzz_prof = 'const'` at a few values of `const_Kzz`
  and compare the quench levels of CH$_4$ and CO. For NH$_3$ you need a network with nitrogen, see
  [using a different network](../How-to/chem_network.md).
- **Sweep the C/O ratio:** with `use_solar = False`, step `C_H` across solar-to-carbon-rich
  values and watch the hydrocarbon and oxide abundances respond.
- **Toggle photochemistry:** set `use_photo = False` for a thermochemistry-only run and
  compare the upper-atmosphere profiles to the full photochemical result.