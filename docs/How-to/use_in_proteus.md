# Use VULCAN in PROTEUS

This page walks you through enabling and configuring the VULCAN atmospheric chemistry module in a PROTEUS config file. For a description of how VULCAN is wired into the framework, see the [PROTEUS coupling page](../Explanations/proteus_coupling.md). 

!!! info "Working PROTEUS + VULCAN installation"
    This page assumes you have installed PROTEUS by following its [installation guide](https://proteus-framework.org/PROTEUS/How-to/installation.html) and [installed VULCAN as an optional dependency](https://proteus-framework.org/PROTEUS/How-to/installation.html#atmospheric-chemistry-vulcan).

---

## 1. Enable the module

VULCAN can be enabled in your PROTEUS input configuration file. In the TOML, set `module` to `"vulcan"` under `[atmos_chem]`:

```toml
[atmos_chem]
    module = "vulcan"
```

The other available values are `"none"` (chemistry disabled, the default) and `"dummy"` (placeholder for testing).

!!! warning "AGNI required"
    VULCAN only works with `atmos_clim.module = "agni"`. With any other atmosphere module the chemistry stops with an error.

---

## 2. Choose when chemistry runs

The `mode` key controls the scheduling, and `times` selects the snapshots:

```toml
[atmos_chem]
    mode  = "offline"   # none | offline
    times = "end"       # end | all | list of times [yr] | table of helpfile columns
```

| `mode` | When it runs |
|---|---|
| `"none"` (default) | Not during the simulation; start it later with `proteus offchem -c <config.toml>`. |
| `"offline"` | After the main simulation loop completes. |

A third value, `"online"`, is reserved for chemistry during the simulation. It is not implemented yet, and PROTEUS refuses it.

With `times = "end"`, the default, VULCAN runs once, on the latest snapshot. With `"all"` it runs on every snapshot. For every value of `times`, it leaves out snapshots without an atmosphere and those with a surface pressure below `atmos_clim.agni.psurf_thresh`. The PROTEUS page [Atmospheric chemistry with VULCAN](https://proteus-framework.org/PROTEUS/How-to/usage_postprocessing.html#atmospheric-chemistry-with-vulcan) explains lists and tables of times.

---

## 3. Choose a chemical network

```toml
[atmos_chem.vulcan]
    network = "SNCHO"   # CHO | NCHO | SNCHO
```

Pick the network that covers the elements relevant to your simulation:

| Value | Elements included | Use when |
|---|---|---|
| `"CHO"` | H, O, C | Carbon–hydrogen–oxygen atmospheres; fastest. |
| `"NCHO"` | H, O, C, N | Also tracking nitrogen (e.g. NH$_3$, N$_2$). |
| `"SNCHO"` | H, O, C, N, S | Also tracking sulfur (e.g. SO$_2$, H$_2$S, S$_2$); the default. The network has only a version with photochemistry, the file `SNCHO_photo_network.txt`, so it needs `photo_on = true`. |

VULCAN also has a newer sulfur network, which PROTEUS cannot select yet; see the [comparison](../Explanations/chemical_networks.md#the-two-sulfur-networks).

---

## 4. Set the initial composition

```toml
[atmos_chem.vulcan]
    ini_mix = "profile"   # profile | outgas | previous
```

- `"profile"` starts each species from the profile of the volume mixing ratio (VMR) that AGNI wrote. The VMR is the fraction of the gas molecules that are of one species. A species that the profile lacks starts at zero, except for the atoms that `escape_bc` adds.
- `"outgas"` uses the composition at the surface as a uniform starting point.
- `"previous"` starts from the chemistry result of the latest earlier snapshot, or from the profile when there is none. It needs `fix_surf = true`.

With `escape_bc = true`, the atoms of each element of the network start with a VMR of about 1e-10 or more, for every value of
`ini_mix` (see [section 7](#7-optional-set-the-boundary-conditions)).

---

## 5. Configure transport processes

```toml
[atmos_chem]
    photo_on      = true    # photochemistry
    Kzz_on        = true    # eddy diffusion
    Kzz_const     = "none"  # constant Kzz [cm2/s]; "none" = use AGNI-derived profile
    moldiff_on    = true    # molecular diffusion
    updraft_const = 0.0     # constant updraft velocity [cm/s]

    [atmos_chem.vulcan]
        use_vz = true       # needed for updraft_const; the default is no vertical wind
```

To use a fixed eddy diffusivity rather than the profile computed by AGNI, set `Kzz_const` to a value in cm$^2$ s$^{-1}$, for example:

```toml
    Kzz_const = 1e5
```

---

## 6. Set convergence and numerical options

```toml
[atmos_chem.vulcan]
    yconv_cri   = 0.05      # steady-state criterion on mixing ratio change
    slope_cri   = 0.0001    # steady-state criterion on rate of change
    clip_fl     = 1e-20     # stellar flux floor [erg/s/cm2/nm]
    clip_vmr    = 1e-10     # the "outgas" start and the fixed surface take only gases with a surface VMR above this
```

Once the flux settles, the change in mixing ratio and its slope must fall below one of 2 pairs of limits, either `yconv_cri` and `slope_cri` or `yconv_min` and a slope limit from eddy diffusion. For stricter convergence, reduce `yconv_min` as well as `yconv_cri` and `slope_cri`.

---

## 7. Optional: set the boundary conditions

To hold surface mixing ratios fixed throughout the chemistry integration (useful for sensitivity tests):

```toml
[atmos_chem.vulcan]
    fix_surf = true
```

With `escape_bc = true` as well, each element leaves the top of the atmosphere as atoms, at the escape rate of PROTEUS. This needs
`fix_surf = true`.

---

## 8. Minimal working example

A complete `[atmos_chem]` block for an offline SNCHO run:

```toml
[atmos_chem]
    module        = "vulcan"
    mode          = "offline"
    times         = "end"
    photo_on      = true
    Kzz_on        = true
    Kzz_const     = "none"
    moldiff_on    = true
    updraft_const = 0.0

    [atmos_chem.vulcan]
        network     = "SNCHO"
        ini_mix     = "profile"
        fix_surf    = false
        make_funs   = true
        yconv_cri   = 0.05
        slope_cri   = 0.0001
        clip_fl     = 1e-20
        clip_vmr    = 1e-10
        save_frames = false
```