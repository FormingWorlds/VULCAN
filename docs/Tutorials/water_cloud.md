# Tutorial: a water cloud

A cold layer keeps water deep in an atmosphere, away from the light that splits it and from the top where its hydrogen can escape. In this tutorial you compute how much water passes.
You find the height of the cloud from the saturation pressure, run a column in which water condenses and falls, and compare the 2 results. The run takes about 20 s.

You need an [installed VULCAN](../How-to/installation.md). Start Python in the folder `VULCAN/` and run the blocks of this page in order. They write `cloud_TP.txt`, `cloud_network.txt` and results in `output/`.

## 1. Find the cloud with the saturation pressure

Water condenses where its partial pressure is above its saturation pressure. The column of this tutorial has 10 % water in H$_2$. It is 450 K warm at 10 bar
and gets colder upwards, down to 200 K.

```python
import numpy as np

from vulcan.saturation import saturation_pressure

pressure = np.geomspace(10.0, 0.03, 200)  # bar, from the bottom up
temperature = np.maximum(450.0 * (pressure / 10.0) ** 0.2, 200.0)  # K
limit = saturation_pressure('H2O', temperature) / (1e6 * pressure)  # 1 bar = 1e6 dyn cm-2

base = np.argmax(limit < 0.1)  # the first layer in which 10 % is too much
trap = np.argmin(limit)
print(f'cloud base: {pressure[base]:.1f} bar, {temperature[base]:.0f} K')
print(f'cold trap:  {pressure[trap]:.2f} bar, at most {1e6 * limit[trap]:.0f} ppm of water')
```

```text
cloud base: 2.3 bar, 336 K
cold trap:  0.17 bar, at most 9 ppm of water
```

`limit` is the largest mixing ratio of water that a layer can hold. The layer with the smallest limit is the cold trap: gas that rises has to pass it, so no more
water than this gets into the layers above. 1 ppm is 1 molecule in 10$^6$.

## 2. Run the column

VULCAN lets drops grow, fall and evaporate, and mixes the gas. The settings below choose which gas condenses, into which particles, and how large and dense they are.

```python
import shutil

import vulcan

table = np.c_[1e6 * pressure, temperature]
np.savetxt('cloud_TP.txt', table, header='# (dyne/cm2) (K)\nPressure Temp', comments='')

cfg = vulcan.Config()
cfg.atm_file = 'cloud_TP.txt'
cfg.nz, cfg.P_b, cfg.P_t = 30, 1e7, 3e4  # layers, pressure at the bottom and the top [dyn cm-2]
cfg.gs, cfg.Rp = 1000.0, 6.37e8  # gravity [cm s-2] and radius [cm] of the planet
cfg.Kzz_prof, cfg.const_Kzz = 'const', 1e5  # mixing [cm2 s-1]
cfg.network = shutil.copy('thermo/CHO_photo_network_lowT.txt', 'cloud_network.txt')
cfg.atom_list = ['H', 'O', 'C']
cfg.use_photo = False
cfg.ini_mix, cfg.const_mix = 'const_mix', {'H2': 0.9, 'H2O': 0.1}
cfg.use_fix_sp_bot = {'H2O': 0.1}  # the bottom layer supplies water

cfg.use_condense = cfg.use_settling = cfg.use_ini_cold_trap = True
cfg.condense_sp, cfg.non_gas_sp = ['H2O'], ['H2O_l_s']  # the gas and its particle
cfg.use_relax = ['H2O']
cfg.r_p, cfg.rho_p = {'H2O_l_s': 1e-3}, {'H2O_l_s': 1.0}  # radius [cm] and density [g cm-3]
cfg.dt_max = 1e6  # longest step [s]
cfg.count_min = 2000  # fewest steps

cfg.out_name, cfg.save_type, cfg.clean_output = 'cloud', ['netcdf'], False
cfg.use_live_plot = cfg.use_plot_end = cfg.use_plot_evo = cfg.plot_TP = False
state = vulcan.run_vulcan(cfg)
```

4 settings need a word:

- `use_ini_cold_trap`: the run starts with the water of section 1, at most the limit in each layer, and above the cold trap the value of the trap.
- `use_relax`: in each step the water moves towards its limit, however long the step is. Without it, particles grow at a rate that is fixed during a step.
- `dt_max`: VULCAN does not test the step error of a condensing gas, see [when to distrust a result](../Explanations/time_steps.md#when-to-distrust-a-result). The longest step
  stays far below the time in which the gas mixes over a layer, at least 2.5 $\times$ 10$^7$ s here.
- `count_min`: water above the cloud changes very slowly. Without this limit the run stops after 121 steps, when that water still has its start value.

## 3. Compare the result with the limit

```python
import netCDF4

with netCDF4.Dataset('output/cloud.nc') as ds:
    print(ds.termination, 'after', ds.steps, 'steps')
    names = list(ds['species'][:])
    p, T, x = (ds[name][:] for name in ('p', 'tmp', 'x_gas'))
water, particles = x[:, names.index('H2O')], x[:, names.index('H2O_l_s')]
limit = saturation_pressure('H2O', T) / p

print('p [bar]  T [K]  water [ppm]  water / limit  particles [ppm]')
for i in range(0, 30, 4):
    print(
        f'{p[i] / 1e6:7.2f} {T[i]:6.0f} {1e6 * water[i]:12.1f} {water[i] / limit[i]:14.3f}'
        f' {1e6 * particles[i]:16.2f}'
    )
```

```text
converged to steady state after 2001 steps
p [bar]  T [K]  water [ppm]  water / limit  particles [ppm]
  10.00    450     100000.0          0.107             0.00
   4.49    383      99570.4          0.309             0.00
   2.01    327      72641.2          1.000           616.69
   0.90    278       9713.8          1.000           152.73
   0.41    237        488.2          1.000            12.92
   0.18    202         12.0          1.001             0.50
   0.08    200         11.3          0.570             0.00
   0.04    200         11.8          0.266             0.00
```

- **Below the cloud** the water is below its limit, and there are no particles.
- **In the cloud** the ratio is 1: the particles, drops in warm layers and ice in cold ones, take up all water above the limit.
- **Above the cloud** the water stays close to 11 ppm, the limit of the layer at 0.15 bar, although the thinner gas there could hold more. It still falls slowly from its start value of 12.1 ppm: to mix these layers takes about 10$^9$ s, and the run ends after 3 $\times$ 10$^8$ s, when the gas changes by less than the limit of the [steady state](../Explanations/basic_equations.md). Section 1 gives 9 ppm, because its layers are thinner and one of them is closer to the coldest point.

The particles hold a small part of the water, because those of 10 μm fall faster than this slow mixing brings new water.

!!! note "The atoms of the falling particles"
    `state.atom_loss['O']`, the part of the oxygen atoms that the run gained or lost by numerical error, is 0.0016. That is above the 10$^{-4}$ at which a result needs a [closer look](../Explanations/time_steps.md#when-to-distrust-a-result). Where particles fall out of a layer, a step can leave a very small negative
    density. VULCAN sets it to 0, and this adds oxygen. The water in the cloud does not depend on it, because it stays at the limit.

## 4. Mix the gas faster

Mixing that is 100 times faster carries the particles up. Run the column again and look at the top layer:

```python
cfg.const_Kzz, cfg.dt_max, cfg.count_min = 1e7, 1e5, 500
cfg.out_name = 'cloud_fast'
fast = vulcan.run_vulcan(cfg)

for name, run in (('slow', state), ('fast', fast)):
    print(name, [f'{1e6 * run.ymix[-1, names.index(sp)]:.1f} ppm' for sp in ('H2O', 'H2O_l_s')])
```

```text
slow ['11.8 ppm', '0.0 ppm']
fast ['53.9 ppm', '31.9 ppm']
```

The top layer now holds more water than the cold trap lets through as gas: mixing carries ice past the trap, and part of it evaporates above. A climate model that removes all water above the limit
at once does not show this.

## 5. Use another gas

`condense_sp` takes each gas that has a [saturation pressure](../Explanations/condensation.md#saturation-vapor-pressures) and a condensation reaction in the network. To add a gas:

1. Write its curve as `thermo/saturation/<gas>.csv`, in the [format](../Reference/api/saturation.md) of the files in this folder.
   For a gas of AGNI, `tools/saturation_tables.jl` writes the file; add the gas and its largest step to `STEPS`.
2. Add the name to `TABLES` in `src/vulcan/saturation.py`. For a formula in place of a table, add a function to `LAWS`.
3. Add the reaction, for example `[ NH3 -> NH3_l_s ]`, below the line `# condensation` of the [network](../How-to/chem_network.md), and the particle to `thermo/all_compose.txt`.
4. In the config, add the gas to `condense_sp` and the particle to `non_gas_sp`, `r_p` and `rho_p`.

VULCAN stops with an error before the run if the curve, the size or the density of the particle is missing.
