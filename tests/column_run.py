"""Run VULCAN for one of the stored columns; `tests/test_column_runs.py` starts it as a program.

usage: python column_run.py <column> <folder> <name> [option=value ...]

The columns are `steam`, `default` and `early` of `validation/data/columns_2025.json`, with the
2025 sulfur network, `cold_steam`, 50 % steam at 600 K below that condenses and falls out
above, and `hd189`, the setup of HD 189733 b in Tsai et al. (2021). An option sets
a field of `vulcan.Config`; `water` gives H2O the same mixing ratio in all layers, and `seed`
changes each gas in each layer by a random fraction of up to 1e-12. The run writes its compiled
network into the installed package.
"""

from __future__ import annotations

import ast
import json
import shutil
import sys
from pathlib import Path

import numpy as np

import vulcan

DATA = Path(__file__).parent / 'validation' / 'data'
HD189 = {
    'atom_list': ['H', 'O', 'C', 'N'],
    'use_solar': False,
    'O_H': 6.0618e-4,
    'C_H': 2.7761e-4,
    'N_H': 8.1853e-5,
    'S_H': 1.3183e-5,
    'He_H': 0.09692,
    'nz': 150,
    'P_b': 1e9,  # dyn cm-2
    'use_vz': False,
    'dttry': 1e-10,  # s
    'dt_min': 1e-14,  # s
    'dt_max': 1e17,  # s
    'rtol': 0.5,
    'use_adapt_rtol': False,
}


def stored_column(cfg, column, folder, water=None, seed=None):
    """Set the config and write the 3 input files for a column of the data file."""
    data = json.loads((DATA / 'columns_2025.json').read_text())[column]
    for key, value in data['config'].items():
        setattr(cfg, key, value)
    pressure = np.array(data['table_pressure'])
    gases = {sp: np.zeros_like(pressure) + x for sp, x in data['mixing_ratio'].items()}
    if water is not None:
        dry = (1 - water) / (1 - gases['H2O'])
        gases = {sp: x * dry for sp, x in gases.items()} | {
            'H2O': np.full_like(pressure, water)
        }
    if seed is not None:
        rng = np.random.default_rng(seed)
        gases = {sp: x * (1 + 1e-12 * rng.uniform(-1, 1, x.size)) for sp, x in gases.items()}

    for name, header, columns in (
        (
            'atm_file',
            'Pressure Temp Kzz',
            [data[k] for k in ('pressure', 'temperature', 'kzz')],
        ),
        ('vul_ini', ' '.join(['Pressure', *gases]), [pressure, *gases.values()]),
        ('sflux_file', None, [data['wavelength'], data['flux']]),
    ):
        path = folder / f'{name}.txt'
        lines = ['# units: see columns_2025.json'] + ([header] if header else [])
        np.savetxt(
            path, np.transpose(columns), fmt='%.17e', header='\n'.join(lines), comments=''
        )
        setattr(cfg, name, str(path))
    cfg.ini_mix = 'table'
    cfg.network = str(folder / 'network.txt')
    shutil.copy(
        Path(vulcan.__file__).parents[2] / 'thermo/SNCHO_photo_network_2025.txt', cfg.network
    )


def cold_steam(cfg, folder):
    """Set the config and write the temperature of a column with a cloud and a cold trap.

    50 % steam in H2 above a surface at 200 bar and 600 K. The temperature falls as a power of the
    pressure to 200 K at 0.78 bar and is constant above, up to 0.1 bar. The run starts with 50 %
    water in each layer. The mixing is slow and the drops are small, so that they take up the
    vapour faster than the mixing supplies it.
    """
    pressure = 10 * np.logspace(np.log10(2e7), 4, 38)  # dyn cm-2, from the surface up
    trap = 27  # the lowest layer at 200 K
    slope = np.log(600 / 200) / np.log(pressure[0] / pressure[trap])
    temperature = np.maximum(200.0 * (pressure / pressure[trap]) ** slope, 200.0)  # K
    cfg.nz, cfg.P_b, cfg.P_t = pressure.size, pressure[0], pressure[-1]
    cfg.atm_file = str(folder / 'atm_file.txt')
    header = '# (dyne/cm2) (K)\nPressure Temp'
    table = np.c_[pressure, temperature]
    np.savetxt(cfg.atm_file, table, fmt='%.17e', header=header, comments='')
    cfg.Kzz_prof, cfg.const_Kzz = 'const', 1e5  # cm2 s-1
    cfg.gs, cfg.Rp = 1000.0, 6.37e8  # cm s-2, cm
    cfg.ini_mix, cfg.const_mix = 'const_mix', {'H2': 0.5, 'H2O': 0.5}
    cfg.use_fix_sp_bot = {'H2O': 0.5}
    cfg.atom_list = ['H', 'O', 'C']
    cfg.use_photo, cfg.use_condense, cfg.use_settling = False, True, True
    cfg.condense_sp = cfg.use_relax = ['H2O']
    cfg.non_gas_sp, cfg.r_p, cfg.rho_p = ['H2O_l_s'], {'H2O_l_s': 1e-3}, {'H2O_l_s': 1.0}
    network = Path(vulcan.__file__).parents[2] / 'thermo/CHO_photo_network_lowT.txt'
    cfg.network = shutil.copy(network, folder)


def main(column, folder, name, *options):
    """Set the config, run the model and leave `<folder>/<name>.nc`."""
    folder = Path(folder) / name
    folder.mkdir()
    options = {k: ast.literal_eval(v) for k, v in (option.split('=') for option in options)}
    cfg = vulcan.Config()
    if column == 'hd189':
        for key, value in HD189.items():
            setattr(cfg, key, value)
        cfg.network = shutil.copy(DATA / 'hd189_network_tsai2021.txt', folder)
    elif column == 'cold_steam':
        cold_steam(cfg, folder)
    else:
        extra = {k: options.pop(k, None) for k in ('water', 'seed')}
        stored_column(cfg, column, folder, **extra)
    cfg.plot_TP = cfg.use_live_plot = cfg.use_plot_end = cfg.use_plot_evo = False
    cfg.save_type, cfg.clean_output, cfg.print_prog_num = ['netcdf'], False, 500
    cfg.output_dir = cfg.plot_dir = f'{folder.parent}/'
    cfg.out_name = name
    cfg.count_max = 6000  # a column that needs more steps has no steady state
    for key, value in options.items():
        assert hasattr(cfg, key), key
        setattr(cfg, key, value)
    vulcan.run_vulcan(cfg)


if __name__ == '__main__':
    main(*sys.argv[1:])
