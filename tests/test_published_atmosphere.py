"""The atmosphere of HD 189733 b against the published result of VULCAN.

The run takes about 5 minutes, so it is in the slow tier.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import netCDF4
import numpy as np
import pytest

import vulcan
from vulcan.paths import VULCAN_DIR

pytestmark = [pytest.mark.slow, pytest.mark.timeout(3600)]

DATA = Path(__file__).parent / 'validation' / 'data'
SPECIES = 'H2O CO CO2 CH4 NH3 N2 HCN H OH O O2 C2H2 NO'.split()
# lowest pressure [dyn cm-2] of each range and the largest difference [dex] that it may have
LIMITS = {1e3: 0.03, 1.0: 0.10, 0.0: 0.20}
CH4_VENOT, CH4_MOSES = 5.20e-6, 1.51e-5  # quenched CH4 of 2 other codes

# The published configuration, cfg_HD189.txt, where it differs from the defaults of VULCAN
_SCRIPT = """
import sys

import vulcan

tree, network, out_dir = sys.argv[1:]
assert vulcan.__file__.startswith(tree), vulcan.__file__
cfg = vulcan.Config()
cfg.network, cfg.atom_list = network, ['H', 'O', 'C', 'N']
cfg.use_solar = False
cfg.O_H, cfg.C_H, cfg.N_H, cfg.He_H = 6.0618e-4, 2.7761e-4, 8.1853e-5, 0.09692
cfg.nz, cfg.P_b, cfg.P_t = 150, 1e9, 1e-2  # dyn cm-2
cfg.use_vz = False
cfg.dttry, cfg.dt_min, cfg.dt_max = 1e-10, 1e-14, 1e17  # s
cfg.rtol, cfg.use_adapt_rtol = 0.5, False
cfg.output_dir, cfg.plot_dir, cfg.out_name = out_dir, out_dir + 'plot/', 'hd189'
cfg.plot_TP = cfg.use_live_plot = cfg.use_plot_end = cfg.use_plot_evo = False
cfg.use_print_prog, cfg.save_type = False, ['netcdf']
vulcan.run_vulcan(cfg)
"""


@pytest.fixture(scope='module')
def atmosphere(tmp_path_factory):
    """Output file of the published model, made by a copy of the package.

    The run compiles its own network into the package, so it needs a copy and its own process.
    """
    folder = tmp_path_factory.mktemp('hd189')
    tree, out = folder / 'vulcan_copy', folder / 'out'
    out.mkdir()
    shutil.copytree(Path(vulcan.__file__).parent, tree / 'src' / 'vulcan')
    shutil.copytree(Path(VULCAN_DIR) / 'fastchem_vulcan', tree / 'fastchem_vulcan')
    for name in ('thermo', 'atm'):
        (tree / name).symlink_to(Path(VULCAN_DIR) / name)
    network = shutil.copy(DATA / 'ncho_network_tsai2021.txt', folder)
    done = subprocess.run(
        [sys.executable, '-c', _SCRIPT, str(tree), str(network), f'{out}/'],
        env=os.environ
        | {'PYTHONPATH': str(tree / 'src'), 'OMP_NUM_THREADS': '1', 'MPLBACKEND': 'Agg'},
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr[-2000:]
    return out / 'hd189.nc'


@pytest.mark.reference_pinned
def test_hd189733b_has_the_published_mixing_ratios(atmosphere, validation_plot):
    """13 species of HD 189733 b agree with the published run of VULCAN at each pressure.

    Reference: Tsai et al. (2021), https://doi.org/10.3847/1538-4357/ac29bc, Sect. 3.1 and the
    table HD189_NCHO_nominal.txt of its supplement, with the network and the configuration of
    that run. The limits are 0.03 dex below 1 mbar, 0.10 dex up to 1 ubar and 0.20 dex above,
    where a species has more than 1e-10. The start in chemical equilibrium is 10 times further
    away. The quenched CH4 lies between the values of Venot et al. (2012) and Moses et al. (2011).
    """
    table = np.genfromtxt(DATA / 'hd189733b_tsai2021.csv', delimiter=',', names=True)
    published = np.array([table[sp] for sp in SPECIES])
    with netCDF4.Dataset(atmosphere) as ds:
        ds.set_auto_mask(False)
        assert ds.termination == 'converged to steady state'
        columns = [list(ds['species'][:]).index(sp) for sp in SPECIES]
        pressure = ds['p'][:]
        x, density = ds['x_gas'][:][:, columns].T, ds['N_gas_ini'][:]
        start = (density[:, columns] / density.sum(axis=1, keepdims=True)).T
    np.testing.assert_allclose(pressure, table['p'], rtol=1e-3)

    def difference(mixing_ratio):
        """Largest difference [dex] over the species with more than 1e-10, in each layer."""
        with np.errstate(divide='ignore'):
            dex = np.abs(np.log10(mixing_ratio / published))
        return np.where(published > 1e-10, dex, 0.0).max(axis=0)

    limit = np.select([pressure > low for low in LIMITS], LIMITS.values())
    assert np.all(difference(x) < limit), dict(zip(SPECIES, np.abs(np.log10(x / published))))
    for low, high in ((1e3, 1e9), (1.0, 1e3), (0.0, 1.0)):
        layers = (pressure > low) & (pressure <= high)
        assert difference(start)[layers].max() > 10 * limit[layers].max()
    quenched = x[SPECIES.index('CH4')][np.abs(np.log(pressure / 1e5)).argmin()]  # 0.1 bar
    assert CH4_VENOT < quenched < CH4_MOSES

    def figure():
        import matplotlib.pyplot as plt

        fig, (left, right) = plt.subplots(
            1, 2, sharey=True, figsize=(7.0, 4.4), width_ratios=(2, 1)
        )
        bar = pressure / 1e6
        for i, sp in enumerate(('H', 'H2O', 'CO', 'CH4', 'NH3', 'HCN', 'CO2')):
            j = SPECIES.index(sp)
            label = ''.join(f'$_{c}$' if c.isdigit() else c for c in sp)
            left.loglog(published[j], bar, '-', color=f'C{i}', label=label)
            left.loglog(x[j][4::12], bar[4::12], 'o', mfc='none', color=f'C{i}')
        left.set(xlim=(1e-10, 2), ylim=(1e3, 1e-8), xlabel='Mixing ratio')
        left.set_ylabel('Pressure [bar]')
        fig.legend(*left.get_legend_handles_labels(), loc='outside upper center', ncol=7)
        right.semilogy(difference(x), bar, '-', color='C0')
        right.semilogy(limit, bar, '--', color=plt.rcParams['text.color'])
        right.set(xlim=(0, 0.25), xlabel='Difference [dex]')
        return fig

    validation_plot(figure, 'hd189733b_profiles')
