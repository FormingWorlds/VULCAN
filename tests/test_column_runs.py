"""Runs of a whole column: the atmosphere of HD 189733 b against its published abundances.

The run takes 2 to 5 minutes, so it is in the slow tier.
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
from vulcan.build_atm import compo, compo_row
from vulcan.paths import VULCAN_DIR

pytestmark = [pytest.mark.slow, pytest.mark.timeout(3600)]

DATA = Path(__file__).parent / 'validation' / 'data'
SPECIES = 'H2O CO CO2 CH4 NH3 N2 HCN H OH O O2 C2H2 NO'.split()
# lowest and highest pressure [dyn cm-2] of each range and the largest difference [dex] there
RANGES = ((1e3, 1e10, 0.03), (1.0, 1e3, 0.10))
# atoms per H atom in the gas; FastChem puts 17 % of the oxygen into gases that VULCAN leaves out
ELEMENTS = {'C': 2.7761e-4, 'N': 8.1853e-5, 'O': 5.0225e-4, 'He': 0.09692}

# The published configuration, cfg_HD189.txt, where it differs from the defaults of VULCAN. Both
# have `use_topflux = False`, so no hydrogen escapes. A stricter `loss_eps` keeps the elements.
_SCRIPT = """
import sys

import vulcan

tree, network, out_dir = sys.argv[1:]
assert vulcan.__file__.startswith(tree), vulcan.__file__
cfg = vulcan.Config()
cfg.network, cfg.atom_list = network, ['H', 'O', 'C', 'N']
cfg.use_solar = False
cfg.O_H, cfg.C_H, cfg.N_H = 6.0618e-4, 2.7761e-4, 8.1853e-5  # He / H is that of the Sun
cfg.nz, cfg.P_b, cfg.P_t = 150, 1e9, 1e-2  # dyn cm-2
cfg.use_vz = cfg.use_topflux = False
cfg.dttry, cfg.dt_min, cfg.dt_max = 1e-10, 1e-14, 1e17  # s
cfg.rtol, cfg.use_adapt_rtol, cfg.loss_eps = 0.5, False, 1e-3
cfg.output_dir, cfg.plot_dir, cfg.out_name = out_dir, out_dir + 'plot/', 'hd189'
cfg.plot_TP = cfg.use_live_plot = cfg.use_plot_end = cfg.use_plot_evo = False
cfg.use_print_prog, cfg.save_type = False, ['netcdf']
vulcan.run_vulcan(cfg)
"""


@pytest.fixture(scope='module')
def output_file(tmp_path_factory):
    """Output file of the published model, made by a copy of the package.

    The run compiles its own network into the package, so it needs a copy and its own process.
    """
    binary = Path(VULCAN_DIR) / 'fastchem_vulcan' / 'fastchem'
    if not binary.is_file() or not os.access(binary, os.X_OK):
        pytest.fail('Build FastChem first with make -C fastchem_vulcan')
    folder = tmp_path_factory.mktemp('hd189')
    tree, out = folder / 'vulcan_copy', folder / 'out'
    out.mkdir()
    shutil.copytree(Path(vulcan.__file__).parent, tree / 'src' / 'vulcan')
    shutil.copytree(Path(VULCAN_DIR) / 'fastchem_vulcan', tree / 'fastchem_vulcan')
    for name in ('thermo', 'atm'):
        (tree / name).symlink_to(Path(VULCAN_DIR) / name)
    # a copy, because VULCAN writes the network file again when it compiles it
    network = shutil.copy(DATA / 'hd189_network_tsai2021.txt', folder)
    done = subprocess.run(
        [sys.executable, '-c', _SCRIPT, str(tree), str(network), f'{out}/'],
        env=os.environ
        | {'PYTHONPATH': str(tree / 'src'), 'OMP_NUM_THREADS': '1', 'MPLBACKEND': 'Agg'},
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr[-2000:]
    return out / 'hd189.nc'


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_hd189733b_has_the_published_abundances(output_file, plot_of_run):
    """Compare 13 gases of HD 189733 b with the published run down to 1 microbar.

    Reference: Tsai et al. (2021), https://doi.org/10.3847/1538-4357/ac29bc, Sect. 3.1 and the
    table HD189_NCHO_nominal.txt of its supplement, with the network and the configuration of
    that run. The limits are 0.03 dex at pressures above 1 mbar and 0.10 dex down to 1 ubar, for
    a species with more than 1e-10. At lower pressures a change of 1e-12 in the radius of the star
    already changes the result. In each range CH4, NH3 and HCN each start more than 10 times
    the limit from the table in at least 1 layer. The element checks extend to 1 microbar.
    Mixing keeps CH4 nearly
    constant from 1 bar to 10 mbar, where its equilibrium falls by a factor of 9.
    """
    table = np.genfromtxt(DATA / 'hd189_tsai2021.csv', delimiter=',', names=True, skip_header=2)
    published = np.array([table[sp] for sp in SPECIES])
    with netCDF4.Dataset(output_file) as ds:
        ds.set_auto_mask(False)
        assert ds.termination == 'converged to steady state'
        columns = [list(ds['species'][:]).index(sp) for sp in SPECIES]
        pressure, temperature = ds['p'][:], ds['tmp'][:]
        end, density = ds['x_gas'][:], ds['N_gas_ini'][:]
        atoms = compo[[compo_row.index(sp) for sp in ds['species'][:]]]
        assert ds.use_moldiff == 'y'
    np.testing.assert_allclose(pressure, table['pressure'], rtol=1e-3)
    profile = np.loadtxt(Path(VULCAN_DIR) / 'atm' / 'atm_HD189_Kzz.txt', skiprows=2)
    assert np.all(np.diff(profile[:, 0]) < 0)
    expected = np.interp(pressure, profile[::-1, 0], profile[::-1, 1])
    np.testing.assert_allclose(temperature, expected, rtol=1e-3)
    assert np.all(density >= 0.0) and np.all(end >= 0.0)
    begin = density / density.sum(axis=1, keepdims=True)
    x, start = end[:, columns].T, begin[:, columns].T
    np.testing.assert_allclose(end.sum(axis=1), 1.0, rtol=1e-9)
    deep = pressure > 1e3
    middle = (pressure > 1.0) & ~deep
    for gas, rtol in ((begin[pressure > 1.0], 1e-3), (end[deep], 2e-3), (end[middle], 0.02)):
        assert len(gas) > 0
        for element, ratio in ELEMENTS.items():
            found = gas @ atoms[element] / (gas @ atoms['H'])
            np.testing.assert_allclose(found, ratio, rtol=rtol, err_msg=element)

    def difference(mixing_ratio):
        """Absolute difference [dex] per gas and layer above the abundance threshold."""
        with np.errstate(divide='ignore', invalid='ignore'):
            dex = np.abs(np.log10(mixing_ratio / published))
        return np.where(published > 1e-10, dex, 0.0)

    initial = difference(start)
    final = difference(x).max(axis=0)

    for (low, high, limit), count in zip(RANGES, (82, 40)):
        layers = (pressure > low) & (pressure <= high)
        assert layers.sum() == count
        assert final[layers].max() < limit
        for sp in ('CH4', 'NH3', 'HCN'):
            assert initial[SPECIES.index(sp), layers].max() > 10 * limit, sp
        assert x[:, layers][published[:, layers] <= 1e-10].max() < 1.3e-10  # still a trace
    mixed = (pressure > 9e3) & (pressure < 1e6)
    methane, at_start = (y[SPECIES.index('CH4')][mixed] for y in (x, start))
    assert methane.max() < 1.2 * methane.min()
    assert at_start[0] > 8 * at_start[-1]  # from 1 bar to 10 mbar

    def figure():
        import matplotlib.pyplot as plt

        fig, (left, right) = plt.subplots(
            1, 2, sharey=True, figsize=(7.0, 4.4), width_ratios=(2, 1), layout='constrained'
        )
        bar, ink = pressure / 1e6, plt.rcParams['text.color']
        shown = [SPECIES.index(sp) for sp in ('H2O', 'CO', 'CH4', 'NH3', 'HCN')]
        for j, label in zip(shown, ('H$_2$O', 'CO', 'CH$_4$', 'NH$_3$', 'HCN')):
            left.loglog(published[j][::4], bar[::4], '-', label=label)
        dots = np.arange(4, 150, 12)
        left.plot(x[shown][:, dots].ravel(), np.tile(bar[dots], len(shown)), '.', color=ink)
        left.set(xlim=(1e-10, 1e-2), ylim=(1e3, 1e-8), xlabel='Mixing ratio')
        left.set_ylabel('Pressure [bar]')
        fig.legend(*left.get_legend_handles_labels(), loc='outside upper center', ncol=5)
        right.semilogy(final, bar, '-', color='C0')
        limits = [limit for *_, limit in RANGES for _ in range(2)]
        edges = [min(p, 1e9) / 1e6 for low, high, _ in RANGES for p in (high, low)]
        right.semilogy(limits, edges, '--', color=ink)
        right.set(xlim=(0, 0.25), xlabel='Difference [dex]')
        left.set(xticks=[1e-9, 1e-6, 1e-3], yticks=[1e-6, 1e-3, 1, 1e3])
        left.minorticks_off()
        return fig

    plot_of_run(figure, 'hd189733b_abundances')
