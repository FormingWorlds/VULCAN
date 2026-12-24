"""A start of the whole model with the sulfur network that PROTEUS selects by default."""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import netCDF4
import numpy as np
import pytest

import vulcan
from vulcan.paths import THERMO_DIR, VULCAN_DIR

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

NETWORK = 'SNCHO_photo_network_2025.txt'

# Compiles the network and makes one step of the default column with H, C, N, O and S
_START_SCRIPT = """
import sys

import vulcan

tree, network, out_dir = sys.argv[1:]
assert vulcan.__file__.startswith(tree), vulcan.__file__
cfg = vulcan.Config()
cfg.network = network
cfg.atom_list = ['H', 'O', 'C', 'N', 'S']
cfg.ini_mix = 'const_mix'
cfg.const_mix = {'H2': 0.8, 'He': 0.1, 'H2O': 0.04, 'CH4': 0.03, 'N2': 0.01, 'H2S': 0.02}
cfg.nz = 10
cfg.output_dir, cfg.plot_dir = out_dir, out_dir + 'plot/'
cfg.plot_TP = cfg.use_live_plot = cfg.use_plot_end = cfg.use_plot_evo = False
cfg.save_type = ['netcdf']
cfg.out_name = 'start'
cfg.count_max = 0  # the loop ends when the step count is above this
vulcan.run_vulcan(cfg)
"""


def test_the_model_starts_with_the_2025_sulfur_network(tmp_path):
    """VULCAN compiles the network, finds every species in its data files and makes a step.

    The run uses its own copy of the package, because the compiled network is written into it.
    The written column holds the species that the network adds, with the molar mass of their
    atoms, and keeps its elements.
    """
    tree = tmp_path / 'vulcan_copy'
    shutil.copytree(Path(vulcan.__file__).parent, tree / 'src' / 'vulcan')
    for folder in ('thermo', 'atm', 'fastchem_vulcan'):
        (tree / folder).symlink_to(Path(VULCAN_DIR) / folder)
    network_file = shutil.copy(Path(THERMO_DIR) / NETWORK, tmp_path)  # renumbered in place
    run = subprocess.run(
        [sys.executable, '-c', _START_SCRIPT, str(tree), network_file, f'{tmp_path}/out/'],
        env={'PYTHONPATH': str(tree / 'src'), 'OMP_NUM_THREADS': '1', 'MPLBACKEND': 'Agg'},
        capture_output=True,
        text=True,
    )
    assert run.returncode == 0, run.stderr[-2000:]
    with netCDF4.Dataset(tmp_path / 'out' / 'start.nc') as ds:
        assert ds.steps == 1
        species = [str(sp) for sp in ds['species'][:]]
        mass = dict(zip(species, ds['molecular_mass'][:]))  # g/mol
        np.testing.assert_allclose(ds['atom_loss'][:], 0.0, atol=1e-10)
    assert {'H2CS', 'CH3CCH', 'CH2CCH2', 'CS2'} <= set(species)
    h, c, sulfur = 1.008, 12.011, 32.06
    assert mass['H2CS'] == pytest.approx(2 * h + c + sulfur, abs=0.01)
    assert mass['CH3CCH'] == pytest.approx(4 * h + 3 * c, abs=0.01)
