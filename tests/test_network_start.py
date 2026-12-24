"""A start of the whole model with the sulfur network that PROTEUS selects by default."""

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
from vulcan.paths import THERMO_DIR, VULCAN_DIR

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

NETWORK = 'SNCHO_photo_network_2025.txt'

_START_SCRIPT = """
import sys

import vulcan

tree, network, out_dir = sys.argv[1:]
assert vulcan.__file__.startswith(tree), vulcan.__file__
cfg = vulcan.Config()
cfg.network = network
cfg.atom_list = ['H', 'O', 'C', 'N', 'S']
cfg.nz = 10
cfg.output_dir, cfg.plot_dir = out_dir, out_dir + 'plot/'
cfg.plot_TP = cfg.use_live_plot = cfg.use_plot_end = cfg.use_plot_evo = False
cfg.save_type = ['netcdf']
cfg.out_name = 'start'
cfg.count_max = 0  # the loop ends when the step count is above this
vulcan.run_vulcan(cfg)
"""


def _column(ds, density, element):
    """Atoms of one element above each cm2 of the surface [cm-2]."""
    atoms = [compo[compo_row.index(sp)][element] for sp in ds['species'][:]]
    return np.diff(ds['zl'][:]) @ ds[density][:] @ np.array(atoms, dtype=float)


@pytest.mark.physics_invariant
def test_the_model_starts_with_the_2025_sulfur_network(tmp_path):
    """VULCAN compiles the network, starts it from chemical equilibrium and makes one step.

    The run uses its own copy of the package, because the compiled network and the FastChem
    files are written into it. FastChem names the C3H4 isomers CH3C2H and C3H4, and has no
    H2CS: propyne starts above allene, which is the less stable one, and H2CS starts at zero
    and is made by the step. The written column keeps the ratios of its elements.
    """
    tree = tmp_path / 'vulcan_copy'
    shutil.copytree(Path(vulcan.__file__).parent, tree / 'src' / 'vulcan')
    shutil.copytree(Path(VULCAN_DIR) / 'fastchem_vulcan', tree / 'fastchem_vulcan')
    for folder in ('thermo', 'atm'):
        (tree / folder).symlink_to(Path(VULCAN_DIR) / folder)
    network_file = shutil.copy(Path(THERMO_DIR) / NETWORK, tmp_path)  # renumbered in place
    run = subprocess.run(
        [sys.executable, '-c', _START_SCRIPT, str(tree), network_file, f'{tmp_path}/out/'],
        env=os.environ
        | {'PYTHONPATH': str(tree / 'src'), 'OMP_NUM_THREADS': '1', 'MPLBACKEND': 'Agg'},
        capture_output=True,
        text=True,
    )
    assert run.returncode == 0, run.stderr[-2000:]
    with netCDF4.Dataset(tmp_path / 'out' / 'start.nc') as ds:
        ds.set_auto_mask(False)
        assert ds.steps == 1
        mass = dict(zip(ds['species'][:], ds['molecular_mass'][:]))  # g/mol
        start = dict(zip(ds['species'][:], ds['N_gas_ini'][:].T))  # cm-3 in each layer
        h2cs = ds['N_gas'][:, list(ds['species'][:]).index('H2CS')]
        photolysis = list(ds['reaction_equation'][:]).index('H2CS -> H2 + CS')
        assert np.all(ds['rate_coefficient'][:, photolysis] > 1e-6)  # s-1
        for element in 'CNOS':
            before, after = (
                _column(ds, density, element) / _column(ds, density, 'H')
                for density in ('N_gas_ini', 'N_gas')
            )
            assert after == pytest.approx(before, rel=1e-10)
    assert np.all((start['CH3CCH'] > start['CH2CCH2']) & (start['CH2CCH2'] > 0))
    assert np.all(start['H2CS'] == 0)
    assert np.isfinite(h2cs).all() and h2cs.max() > 1  # cm-3
    h, c, sulfur = 1.008, 12.011, 32.06
    assert mass['H2CS'] == pytest.approx(2 * h + c + sulfur, abs=0.01)
    assert mass['CH3CCH'] == pytest.approx(4 * h + 3 * c, abs=0.01)
