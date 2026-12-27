"""A start of the whole model with the sulfur network that PROTEUS selects by default."""

from __future__ import annotations

import json
import os
import re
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
from vulcan.phy_const import Navo, kb

# The first run compiles the sulfur network before it takes a step.
pytestmark = [pytest.mark.smoke, pytest.mark.timeout(120)]

NETWORK = 'SNCHO_photo_network_2025.txt'

_START_SCRIPT = """
import json
import sys

import vulcan

tree, network, out_dir, name, settings = sys.argv[1:]
assert vulcan.__file__.startswith(tree), vulcan.__file__
cfg = vulcan.Config()
cfg.network = network
cfg.atom_list = ['H', 'O', 'C', 'N', 'S']
cfg.nz = 10
cfg.P_b, cfg.P_t = 1e7, 0.1  # dyn cm-2; the solver accepts the first step of this column
cfg.output_dir, cfg.plot_dir = out_dir, out_dir + 'plot/'
cfg.plot_TP = cfg.use_live_plot = cfg.use_plot_end = cfg.use_plot_evo = False
cfg.save_type = ['netcdf']
cfg.clean_output = False
cfg.out_name = name
cfg.count_max = 0  # the loop ends when the step count is above this
for key, value in json.loads(settings).items():
    assert hasattr(cfg, key), key
    setattr(cfg, key, value)
vulcan.run_vulcan(cfg, make_network=name == 'compiled')
"""


def _column(ds, density, element):
    """Atoms of one element above each cm2 of the surface [cm-2]."""
    atoms = [compo[compo_row.index(sp)][element] for sp in ds['species'][:]]
    return np.diff(ds['zl'][:]) @ ds[density][:] @ np.array(atoms, dtype=float)


@pytest.fixture(scope='module')
def package(tmp_path_factory):
    """Folder with a copy of the package and `run(name)`, which starts VULCAN with it.

    The compiled network and the FastChem files are written into the package, so the run needs
    its own copy. The run called 'compiled' compiles the network; the others use that result.
    Each run gets the shipped network file, which compiling renumbers, and `settings` of its config.
    """
    folder = tmp_path_factory.mktemp('package')
    tree = folder / 'vulcan_copy'
    shutil.copytree(Path(vulcan.__file__).parent, tree / 'src' / 'vulcan')
    shutil.copytree(Path(VULCAN_DIR) / 'fastchem_vulcan', tree / 'fastchem_vulcan')
    for name in ('thermo', 'atm'):
        (tree / name).symlink_to(Path(VULCAN_DIR) / name)
    out = folder / 'out'
    out.mkdir()

    def run(name, **settings):
        network_file = shutil.copy(Path(THERMO_DIR) / NETWORK, folder)
        done = subprocess.run(
            [sys.executable, '-c', _START_SCRIPT, str(tree), network_file, f'{out}/', name]
            + [json.dumps(settings)],
            env=os.environ
            | {'PYTHONPATH': str(tree / 'src'), 'OMP_NUM_THREADS': '1', 'MPLBACKEND': 'Agg'},
            capture_output=True,
            text=True,
        )
        assert done.returncode == 0, done.stderr[-2000:]
        assert 'Clipping negative solutions' not in done.stdout + done.stderr
        renumbered = Path(network_file).read_text() != (Path(THERMO_DIR) / NETWORK).read_text()
        assert renumbered == (name == 'compiled')  # only compiling writes the file
        return out / f'{name}.nc'

    return tree, run


@pytest.fixture(scope='module')
def first_run(package):
    """Output file of the run that compiles the network."""
    return package[1]('compiled')


@pytest.mark.physics_invariant
def test_the_model_starts_with_the_2025_sulfur_network(package, first_run):
    """VULCAN compiles the network, starts it from chemical equilibrium and makes one step.

    FastChem names propyne CH3C2H and allene C3H4, and has no H2CS: the 2 isomers start at the
    amounts of a second run of FastChem, and H2CS starts at zero and is made by the step. The
    written column keeps the ratios of its elements.
    """
    fastchem = package[0] / 'fastchem_vulcan'
    subprocess.run(['./fastchem', 'input/config.input'], cwd=fastchem, check=True)
    equilibrium = np.genfromtxt(fastchem / 'output' / 'vulcan_EQ.dat', names=True)
    with netCDF4.Dataset(first_run) as ds:
        ds.set_auto_mask(False)
        assert ds.steps == 1
        mass = dict(zip(ds['species'][:], ds['molecular_mass'][:]))  # g/mol
        start = dict(zip(ds['species'][:], ds['N_gas_ini'][:].T))  # cm-3 in each layer
        gas = ds['number_density_total'][:]  # cm-3
        pressure, temperature = ds['p'][:], ds['tmp'][:]  # dyn cm-2, K
        h2cs = ds['N_gas'][:, list(ds['species'][:]).index('H2CS')]
        photolysis = list(ds['reaction_equation'][:]).index('H2CS -> H2 + CS')
        assert np.all(ds['rate_coefficient'][:, photolysis] > 1e-6)  # s-1
        for element in 'CNOS':
            before, after = (
                _column(ds, density, element) / _column(ds, density, 'H')
                for density in ('N_gas_ini', 'N_gas')
            )
            assert after == pytest.approx(before, rel=1e-10)
    np.testing.assert_allclose(equilibrium['P'], pressure / 1e6, rtol=1e-3)  # bar
    # FastChem reads the temperature with 1 decimal
    np.testing.assert_allclose(equilibrium['T'], temperature, rtol=0, atol=0.051)  # K
    for sp, column in (('CH3CCH', 'CH3C2H'), ('CH2CCH2', 'C3H4')):
        np.testing.assert_allclose(start[sp], equilibrium[column] * gas, rtol=1e-6)
    assert np.all((start['CH3CCH'] > start['CH2CCH2']) & (start['CH2CCH2'] > 0))
    assert np.all(start['H2CS'] == 0)
    assert np.isfinite(h2cs).all() and h2cs.max() > 1  # cm-3
    h, c, sulfur = 1.008, 12.011, 32.06
    assert mass['H2CS'] == pytest.approx(2 * h + c + sulfur, abs=0.01)
    assert mass['CH3CCH'] == pytest.approx(4 * h + 3 * c, abs=0.01)


def test_compiled_chemistry_gives_each_photolysis_reaction_its_own_rate(package, first_run):
    """A run with compiled chemistry has the photolysis rates of the run that compiled it.

    The shipped file prints numbers that are not those of its rows. Compiling writes the row
    numbers into the file; the second run reads the shipped file again.
    """
    listed = (Path(THERMO_DIR) / NETWORK).read_text().partition('# photo')[2]
    listed = {' '.join(reaction.split()) for reaction in re.findall(r'\[(.*?)\]', listed)}
    assert len(listed) == 61
    rates = []
    for result in (first_run, package[1]('reused')):
        with netCDF4.Dataset(result) as ds:
            ds.set_auto_mask(False)
            names, types = ds['reaction_equation'][:], ds['reaction_type'][:]
            k = ds['rate_coefficient'][:]
            forward = range(0, len(names), 2)  # each reaction is followed by its reverse
            rates.append({names[i]: k[:, i] for i in forward if names[i] in listed})
            labelled = {names[i] for i in forward if types[i] == 'photolysis'}
            assert labelled == listed
            assert [r for r in listed if not rates[-1][r].max() > 0] == []
    compiled, reused = rates
    assert compiled.keys() == listed
    different = [
        r for r in listed if not np.allclose(compiled[r], reused[r], rtol=1e-12, atol=0)
    ]
    assert different == []


@pytest.mark.physics_invariant
def test_a_column_of_steam_can_hold_its_water(package, first_run):
    """90 % steam at 300 K condenses in part for 1 step, and the next 3 steps hold its water.

    The step of 0.3 s is near the relaxation time, and mixing is fast enough to even out the water of
    the layers. A run that holds nothing goes on to saturation.
    The mean molar mass is the mass of gas and ice for each molecule of gas. No particle falls, so
    each layer keeps its 0.45 atoms of O for 1 of H, but for the 0.2 % that mixing moves; a balance
    of the gas alone leaves 0.25.
    """
    settings = dict(
        nz=6,
        P_b=1e6,
        P_t=5e5,
        atm_type='isothermal',
        Tiso=300.0,
        Kzz_prof='const',
        const_Kzz=1e12,
        ini_mix='const_mix',
        const_mix={'H2': 0.1, 'H2O': 0.9},
        atom_list=['H', 'O'],
        use_photo=False,
        use_condense=True,
        condense_sp=['H2O'],
        use_relax=['H2O'],
        non_gas_sp=['H2O_l_s'],
        r_p={'H2O_l_s': 1e-2},
        rho_p={'H2O_l_s': 1.0},
        stop_conden_time=-1,
        fix_species=['H2O'],
        dttry=0.3,
    )
    state = {}
    for name, steps, more in (
        ('start', 1, {}),
        ('held', 4, {}),
        ('free', 4, dict(stop_conden_time=1e30)),
    ):
        run = package[1](name, **(settings | more), count_max=steps - 1)
        with netCDF4.Dataset(run) as ds:
            ds.set_auto_mask(False)
            assert ds.steps == steps
            species, density = list(ds['species'][:]), ds['N_gas'][:]
            mass, mean_mass = ds['molecular_mass'][:], ds['mean_molecular_weight'][:]
            pressure, temperature = ds['p'][:], ds['tmp'][:]
            edge, thickness = ds['pl'][:], np.diff(ds['zl'][:])  # [dyn cm-2], [cm]
            below = np.append(0.0, ds['zl'][1:-1])  # [cm], where the model takes the gravity
            gravity = ds.gs * (ds.Rp / (ds.Rp + below)) ** 2  # [cm s-2]
        water, ice = species.index('H2O'), species.index('H2O_l_s')
        gas = pressure / kb / temperature
        state[name] = density[:, water] / gas
        np.testing.assert_allclose(density.sum(axis=1) - density[:, ice], gas, rtol=1e-10)
        np.testing.assert_allclose(mean_mass, density @ mass / gas, rtol=1e-6)
        atoms = [[compo[compo_row.index(sp)][el] for el in 'HO'] for sp in species]
        hydrogen, oxygen = (density @ np.array(atoms, float)).T
        np.testing.assert_allclose(oxygen / hydrogen, 0.45, rtol=1e-2)
        assert np.all(density[:, ice] > 0.1 * gas)
        # each layer holds the mass of its pressure, and the column the atoms it had at the start
        layer = pressure * np.log(edge[:-1] / edge[1:])  # [dyn cm-2]
        np.testing.assert_allclose(
            density @ mass * thickness / Navo, layer / gravity, rtol=1e-6
        )
        start = (layer / gravity[0]).sum() * Navo / (0.1 * 2.016 + 0.9 * 18.016)  # [cm-2]
        np.testing.assert_allclose(
            [hydrogen @ thickness, oxygen @ thickness], [2.0 * start, 0.9 * start], rtol=3e-3
        )
    np.testing.assert_allclose(state['held'], state['start'], rtol=1e-12)
    assert np.all(state['free'] < 0.5 * state['start'])
