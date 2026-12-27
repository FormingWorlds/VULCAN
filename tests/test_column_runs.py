"""Runs of whole columns: rare gases, clouds, published abundances, atoms, and the steps."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace

import netCDF4
import numpy as np
import pytest

import vulcan
from vulcan.build_atm import compo, compo_row
from vulcan.paths import VULCAN_DIR

pytestmark = [pytest.mark.slow, pytest.mark.timeout(3600)]

HERE = Path(__file__).parent
RUNS = {  # name: column and options of `column_run.py`
    'steam_1': ('steam', 'seed=1'),
    'steam_2': ('steam', 'seed=2'),
    'steam_3': ('steam', 'seed=3'),
    'water_free': ('steam', 'water=0.05'),
    'water_short': ('steam', 'water=0.05', 'dt_max=3e3'),
    'early_lo': ('early', 'rtol=0.1'),
    'early_hi': ('early', 'rtol=0.9'),
    'early_short': ('early', 'rtol=0.1', 'dt_max=3e3'),
    'default_free': ('default',),
    'default_short': ('default', 'dt_max=3e3'),
    'hd189': ('hd189',),
    'cold_steam': ('cold_steam', 'count_min=12000', 'count_max=14000'),
}
LABELS = {  # of the runs in the plot of the atoms
    'steam_1': '57 % water',
    'water_free': '5 % water',
    'water_short': '5 % water, short steps',
    'early_lo': '0.065 Myr',
    'early_hi': '0.065 Myr, rtol 0.9',
    'early_short': '0.065 Myr, short steps',
    'default_free': '0.22 Myr',
    'default_short': '0.22 Myr, short steps',
    'hd189': 'HD 189733 b',
}
RARE = 1e-15  # smallest mixing ratio that the comparisons of 2 runs use


def _read(path):
    """Final state, rates and counts of one run from its output file."""
    with netCDF4.Dataset(path) as ds:
        ds.set_auto_mask(False)
        species = list(ds['species'][:])
        atoms = compo[[compo_row.index(sp) for sp in species]]
        return SimpleNamespace(
            pressure=ds['p'][:] / 1e6,  # bar
            species=species,
            x=ds['x_gas'][:],
            density=dict(zip(species, ds['N_gas'][:].T)) | {'M': ds['third_body_density'][:]},
            x_start=ds['N_gas_ini'][:] / ds['N_gas_ini'][:].sum(axis=1, keepdims=True),
            rate=dict(zip(ds['reaction_equation'][:], ds['rate_coefficient'][:].T)),
            mass=ds['molecular_mass'][:],  # g/mol
            atoms={str(a): atoms[a].astype(float) for a in ds['atom'][:]},
            atom_loss=dict(zip(ds['atom'][:], ds['atom_loss'][:])),
            steps=int(ds.steps),
            poor_solves=int(ds.linear_solve_repeats + ds.steps_refused_by_solve),
            steady=int(ds.end_case) == 1,
        )


@pytest.fixture(scope='module')
def run(tmp_path_factory):
    """Function `run(name, ...)` with the results of these runs of `RUNS`; each one runs once.

    `VULCAN_TEST_JOBS` is the number of runs at the same time. The output files stay in the
    folder `VULCAN_COLUMN_RUNS` when it is set, and a file that is there is not made again.
    """
    folder = tmp_path_factory.mktemp('columns')  # made here, not in the threads of the runs
    out = Path(os.environ.get('VULCAN_COLUMN_RUNS') or folder)

    def start(name):
        file = out / f'{name}.nc'
        if file.exists():
            return
        # a run writes its compiled network and the FastChem files into its package
        tree = folder / f'package_{name}'
        package = Path(vulcan.__file__).parent
        skip = shutil.ignore_patterns('chem_funs.py', '__pycache__')
        shutil.copytree(package, tree / 'src' / 'vulcan', ignore=skip)
        shutil.copytree(Path(VULCAN_DIR) / 'fastchem_vulcan', tree / 'fastchem_vulcan')
        for data in ('thermo', 'atm'):
            (tree / data).symlink_to(Path(VULCAN_DIR) / data)
        column, *options = RUNS[name]
        env = {
            'PYTHONPATH': str(tree / 'src'),
            'OMP_NUM_THREADS': '1',
            'OPENBLAS_NUM_THREADS': '1',
        }
        done = subprocess.run(
            [sys.executable, HERE / 'column_run.py', column, tree, name, *options],
            env=os.environ | env,
            capture_output=True,
            text=True,
        )
        assert done.returncode == 0, f'{name}: {done.stderr[-2000:]}'
        shutil.move(tree / f'{name}.nc', file)

    def results(*names):
        with ThreadPoolExecutor(int(os.environ.get('VULCAN_TEST_JOBS', 1))) as pool:
            list(pool.map(start, names))
        return [_read(out / f'{name}.nc') for name in names]

    return results


def _largest_change(a, b):
    """Largest relative difference of each gas in the layers where a run has more than `RARE`."""
    top = np.maximum(a.x, b.x)
    return np.max(np.where(top > RARE, np.abs(a.x - b.x) / np.maximum(top, RARE), 0.0), axis=0)


def _balance(col, forward, backward, layers, shift=0):
    """Rate of a reaction over that of its reverse; `shift` takes the densities of other layers."""
    rates = []
    for equation in (backward, forward):
        rate = col.rate[equation][layers]
        for sp in equation.partition(' -> ')[0].split(' + '):
            rate = rate * col.density[sp][layers + shift]
        rates.append(rate)
    return rates[0] / rates[1]


def _atoms_per_mass(col, x):
    """Atoms of each element per gram of the column: a layer weighs its pressure difference."""
    log_p = np.log(col.pressure)
    middle = (log_p[1:] + log_p[:-1]) / 2
    edges = np.r_[1.5 * log_p[0] - 0.5 * log_p[1], middle, 1.5 * log_p[-1] - 0.5 * log_p[-2]]
    moles = -np.diff(np.exp(edges)) / (x @ col.mass)
    return {atom: moles @ x @ n for atom, n in col.atoms.items()}


def _scatter_figure(pairs, limit):
    """Figure function: largest difference of 2 runs against the largest mixing ratio of the gas."""

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8.4, 4.2))
        for (label, a, change), marker in zip(pairs, 'osd'):
            top = a.x.max(axis=0)
            used = change > 0
            ax.loglog(top[used], 100 * change[used], marker, ms=4, alpha=0.75, label=label)
        ax.axhline(100 * limit, color='0.55', ls='--', label='limit')
        ax.set(xlabel='Largest mixing ratio of the gas', ylabel='Largest difference [%]')
        ax.set_xticks(10.0 ** np.arange(-15, 1, 5))
        ax.minorticks_off()
        ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize='small')
        fig.tight_layout()
        return fig

    return figure


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_rare_gases_balance_the_fast_reaction_pair_that_controls_them(run, plot_of_run):
    """HC3N and C6H6 obey the balance of their fastest reaction pair in the deepest 4 layers.

    Reference: detailed balance. In these layers all other reactions and the mixing have at most
    3e-5 of the rate of the pair, so the backward rate over the forward rate is 1. The densities
    of the layer above do not fulfil it. HC3N has 0.02 to 14 molecules per cm3 there, in a gas of
    2e20 to 9e20.
    """
    pairs = {
        'CN + C$_2$H$_2$ = HC$_3$N + H': ('CN + C2H2 -> HC3N + H', 'HC3N + H -> CN + C2H2'),
        'C$_6$H$_5$ + H$_2$ = C$_6$H$_6$ + H': (
            'C6H5 + H2 -> C6H6 + H',
            'C6H6 + H -> C6H5 + H2',
        ),
    }
    columns = run('steam_1', 'steam_2', 'steam_3')
    layers = np.arange(4)
    for col in columns:
        for forward, backward in pairs.values():
            np.testing.assert_allclose(_balance(col, forward, backward, layers), 1, atol=1e-3)
            wrong = _balance(col, forward, backward, layers, shift=1)
            assert np.all(np.abs(wrong - 1) > 0.1), wrong

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8.4, 4.2))
        shown = np.arange(12)
        for (label, equations), marker in zip(pairs.items(), 'os'):
            off = np.abs(_balance(columns[0], *equations, shown) - 1)
            ax.loglog(
                np.maximum(off, 1e-9), columns[0].pressure[shown], marker + '-', label=label
            )
        ax.axvline(1e-3, color='0.55', ls='--', label='limit in the 4 deepest layers')
        ax.axhline(np.sqrt(np.prod(columns[0].pressure[3:5])), color='0.55', ls=':')
        ax.invert_yaxis()
        ax.set(xlabel='|backward rate / forward rate - 1|', ylabel='Pressure [bar]')
        ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize='small')
        fig.tight_layout()
        return fig

    plot_of_run(figure, 'rare_gas_balance')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_a_cold_steam_column_has_the_water_of_agni(run, plot_of_run):
    """The water in and above a cloud agrees with AGNI within 5 % in each layer.

    Reference: AGNI, commit a0647c83, `tests/validation/data/agni_cold_steam.csv`. There the water
    is at saturation in the cloud and keeps the smallest value of the layers below it above. The
    run starts with 50 % water in each layer. It takes 12,000 steps, because a rest of this start
    still raises the water high above the cloud by 0.5 % where VULCAN calls the column steady.
    With the fit of Ackerman & Marley (2001), https://doi.org/10.1086/321540, for liquid water,
    the lowest cloud layer has 14 % less water.
    """
    file = HERE / 'validation/data/agni_cold_steam.csv'
    pressure, temperature, water = np.loadtxt(file, delimiter=',', skiprows=3).T
    (col,) = run('cold_steam')
    x = col.x[:, col.species.index('H2O')]
    assert col.steady
    np.testing.assert_allclose(col.pressure, pressure / 1e5, rtol=1e-6)
    np.testing.assert_allclose(x, water, rtol=0.05)
    above = np.flatnonzero(temperature == temperature.min())
    start = col.x_start[:, col.species.index('H2O')]
    np.testing.assert_allclose(start, 0.5, rtol=1e-9)
    np.testing.assert_allclose(x[above[1:]], x[above[1]], rtol=2e-3)  # no source, no loss

    def figure():
        import matplotlib.pyplot as plt

        fig, (ax, side) = plt.subplots(
            1, 2, figsize=(8.4, 4.4), sharey=True, width_ratios=(1.6, 1), layout='constrained'
        )
        ax.loglog(water, pressure / 1e5, label='AGNI')
        ax.loglog(x, col.pressure, 'o', ms=4, mfc='none', label='VULCAN')
        ax.loglog(start, col.pressure, ':', color='0.55', label='start')
        ax.set(xlabel='Mixing ratio of water', ylabel='Pressure [bar]')
        ax.set_ylim(pressure.max() / 1e5, pressure.min() / 1e5)
        ax.set_xticks([1e-6, 1e-4, 1e-2])
        ax.minorticks_off()
        side.minorticks_off()
        side.semilogy(100 * (x / water - 1), col.pressure)
        for limit in (-5, 5):
            side.axvline(limit, color='0.55', ls='--', label='limit' if limit > 0 else None)
        side.set(xlabel='Difference [%]', xlim=(-7, 7), xticks=(-5, 0, 5))
        fig.legend(loc='outside right upper', fontsize='small')
        return fig

    plot_of_run(figure, 'cold_steam_water')


@pytest.mark.reference_pinned
def test_hd189733b_has_the_published_abundances(run, plot_of_run):
    """13 gases of HD 189733 b agree with the published table where they are above 1e-10.

    Reference: supplement of Tsai et al. (2021), https://doi.org/10.3847/1538-4357/ac29bc, 150
    layers, same network and setup. The limits are 0.03 dex above 1 mbar, 0.10 dex from 1 mbar
    to 1 microbar and 0.20 dex above that height.
    """
    file = HERE / 'validation/data/hd189_tsai2021.csv'
    table = np.genfromtxt(file, names=True, delimiter=',', skip_header=2)
    (col,) = run('hd189')
    published = table['pressure'] / 1e6  # bar
    difference, gases = {}, table.dtype.names[1:]
    for sp in gases:
        x = np.log10(np.maximum(col.x[:, col.species.index(sp)], 1e-99))
        x = np.interp(np.log(published[::-1]), np.log(col.pressure[::-1]), x[::-1])[::-1]
        reference = np.log10(np.maximum(table[sp], 1e-99))
        difference[sp] = np.where(table[sp] > 1e-10, x - reference, 0.0)
    bands = ((1e-3, np.inf, 0.03), (1e-6, 1e-3, 0.10), (0.0, 1e-6, 0.20))
    for low, high, limit in bands:
        band = (published >= low) & (published < high)
        largest = {sp: np.abs(dex[band]).max() for sp, dex in difference.items()}
        assert max(largest.values()) < limit, (low, largest)
        assert sum(np.any(table[sp][band] > 1e-10) for sp in gases) >= 8

    def figure():
        import matplotlib.pyplot as plt

        fig, (ax, side) = plt.subplots(
            1, 2, figsize=(8.4, 4.4), sharey=True, width_ratios=(1.6, 1), layout='constrained'
        )
        for i, sp in enumerate(('H2O', 'CO', 'CH4', 'NH3', 'CO2')):
            (line,) = ax.loglog(col.x[::5, col.species.index(sp)], col.pressure[::5], label=sp)
            some = slice(5 * i, None, 25)
            ax.loglog(table[sp][some], published[some], 'o', ms=4, color=line.get_color())
        ax.set(xlim=(1e-10, 2), xlabel='Mixing ratio', ylabel='Pressure [bar]')
        ax.set_xticks(10.0 ** np.arange(-9, 0, 3))
        ax.set_yticks(10.0 ** np.arange(-9, 4, 3))
        ax.minorticks_off()
        ax.set_ylim(published.max(), published.min())
        largest = np.max(np.abs(list(difference.values())), axis=0)
        side.semilogy(largest[::2], published[::2], color='0.55', label='largest')
        edges = [np.clip(band[:2], published.min(), published.max()) for band in bands]
        side.semilogy(
            np.repeat([band[2] for band in bands], 2),
            np.ravel([edge[::-1] for edge in edges]),
            '--',
            color='0.55',
            label='limit',
        )
        side.set(xlabel='Difference [dex]', xlim=(0, 0.24), xticks=(0, 0.1, 0.2))
        fig.legend(loc='outside right upper', fontsize='small')
        return fig

    plot_of_run(figure, 'hd189733b_abundances')


def test_starts_that_differ_by_round_off_have_the_same_end(run, plot_of_run):
    """3 starts of the column with 57 % water that differ by 1e-12 end within 2 % of each other."""
    names = ['steam_1', 'steam_2', 'steam_3']
    columns = run(*names)
    assert all(col.steady for col in columns)
    changes = np.array([_largest_change(a, b) for a, b in combinations(columns, 2)])
    largest = changes.max(axis=0)
    assert largest.max() < 0.02, (columns[0].species[largest.argmax()], largest.max())
    assert np.all(np.count_nonzero(changes, axis=1) > 40)  # gases that each comparison holds
    pairs = [('3 starts', columns[0], largest)]
    plot_of_run(_scatter_figure(pairs, 0.02), 'starts_with_round_off')


def test_a_column_with_5_percent_water_reaches_its_steady_state(run):
    """The run ends at its steady state in at most 3000 steps, the one that short steps give."""
    free, short = run('water_free', 'water_short')
    assert free.steady and short.steady
    assert free.steps <= 3000
    change = _largest_change(free, short)
    assert change.max() < 0.02, (free.species[change.argmax()], change.max())


def test_the_end_state_does_not_depend_on_the_step_tolerance(run, plot_of_run):
    """The default run of PROTEUS at 65,000 yr ends within 1 % for `rtol` 0.1 and 0.9."""
    fine, coarse = run('early_lo', 'early_hi')
    assert fine.steady and coarse.steady
    assert coarse.steps < fine.steps
    change = _largest_change(fine, coarse)
    assert change.max() < 0.01, (fine.species[change.argmax()], change.max())
    pairs = [('rtol 0.1 and 0.9', fine, change)]
    plot_of_run(_scatter_figure(pairs, 0.01), 'step_tolerance')


@pytest.mark.physics_invariant
def test_the_solve_keeps_the_atoms_of_each_column(run, plot_of_run):
    """No element changes by more than 1e-4 in a run, in the count of the code and in a second one.

    The second count uses only the first and the last state in the output file: the atoms per
    gram of the column, with the pressure difference across each layer as its mass.
    """
    counts = {}
    for name, col in zip(LABELS, run(*LABELS), strict=True):
        assert col.poor_solves == 0  # each solve was accurate with the diagonal as pivots
        start, end = (_atoms_per_mass(col, x) for x in (col.x_start, col.x))
        second = {a: end[a] / start[a] - 1 for a in col.atom_loss}
        for count in (col.atom_loss, second):
            assert max(np.abs(list(count.values()))) < 1e-4, (name, count)
        # carbon moves into other gases, so the columns of the gases themselves do change
        gases = {sp: x @ col.pressure for sp, x in zip(col.species, col.x.T)}
        assert np.ptp([gases['CO'], col.x_start[:, col.species.index('CO')] @ col.pressure]) > 0
        counts[name] = (col.atom_loss, second)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8.4, 4.2))
        for which, label, marker, size in ((1, 'output file', 's', 8), (0, 'code', 'o', 5)):
            largest = [max(map(abs, count[which].values())) for count in counts.values()]
            ax.semilogx(largest, range(len(largest)), marker, ms=size, label=label)
        ax.axvline(1e-4, color='0.55', ls='--', label='limit')
        ax.set(xlabel='Largest change of the atoms of an element')
        ax.set_yticks(range(len(counts)), LABELS.values())
        ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize='small')
        fig.tight_layout()
        return fig

    plot_of_run(figure, 'atoms_of_the_column')


def test_the_end_state_does_not_depend_on_the_length_of_the_steps(run, plot_of_run):
    """2 columns end within 1 % with free steps and with steps of at most 3e3 s."""
    pairs = []
    for names, label in (
        (('default_free', 'default_short'), '0.22 Myr'),
        (('early_lo', 'early_short'), '0.065 Myr'),
    ):
        free, short = run(*names)
        assert free.steady and short.steady
        assert free.steps < short.steps
        change = _largest_change(free, short)
        assert change.max() < 0.01, (free.species[change.argmax()], change.max())
        pairs.append((label, free, change))
    plot_of_run(_scatter_figure(pairs, 0.01), 'length_of_the_steps')
