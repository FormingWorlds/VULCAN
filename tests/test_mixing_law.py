"""Mixing on a pressure grid: columns of H2, H and He against exact answers and another code.

A layer between 2 fixed pressures holds a fixed mass of gas. So the fluxes through its faces must
carry no net mass, apart from the mass that leaves the column at the top.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.optimize import brentq

import vulcan
from vulcan.paths import VULCAN_DIR
from vulcan.phy_const import Navo

pytestmark = [pytest.mark.integration, pytest.mark.timeout(300)]

HERE = Path(__file__).parent
RUNS = {  # name: column of `small_column.py` and its options
    **{f'layers_{nz}': f'split_at_the_top:nz={nz}' for nz in (20, 40, 80, 160)},
    'steps_1e5': 'split_at_the_top:dt_max=1e5:runtime=5e8:count_max=10000',
    'steps_1e4': 'split_at_the_top:dt_max=1e4:runtime=2.6e8:count_max=100000',
    'photochem_eddy': 'photochem',
    'photochem_molecular': 'photochem:use_moldiff=True',
    'loss': 'loss_at_the_top',
    'strong_loss': 'strong_loss',
    'uneven': 'uneven_helium',
    'condensing': 'condensing:count_max=5000',
    'joining': 'joining',
    # steps of up to 60 mixing times: in longer ones the round-off of the rates adds up
    'end_split': 'split_at_the_top:dt_max=1e10:runtime=2e11',
    'end_molecular': 'photochem:use_moldiff=True:dt_max=1e10:runtime=1e11',
    'end_uneven': 'uneven_helium:dt_max=1e10:runtime=2e11',
    'from_below': 'hydrogen_from_below:dt_max=1e10:runtime=1e11',
    'from_below_1e8': 'hydrogen_from_below:dt_max=1e8:runtime=1e10',
    'free_below': 'helium_from_below:dt_max=1e10:runtime=1e12',
    'free_below_1e9': 'helium_from_below:dt_max=1e9:runtime=1e12:count_max=5000',
    'supply_10': 'split_in_the_held_layer:dt_max=10.0:runtime=3e3',
    'supply_1000': 'split_in_the_held_layer:dt_max=1e3:runtime=1e5',
    'held_water': 'held_water',
    'held_water_1e6': 'held_water:dt_max=1e6:runtime=3e8',
    'held_below_trap': 'held_water_below_the_trap:dt_max=1e7',
    'free_above_trap': 'held_water_below_the_trap',
    'held_and_fixed': 'held_water_with_a_fixed_bottom:dt_max=1e9',
    'held_splits': 'held_water_that_splits:dt_max=1e10',
    'held_splits_1e5': 'held_water_that_splits:dt_max=1e5:runtime=2e8',
    'deposit': 'deposited_helium',
}
WONG = {'H2': '#0072B2', 'H': '#D55E00', 'He': '#009E73'}


@pytest.fixture(scope='module')
def run(tmp_path_factory):
    """Function `run(name)` with the end state of a run of `RUNS`; each one runs once."""
    folder = tmp_path_factory.mktemp('small_columns')
    skip = shutil.ignore_patterns('chem_funs.py', '__pycache__')
    package = folder / 'package'
    shutil.copytree(Path(vulcan.__file__).parent, package / 'src' / 'vulcan', ignore=skip)
    for data in ('thermo', 'atm'):
        (package / data).symlink_to(Path(VULCAN_DIR) / data)
    env = {'PYTHONPATH': str(package / 'src'), 'OMP_NUM_THREADS': '1'}

    def result(name):
        file = folder / f'{name}.npz'
        if not file.exists():
            done = subprocess.run(
                [sys.executable, HERE / 'small_column.py', folder, f'{name}:{RUNS[name]}'],
                env=os.environ | env,
                capture_output=True,
                text=True,
            )
            assert done.returncode == 0, f'{name}: {done.stderr[-2000:]}'
        col = SimpleNamespace(**np.load(file))
        col.species = list(col.species)
        col.mean_mass = col.x @ col.mass  # g/mol
        return col

    return result


def _gas(col, sp, values=None):
    """Column of the array `values` (the mixing ratios) that belongs to a gas."""
    return (col.x if values is None else values)[:, col.species.index(sp)]


def _law_of_the_mean_mass(col):
    """Mean molar mass [g/mol] that brings the split H2 down, and the one of mixed mole fractions.

    F molecules of H2 per cm2 and s split in the top layer. Between the 2 reacting layers the mass
    fractions carry F down when mean mass(p) = mean mass(p0) - F (k T)^2 / (K g) (1/p - 1/p0). If
    the mole fractions mix and each layer is set back to its density, the square of the mean mass
    is linear in 1/p; that profile has the same slope at p0, the layer in the middle.
    """
    middle = col.pressure.size // 2
    split = col.split[-1] * _gas(col, 'H2', col.y)[-1] * col.heights[-1]  # cm-2 s-1
    fall = split * Navo * col.kt**2 / (col.kzz[0] * col.g)  # g/mol times dyn cm-2
    fall = fall * (1 / col.pressure - 1 / col.pressure[middle])
    start = col.mean_mass[middle]
    return start - fall, np.sqrt(np.maximum(start**2 - 2 * start * fall, 0))


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_mixing_brings_the_split_hydrogen_down_by_the_exact_law(run, plot_of_run):
    """H2 splits at the top and forms at the bottom; between them the mean mass is linear in 1/p.

    Reference: zero net mass flux through a pressure surface with the eddy flux
    -K rho d(n_i / rho)/dz, in closed form for an isothermal column with constant K and gravity.
    The limit is 0.5 % with 40 layers. With twice the layers the error falls by a factor of 3 or
    more.
    """
    columns = {nz: run(f'layers_{nz}') for nz in (20, 40, 80, 160)}
    between, error = slice(1, -1), {}
    for nz, col in columns.items():
        law, _ = _law_of_the_mean_mass(col)
        error[nz] = np.abs(col.mean_mass / law - 1)[between].max()
        helium = _gas(col, 'He') / col.mean_mass
        assert np.ptp(helium) < 1e-10 * helium.max()  # nothing moves He, so it is mixed
    assert error[40] < 5e-3
    assert all(error[nz] / error[2 * nz] >= 3 for nz in (20, 40, 80)), error
    col = columns[40]
    law, wrong = _law_of_the_mean_mass(col)
    assert np.abs(wrong / law - 1)[between].max() > 0.05

    def figure():
        import matplotlib.pyplot as plt

        fig, (ax, side) = plt.subplots(
            1, 2, figsize=(8.4, 4.4), sharey=True, width_ratios=(1.6, 1), layout='constrained'
        )
        bar = col.pressure / 1e6
        ax.semilogy(law[between][::2], bar[between][::2], label='exact')
        ax.semilogy(wrong[between][::2], bar[between][::2], '--', label='mixing by number')
        ax.semilogy(col.mean_mass[::2], bar[::2], 'o', ms=4, label='VULCAN')
        ax.set(xlabel='Mean molar mass [g/mol]', ylabel='Pressure [bar]')
        ax.set_ylim(bar.max(), bar.min())
        for nz, marker in ((40, 'o'), (80, 's'), (160, '^')):
            other = columns[nz]
            off = 100 * np.abs(other.mean_mass / _law_of_the_mean_mass(other)[0] - 1)
            some = slice(1, -1, nz // 10)
            side.loglog(off[some], other.pressure[some] / 1e6, marker, ms=4, label=f'{nz}')
        side.axvline(0.5, color='0.55', ls='--')
        side.set(xlabel='Difference [%]', xlim=(1e-4, 2), xticks=(1e-3, 1e-1))
        for panel in (ax, side):
            panel.minorticks_off()
        side.legend(title='layers', fontsize='small', loc='lower left', bbox_to_anchor=(0, 1))
        ax.legend(fontsize='small', loc='lower left', bbox_to_anchor=(0, 1), ncols=2)
        return fig

    plot_of_run(figure, 'mixing_split_at_the_top')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_end_state_does_not_depend_on_the_longest_step(run, validation_plot):
    """Free steps and steps of at most 1e5 s and 1e4 s end in the same state, within 1e-6.

    Reference: the end state is a zero of the rates, and the rates do not contain the step.
    """
    free, *limited = (run(name) for name in ('layers_40', 'steps_1e5', 'steps_1e4'))
    for col in limited:
        assert np.abs(col.x / free.x - 1).max() < 1e-6
    assert free.steps < limited[0].steps < limited[1].steps

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8.4, 4.4), layout='constrained')
        labels = ('free steps', r'at most 10$^5$ s', r'at most 10$^4$ s')
        styles = (('-', 1, 0), ('o', 6, 0), ('s', 6, 3))
        for sp in ('H2', 'H'):
            for col, label, (style, every, first) in zip((free, *limited), labels, styles):
                ax.loglog(
                    _gas(col, sp)[first::every],
                    col.pressure[first::every] / 1e6,
                    style,
                    ms=4,
                    color=WONG[sp],
                    label=f'{sp}, {label}',
                )
        ax.set(xlabel='Mixing ratio', ylabel='Pressure [bar]')
        ax.set_ylim(free.pressure.max() / 1e6, free.pressure.min() / 1e6)
        fig.legend(loc='outside right upper', fontsize='small')
        return fig

    validation_plot(figure, 'mixing_longest_step')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_a_hot_column_agrees_with_the_code_photochem(run, validation_plot):
    """H2, H and He at 2000 K agree with Photochem 0.9.3 within 0.5 %, with each kind of mixing.

    Reference: Wogan et al. (2023), https://doi.org/10.3847/PSJ/aced83, a code that solves for
    densities at fixed heights. `validation/data/photochem_h2_h_he.md` gives the input. Both codes
    use the same heights, density profile, mixing and rate constants.
    """
    results = {}
    for kind in ('eddy', 'molecular'):
        col = run(f'photochem_{kind}')
        file = HERE / f'validation/data/photochem_h2_h_he_{kind}.csv'
        table = np.genfromtxt(file, delimiter=',', names=True)
        other = {sp: table[f'n_{sp}'] / table['n_total_cm3'] for sp in WONG}
        for sp, x in other.items():
            assert np.abs(_gas(col, sp) / x - 1).max() < 5e-3, (kind, sp)
        results[kind] = col, table['pressure_ideal_dyn_cm2'] / 1e6, other
    # molecular diffusion matters: without it He is off by far more than the limit
    he = [_gas(results[kind][0], 'He')[-1] for kind in results]
    assert abs(he[1] / he[0] - 1) > 0.2

    def figure():
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.4), sharey=True, layout='constrained')
        for ax, (kind, (col, bar, other)) in zip(axes, results.items()):
            for sp, x in other.items():
                label = {'label': f'{sp}, VULCAN'}, {'label': f'{sp}, Photochem'}
                ax.loglog(_gas(col, sp)[::9], bar[::9], color=WONG[sp], **label[0])
                ax.loglog(x[::18], bar[::18], 'o', ms=4, color=WONG[sp], **label[1])
            ax.set(xlabel='Mixing ratio')
            ax.set(xlim=(0.03, 1.5), xticks=(0.1, 1))
            ax.minorticks_off()
        axes[0].set_title('eddy mixing')
        axes[1].set_title('eddy and molecular mixing')
        axes[0].set_ylabel('Pressure [bar]')
        axes[0].set_ylim(bar.max(), bar.min())
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc='outside lower center', ncols=3, fontsize='small')
        return fig

    validation_plot(figure, 'mixing_photochem')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_a_loss_at_the_top_enriches_the_gas_that_stays(run, validation_plot):
    """H escapes and the bottom is held: the mass fraction of He grows upward by the exact law.

    Reference: the lost mass M per cm2 and s flows up through each pressure surface, and the eddies
    carry back what it brings of a gas that does not leave: w(z) = w(0) exp(M / K * integral of
    dz / rho). The limit is 5e-4.
    """
    col = run('loss')
    fraction = col.y * col.mass / (col.y @ col.mass)[:, None]
    density = col.y @ col.mass / Navo  # g cm-3
    lost = -col.top_flux @ col.mass / Navo  # g cm-2 s-1
    depth = np.r_[0, np.cumsum(col.dzi / (density[1:] + density[:-1]) * 2)]  # cm4 g-1
    helium = _gas(col, 'He', fraction)
    law = helium[0] * np.exp(lost / col.kzz[0] * depth)
    np.testing.assert_allclose(helium, law, rtol=5e-4)
    assert law[-1] / law[0] > 1.02  # without the flow of the lost mass He stays uniform

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8.4, 4.2), layout='constrained')
        bar = col.pressure / 1e6
        ax.semilogy(law, bar, label='exact')
        ax.semilogy(helium[::2], bar[::2], 'o', ms=4, label='VULCAN')
        ax.axvline(law[0], color='0.55', ls=':', label='without the flow')
        ax.set(xlabel='Mass fraction of He', ylabel='Pressure [bar]')
        ax.set_xticks((0.265, 0.27, 0.275, 0.28))
        ax.set_ylim(bar.max(), bar.min())
        fig.legend(loc='outside right upper', fontsize='small')
        return fig

    validation_plot(figure, 'mixing_loss_at_the_top')


@pytest.mark.physics_invariant
def test_a_strong_loss_leaves_no_gas_negative(run):
    """1 ppm of He in 1 layer rises with the gas and stays positive in every layer.

    The mean composition of 2 layers holds at their face while the flow is at most twice as fast as
    the mixing, M dz / (K rho) < 2. Here this ratio is 22 below the top layer. There the mean gives
    layers without any He next to a layer of pure He.
    """
    col = run('strong_loss')
    density = col.y @ col.mass / Navo
    lost = -col.top_flux @ col.mass / Navo
    ratio = lost * col.dzi / (col.kzz * 0.5 * (density[1:] + density[:-1]))
    assert ratio[-1] > 20 and ratio[0] < 0.01
    helium = _gas(col, 'He')
    assert col.negative == 0 and helium.min() > 1e-10
    assert np.all(np.diff(helium) > 0) and helium[-1] < 1e-3


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_a_closed_column_keeps_its_hydrogen_and_helium(run, validation_plot):
    """From an uneven start the H and He above 1 cm2 change by less than 1e-5.

    Reference: conservation of the elements. Each layer weighs (difference of pressure) / g, which
    does not use the heights of the solver.
    """
    col = run('uneven')
    atoms = {
        'H': 2 * np.equal(col.species, 'H2') + np.equal(col.species, 'H'),
        'He': np.equal(col.species, 'He').astype(int),
    }
    weight = -np.diff(col.edges) / col.g  # g cm-2
    totals = []
    for y in (col.y_start, col.y):
        per_gram = y / (y @ col.mass)[:, None]
        totals.append({el: weight @ per_gram @ n for el, n in atoms.items()})
    change = {el: totals[1][el] / totals[0][el] - 1 for el in atoms}
    assert all(abs(value) < 1e-5 for value in change.values()), change
    start = _gas(col, 'He', col.y_start) / col.y_start.sum(axis=1)
    moved = _gas(col, 'He') / start
    assert moved.min() < 0.6 and moved.max() > 1.5  # the column did mix

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8.4, 4.2), layout='constrained')
        bar = col.pressure / 1e6
        ax.loglog(start, bar, '--', label='start')
        ax.loglog(_gas(col, 'He'), bar, label='end')
        ax.set(xlabel='Mixing ratio of He', ylabel='Pressure [bar]')
        ax.set_ylim(bar.max(), bar.min())
        fig.legend(loc='outside right upper', fontsize='small')
        return fig

    validation_plot(figure, 'mixing_uneven_start')


@pytest.mark.physics_invariant
@pytest.mark.parametrize('name', ['end_split', 'end_molecular', 'loss', 'end_uneven'])
def test_no_layer_is_set_back_at_the_end_state(run, name):
    """The step itself keeps the density of each layer, so the scaling after it changes nothing.

    During the run the density changes while H2 splits, because the layer then grows.
    """
    scaled = run(name).scaled
    assert scaled[-1] < 1e-10
    assert scaled.max() > 1e-4


@pytest.mark.physics_invariant
def test_a_layer_in_which_hydrogen_joins_shrinks_at_its_pressure(run):
    """2 H -> H2 at a fixed pressure follows dx/dt = -r x^2 (2 - x) for the mixing ratio x of H.

    The layer loses volume, so H meets H more often than in a fixed volume, where
    x = 2 / (2 + 2 r t). With r t = 1 the 2 answers are 17 % apart.
    """
    col = run('joining')
    passed = 1e-3 * col.time  # r t

    def rest(x):
        """Integral of dx / (x^2 (2 - x)) from 1 to x, plus r t."""
        return 0.5 * (1 - 1 / x) + 0.25 * np.log(x / (2 - x)) + passed

    left = brentq(rest, 1e-3, 1.0)
    np.testing.assert_allclose(_gas(col, 'H'), left, rtol=1e-3)
    assert 1 / (1 + passed) / left > 1.15


@pytest.mark.physics_invariant
def test_vapour_and_ice_mix_like_one_gas(run):
    """Water forms ice high up. The sum of vapour and ice is a uniform share of the mass.

    The step replaces the mass of the gas that condenses by the gas of the layer, so the scaling
    after the step changes nothing.
    """
    col = run('condensing')
    ice, water = _gas(col, 'H2O_l_s', col.y), _gas(col, 'H2O', col.y)
    assert ice[-1] > 0.1 * water[-1] and ice[0] < 1e-6 * water[0]
    share = (ice + water) / (col.y @ col.mass)
    np.testing.assert_allclose(share, share[0], rtol=1e-9)
    assert col.scaled[-1] < 1e-10


@pytest.mark.physics_invariant
def test_a_fixed_ratio_at_the_bottom_holds_for_every_length_of_the_steps(run):
    """With 1 fixed gas the lowest layer is a reservoir: its ratio and the column are exact.

    H leaves at the top and H2 comes from below. Then H2 splits in the fixed layer, which makes
    more molecules of it, so that the other gas has to go. If the step set the density of H2 and
    not its ratio, the ratio would end at 0.243 instead of 0.4 with steps of 1e3 s.
    """
    long, short = run('from_below'), run('from_below_1e8')
    np.testing.assert_allclose(long.x, short.x, rtol=1e-6)
    assert _gas(long, 'H', long.x)[-1] > 5 * _gas(long, 'H', long.x)[0]
    split = [(run(f'supply_{dt}'), 0.4) for dt in (10, 1000)]
    for col, ratio in ((long, 0.8), (short, 0.8), *split):
        np.testing.assert_allclose(_gas(col, 'H2', col.bottom), ratio, rtol=1e-9)
        assert np.abs(col.missing).max() < 1e-7
    assert short.scaled[-1] < 1e-10


@pytest.mark.physics_invariant
def test_the_free_gases_of_the_lowest_layer_come_through_the_bottom(run):
    """H leaves at the top, and only the ratio of He is fixed, so H2 and H replace the loss.

    They flow through the bottom within the step. If only the scaling after the step replaced
    them, it would add 11 % of the layer in each step of 1e10 s and the end would depend on it.
    """
    long, short = run('free_below'), run('free_below_1e9')
    np.testing.assert_allclose(long.x, short.x, rtol=1e-4)
    for col in (long, short):
        np.testing.assert_allclose(_gas(col, 'He', col.bottom), 0.15, rtol=1e-9)
        assert np.abs(col.missing).max() < 1e-7
        assert col.scaled[-1] < 1e-10


@pytest.mark.physics_invariant
@pytest.mark.parametrize('name', ['held_water', 'held_below_trap', 'held_and_fixed'])
def test_the_other_gases_close_the_layers_with_held_water(run, name):
    """Water of `fix_species` stays, so the other gases balance each other and nothing is scaled.

    No gas crosses the ends of the first 2 columns, so the mass of H2 and H over that of He ends
    with 1 value in every layer. In the third one H2 splits, and water is also fixed at the
    bottom and leaves at the top: its ratio holds after every step, and no atom is counted twice.
    """
    col = run(name)
    water, hydrogen = _gas(col, 'H2O'), _gas(col, 'H2') + _gas(col, 'H') / 2
    dry = _gas(col, 'He') / hydrogen
    assert water[0] / water.min() > 1.005
    assert np.ptp(dry) < 1e-6 * dry[0]
    assert col.scaled[-1] < 1e-10 and np.abs(col.missing[-1]).max() < 1e-10
    if name == 'held_below_trap':  # the water above mixes with the held layer below it
        for other in (col, run('free_above_trap')):
            share = _gas(other, 'H2O', other.y) * 18 / (other.y[:, :-1] @ other.mass[:-1])
            np.testing.assert_allclose(share[24:], share[23], rtol=1e-3)
            assert other.steps < 200
    if name == 'held_and_fixed':
        np.testing.assert_allclose(_gas(col, 'H2O', col.bottom), 0.3, rtol=1e-9)
        assert _gas(col, 'H')[0] > 1e-3
    if name == 'held_water':
        helium = _gas(run('held_water_1e6'), 'He')
        np.testing.assert_allclose(_gas(col, 'He'), helium, rtol=1e-5)


@pytest.mark.physics_invariant
def test_held_water_that_splits_adds_no_mass_to_its_layer(run):
    """What the water gives to the other gases leaves the layer within the step, at any length.

    If the scaling after the step took it out, the top would end with 0.284 of water instead of
    the 0.3 that it holds, and the end would depend on the length of the steps.
    """
    long, short = run('held_splits'), run('held_splits_1e5')
    np.testing.assert_allclose(long.x, short.x, rtol=1e-3, atol=1e-10)
    assert _gas(long, 'OH')[-1] > 1e-6
    for col in (long, short):
        np.testing.assert_allclose(_gas(col, 'H2O'), 0.3, rtol=1e-5)
        assert np.abs(col.missing).max() < 1e-7
        assert col.scaled[-1] < 1e-10


@pytest.mark.physics_invariant
def test_a_main_gas_that_goes_to_the_ground_decays_exactly(run):
    """He goes to the ground with the speed v: He / H2 in the lowest layer falls as exp(-v t / dz).

    The gas that replaces it has the mixture of the layer, so it does not change this ratio.
    """
    col = run('deposit')
    passed = col.time / col.heights[0]  # with v = 1 cm s-1
    ratio = (_gas(col, 'He') / _gas(col, 'H2'))[0]
    assert ratio == pytest.approx(0.15 / 0.85 * np.exp(-passed), rel=2e-3)
    assert passed > 1.4 and np.abs(col.missing).max() < 1e-12
