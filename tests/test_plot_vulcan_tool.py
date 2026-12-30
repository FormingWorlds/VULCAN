"""Tests of `tools/plot_vulcan.py`, the script that plots a pickled output file."""

from __future__ import annotations

import pickle
import runpy
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pytest

import vulcan.config
from vulcan import Config

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

SCRIPT = Path(__file__).parents[1] / 'tools' / 'plot_vulcan.py'
PRESSURE = np.array([1e6, 1e4, 1e2])  # layer centres [dyn cm-2]
INTERFACES = np.array([0.0, 3e6, 7e6, 1.1e7])  # [cm]
HEIGHT = (INTERFACES[1:] + INTERFACES[:-1]) / 2  # layer centres [cm]
# mixing ratios of CH4 and H2 in the 3 layers, as in the output
X_END = np.array([[1e-3, 0.999], [1e-4, 0.9999], [1e-5, 0.99999]])
X_START = np.array([[2e-3, 0.998], [3e-3, 0.997], [4e-3, 0.996]])


@pytest.fixture(autouse=True)
def headless(monkeypatch):
    """Show no window and close every figure after the test."""
    monkeypatch.setattr(plt, 'show', lambda: None)
    yield
    plt.close('all')


@pytest.mark.parametrize(
    ('options', 'vertical', 'label'),
    [((), PRESSURE / 1e6, 'Pressure (bar)'), (('-h',), HEIGHT / 1e5, 'Height (km)')],
    ids=['pressure', 'height'],
)
def test_the_end_and_the_start_of_a_run_share_one_vertical_axis(
    tmp_path, monkeypatch, options, vertical, label
):
    """The solid line is the end and the dotted line the start, both at the layer centres.

    A climate model has halved the density since the start, and a condensate, which is no gas,
    has 1e5 times the density of the gas. Neither changes the mixing ratios of the start.
    """
    cfg = Config()
    cfg.plot_dir = str(tmp_path / 'output' / 'plot')  # no `/` at the end
    monkeypatch.setattr(vulcan.config, 'Config', lambda: cfg)
    start = np.array([[1e19], [1e17], [1e15]])  # gas density at the start [cm-3]
    output = {
        'variable': {
            'species': ['CH4', 'H2O_l_s', 'H2'],
            'ymix': np.insert(X_END, 1, 0.0, axis=1),
            'y_ini': np.insert(X_START, 1, 1e5, axis=1) * start,
        },
        'atm': {
            'pco': PRESSURE,
            'n_0': start[:, 0] / 2,
            'gas_indx': [0, 2],
            'r_p': {'H2O_l_s': 5e-3},
            'zco': INTERFACES,
            'zmco': HEIGHT,
        },
    }
    (tmp_path / 'run.pkl').write_bytes(pickle.dumps(output))
    arguments = [str(SCRIPT), str(tmp_path / 'run.pkl'), 'H2,CH4', 'mixing', *options]
    monkeypatch.setattr(sys, 'argv', arguments)

    runpy.run_path(str(SCRIPT), run_name='__main__')

    assert Path(cfg.plot_dir, 'mixing.png').stat().st_size > 0
    ax = plt.gca()
    lines = ax.get_lines()
    expected = [X_END[:, 1], X_START[:, 1], X_END[:, 0], X_START[:, 0]]
    np.testing.assert_allclose([line.get_xdata() for line in lines], expected, rtol=1e-12)
    np.testing.assert_allclose([line.get_ydata() for line in lines], [vertical] * 4, rtol=1e-12)
    assert [line.get_linestyle() for line in lines] == ['-', ':', '-', ':']
    assert [text.get_text() for text in ax.get_legend().get_texts()] == ['H$_2$', 'CH$_4$']
    assert (ax.get_xlabel(), ax.get_ylabel()) == ('Mixing ratio', label)
    assert (ax.get_xscale(), ax.get_yscale()) == ('log', 'linear' if options else 'log')
    assert ax.get_ylim() == pytest.approx((vertical[0], vertical[-1]))
    assert ax.get_xlim()[0] < X_END.min() and X_END.max() < ax.get_xlim()[1]


@pytest.mark.parametrize(
    ('metadata', 'name', 'flag', 'condense'),
    [
        ('r_p', 'run', False, True),
        ('rho_p', None, False, True),
        ('sat_mix', None, False, True),
        (None, 'run', False, False),
        (None, 'run.nc', True, True),
        (None, 'run.pkl', True, True),
        (None, 'another', True, None),
        (None, None, False, None),
    ],
)
def test_initial_sum_and_limits_follow_the_run(
    tmp_path, monkeypatch, metadata, name, flag, condense
):
    """Use particle data or the settings of the named run to recover the initial sum."""
    cfg = Config()
    cfg.output_dir = cfg.plot_dir = str(tmp_path)
    if name:
        cfg.out_name = name
        cfg.use_condense = flag
        cfg.write_file()
    cfg.use_condense = not flag
    monkeypatch.setattr(vulcan.config, 'Config', lambda: cfg)
    data = {
        'variable': {
            'species': ['H2', 'CO', 'H2O_l_s', 'NH3'],
            'y_ini': np.array(
                [[0.6, 0.15, 0.25, 1e-20], [0.75, 1e-23, 0.25, 0], [0.2, 0.05, 0.75, 0]]
            ),
            'ymix': np.array([[0.9, 0.1, 2.0, 1e-20], [1.0, 0.0, 3.0, 0], [0.9, 0.1, 2.0, 0]]),
        },
        'atm': {'pco': PRESSURE, 'gas_indx': [0, 1, 3], 'r_p': {}, 'rho_p': {}, 'sat_mix': {}},
    }
    if metadata:
        data['atm'][metadata]['H2O_l_s'] = 1.0
    source = tmp_path / 'run.pkl'
    source.write_bytes(pickle.dumps(data))
    monkeypatch.setattr(sys, 'argv', [str(SCRIPT), str(source), 'CO,H2O_l_s,NH3', 'cloud'])
    if condense is None:
        with pytest.raises(ValueError, match='vulcan_cfg.txt'):
            runpy.run_path(str(SCRIPT), run_name='__main__')
        return
    runpy.run_path(str(SCRIPT), run_name='__main__')
    ax = plt.gca()
    assert ax.lines[1].get_xdata()[0] == pytest.approx(0.2 if condense else 0.15)
    assert ax.lines[3].get_xdata()[-1] == pytest.approx(3.0 if condense else 0.75)
    low, high = ax.get_xlim()
    assert 1e-25 < low < 1e-23
    assert high > 3.0


@pytest.mark.parametrize(
    ('start', 'end', 'left'),
    [(0.0, 1e-3, 1e-14), (1e-13, 1e-3, 1e-17), (1e-3, 1e-13, 1e-17)],
    ids=['small tail', 'initial trace gas', 'final trace gas'],
)
def test_mixing_ratio_limits_follow_profile_peaks(tmp_path, monkeypatch, start, end, left):
    """Show trace peaks and abundant hydrogen even when methane falls to 1e-49."""
    cfg = Config()
    cfg.plot_dir = str(tmp_path)
    monkeypatch.setattr(vulcan.config, 'Config', lambda: cfg)
    initial = np.full(len(PRESSURE), start)
    final = np.array([1e-49, end, 0.0])
    data = {
        'variable': {
            'species': ['CH4', 'H2', 'He'],
            'y_ini': np.column_stack((initial, [0.9] * 3, 0.1 - initial)),
            'ymix': np.column_stack((final, [0.9] * 3, 0.1 - final)),
        },
        'atm': {'pco': PRESSURE, 'gas_indx': [0, 1, 2]},
    }
    source = tmp_path / 'gas.pkl'
    source.write_bytes(pickle.dumps(data))
    monkeypatch.setattr(sys, 'argv', [str(SCRIPT), str(source), 'CH4,H2', 'gas'])

    runpy.run_path(str(SCRIPT), run_name='__main__')

    low, high = plt.gca().get_xlim()
    assert low == pytest.approx(left, rel=1e-12, abs=0)
    assert low < end < 0.9 < high
    if start:
        assert low < start < high
    np.testing.assert_array_equal(plt.gca().lines[0].get_xdata(), final)


@pytest.mark.parametrize('ratio', [0.0, 0.1])
def test_gas_profiles_without_settings(tmp_path, monkeypatch, ratio):
    """A gas column needs no settings file, but the log axis needs a positive value."""
    cfg = Config()
    cfg.plot_dir = str(tmp_path)
    monkeypatch.setattr(vulcan.config, 'Config', lambda: cfg)
    values = np.tile([ratio, 1 - ratio], (3, 1))
    data = {
        'variable': {'species': ['CH4', 'H2'], 'y_ini': values, 'ymix': values},
        'atm': {'pco': PRESSURE, 'gas_indx': [0, 1]},
    }
    source = tmp_path / 'gas.pkl'
    source.write_bytes(pickle.dumps(data))
    monkeypatch.setattr(sys, 'argv', [str(SCRIPT), str(source), 'CH4', 'gas'])
    if ratio == 0:
        with pytest.raises(ValueError, match='positive'):
            runpy.run_path(str(SCRIPT), run_name='__main__')
    else:
        runpy.run_path(str(SCRIPT), run_name='__main__')
        np.testing.assert_allclose(plt.gca().lines[1].get_xdata(), ratio)


def test_gas_column_with_roundoff_needs_no_settings(tmp_path, monkeypatch):
    """The same eight gas densities can sum to different values in different orders."""
    cfg = Config()
    cfg.plot_dir = str(tmp_path)
    monkeypatch.setattr(vulcan.config, 'Config', lambda: cfg)
    species = ['H2', 'CH4', 'H2O', 'CO', 'CO2', 'N2', 'NH3', 'H']
    densities = np.tile([1e16] + [1.0] * 7, (len(PRESSURE), 1))  # cm-3
    indices = list(range(len(species)))
    gas = densities[:, indices].sum(axis=1, keepdims=True)
    assert not np.array_equal(gas, densities.sum(axis=1, keepdims=True))
    data = {
        'variable': {'species': species, 'y_ini': densities, 'ymix': densities / gas},
        'atm': {'pco': PRESSURE, 'gas_indx': indices},
    }
    source = tmp_path / 'gas.pkl'
    source.write_bytes(pickle.dumps(data))
    monkeypatch.setattr(sys, 'argv', [str(SCRIPT), str(source), 'CH4', 'gas'])

    runpy.run_path(str(SCRIPT), run_name='__main__')

    np.testing.assert_allclose(plt.gca().lines[1].get_xdata(), 1e-16, rtol=1e-14, atol=0)
