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
HEIGHT = np.array([1e6, 5e6, 9e6])  # layer centres [cm]
X_END, X_START = np.array([[1e-3, 1e-4, 1e-5], [2e-3, 2e-3, 2e-3]])  # mixing ratios of CH4


@pytest.fixture(autouse=True)
def headless(monkeypatch):
    """Draw without a window and close every figure after the test."""
    plt.switch_backend('agg')
    monkeypatch.setattr(plt, 'show', lambda: None)
    yield
    plt.close('all')


@pytest.fixture
def axes(tmp_path, monkeypatch):
    """Run the script on an output with 3 layers of CH4 and return the axes that it draws."""

    class Local(Config):
        def __init__(self):
            super().__init__()
            self.plot_dir = f'{tmp_path}/'

    total = np.array([1e19, 1e17, 1e15])  # [cm-3]
    output = {
        'variable': {
            'species': ['CH4'],
            'ymix': X_END[:, None],
            'y_ini': (X_START * total)[:, None],
        },
        'atm': {
            'pco': PRESSURE,
            'n_0': total,
            'zco': np.array([0.0, 3e6, 7e6, 1.1e7]),
            'zmco': HEIGHT,
        },
    }
    (tmp_path / 'run.pkl').write_bytes(pickle.dumps(output))
    monkeypatch.setattr(vulcan.config, 'Config', Local)

    def draw(*options):
        arguments = [str(SCRIPT), str(tmp_path / 'run.pkl'), 'CH4', 'plot', *options]
        monkeypatch.setattr(sys, 'argv', arguments)
        runpy.run_path(str(SCRIPT), run_name='__main__')
        assert (tmp_path / 'plot.png').stat().st_size > 0
        return plt.gca()

    return draw


@pytest.mark.parametrize(
    ('options', 'vertical', 'label'),
    [((), PRESSURE / 1e6, 'Pressure (bar)'), (('-h',), HEIGHT / 1e5, 'Height (km)')],
    ids=['pressure', 'height'],
)
def test_the_end_and_the_start_of_a_run_share_one_vertical_axis(axes, options, vertical, label):
    """The solid line is the end and the dotted line the start, both at the layer centres."""
    ax = axes(*options)
    end, start = ax.get_lines()
    np.testing.assert_allclose(end.get_xdata(), X_END, rtol=1e-12)
    np.testing.assert_allclose(start.get_xdata(), X_START, rtol=1e-12)
    for line in (end, start):
        np.testing.assert_allclose(line.get_ydata(), vertical, rtol=1e-12)
    assert (end.get_linestyle(), start.get_linestyle()) == ('-', ':')
    assert (ax.get_xlabel(), ax.get_ylabel()) == ('Mixing ratio', label)
    assert ax.get_ylim() == pytest.approx((vertical[0], vertical[-1]))
