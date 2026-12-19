"""Stored long runs of molecular diffusion: the element columns of a chemistry replay and of
coupled PROTEUS runs, read from tests/validation/data with their provenance."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pytest

pytestmark = [pytest.mark.unit, pytest.mark.timeout(60)]

DATA = Path(__file__).resolve().parent / 'validation' / 'data'
TIP_OP = 'f469111f05c16c5b'
OWN_OP = '4e4909c273251ea5'


def _replay():
    """Return {case: (t [s], dH, dC, dO [%])} of the stored replay."""
    out = {}
    with (DATA / 'vulcan_moldiff_replay.csv').open() as fh:
        for row in csv.DictReader(fh):
            out.setdefault(row['case'], []).append(
                [float(row[k]) for k in ('t_s', 'dH_pct', 'dC_pct', 'dO_pct')]
            )
    return {k: np.array(v) for k, v in out.items()}


def _coupled():
    """Return the 20 stored coupled runs as dicts."""
    with (DATA / 'vulcan_moldiff_coupled.csv').open() as fh:
        return list(csv.DictReader(fh))


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_replay_keeps_the_element_columns_until_1e16_s(validation_plot):
    """With the gravity of each layer at the boundary rows the H, C and O columns stay within
    0.01 % up to 4.4e15 s; rows with their own gravity change them by more than 4 % by
    1.2e15 s. Past 1e16 s the boundary-gravity run still changes H by up to 3.1 %, 9 times
    the 0.34 % of the run without molecular diffusion: a remainder of unknown cause."""
    prov = json.loads((DATA / 'vulcan_moldiff_long_runs_provenance.json').read_text())
    assert TIP_OP in prov['vulcan_moldiff_replay']['cases']['fix']
    run = _replay()
    assert sorted(run) == ['base', 'fix', 'off']
    fix, off, base = run['fix'], run['off'], run['base']
    early = fix[:, 0] <= 4.4e15
    assert np.abs(fix[early, 1:]).max() < 0.01
    assert np.abs(base[base[:, 0] <= 1.2e15, 1:3]).max() > 4.0
    assert np.abs(base[-1, 1:3]).min() > 25.0
    late_fix = np.abs(fix[fix[:, 0] > 1e16, 1]).max()
    late_off = np.abs(off[off[:, 0] > 1e16, 1]).max()
    assert late_fix == pytest.approx(3.08, abs=0.01)
    assert late_off == pytest.approx(0.338, abs=0.001)
    assert late_fix > 5 * late_off

    def figure():
        """Plot the change of the H column against time for the 3 cases."""
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        floor = 1e-6  # values below it are drawn on it
        names = {
            'fix': 'boundary rows with the gravity of each layer',
            'base': 'boundary rows with their own gravity',
            'off': 'molecular diffusion off',
        }
        for key, style in (('base', '-'), ('fix', '--'), ('off', ':')):
            t, dh = run[key][:, 0], np.abs(run[key][:, 1])
            ax.loglog(t, np.maximum(dh, floor), style, lw=1.5, label=names[key])
        ax.minorticks_off()
        ax.axvline(4.4e15, color='0.55', ls='--', lw=1)
        ax.set(
            xlabel='Model time [s]',
            ylabel='|change of the H column| [%]',
            ylim=(floor / 2, 1e4),
            xlim=(1e10, 3e19),
        )
        ax.legend(loc='upper left', fontsize='small')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'molecular_diffusion_long_replay')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_coupled_runs_keep_the_atom_ratios_with_the_step_limit(validation_plot):
    """In 20 coupled runs (2 operators, step limit on and off, 5 starts each) the operator with
    the gravity of each layer keeps H/O and C/O within 1e-7 with the PROTEUS step limit, where
    rows with their own gravity change them by 1.3e-4 to 1.5e-4; both reach the same CO
    maximum to 1e-4. Without the limit the own-gravity runs change H/O by up to 78 %, the
    boundary-gravity runs by up to 9.1 %."""
    rows = _coupled()
    assert len(rows) == 20
    group = {}
    for r in rows:
        group.setdefault((r['operator'], r['step_limit']), []).append(r)
    assert {k: len(v) for k, v in group.items()} == dict.fromkeys(group, 5) and len(group) == 4
    assert {r['op_sha256_prefix'] for r in group[('boundary_gravity', 'on')]} == {TIP_OP}
    assert {r['op_sha256_prefix'] for r in group[('own_gravity', 'on')]} == {OWN_OP}
    ratio = {
        k: np.array([[float(r['dHO_rel']), float(r['dCO_rel'])] for r in v])
        for k, v in group.items()
    }
    co = {k: np.array([float(r['co_max_vmr']) for r in v]) for k, v in group.items()}
    assert np.abs(ratio[('boundary_gravity', 'on')]).max() < 1e-7
    assert 1e-4 < np.abs(ratio[('own_gravity', 'on')]).min()
    assert (
        abs(co[('boundary_gravity', 'on')].mean() / co[('own_gravity', 'on')].mean() - 1) < 1e-4
    )
    assert np.abs(ratio[('own_gravity', 'off')][:, 0]).max() == pytest.approx(0.784, abs=0.001)
    assert np.abs(ratio[('boundary_gravity', 'off')][:, 0]).max() == pytest.approx(
        0.0907, abs=0.0005
    )
    assert all(r['termination'] == 'converged to steady state' for r in rows)

    def figure():
        """Plot |change of H/O| of each run against its model time."""
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        floor = 1e-10  # values below it are drawn on it
        styles = {
            ('boundary_gravity', 'on'): ('o', 'gravity of each layer, step limit'),
            ('own_gravity', 'on'): ('s', 'own gravity, step limit'),
            ('boundary_gravity', 'off'): ('^', 'gravity of each layer, no limit'),
            ('own_gravity', 'off'): ('x', 'own gravity, no limit'),
        }
        for key, (marker, label) in styles.items():
            t = np.array([float(r['model_time_s']) for r in group[key]])
            ax.loglog(
                t, np.maximum(np.abs(ratio[key][:, 0]), floor), marker, mfc='none', label=label
            )
        ax.set(
            xlabel='Model time at the end of the run [s]',
            ylabel='|change of H/O|',
            ylim=(floor / 3, 3.0),
        )
        ax.minorticks_off()
        ax.legend(loc='lower right', fontsize='small')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'molecular_diffusion_coupled_runs')
