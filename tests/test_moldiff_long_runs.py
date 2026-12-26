"""Stored long runs of molecular diffusion: pressure weights in a replay and atom ratios
of coupled PROTEUS runs, read from tests/validation/data. These tests run no VULCAN code; they
check that the stored files are intact and hold the numbers on the Validation page."""

from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pytest

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

DATA = Path(__file__).resolve().parent / 'validation' / 'data'
META = 'vulcan_moldiff_long_runs_provenance.json'
OPS = {'boundary_gravity': 'f469111f05c16c5b', 'own_gravity': '4e4909c273251ea5'}


def _checked(name, data_dir=DATA):
    """Return the text of a stored CSV after checking its sha256 against the provenance."""
    prov = json.loads((data_dir / META).read_text())
    record = json.dumps(prov, sort_keys=True, separators=(',', ':')).encode()
    assert (
        hashlib.sha256(record).hexdigest()
        == 'df96883f27310768b2b9d5b032bffe00c93578b72e091c1a3f678801f411d806'
    ), 'run provenance changed'
    raw = (data_dir / name).read_bytes().replace(b'\r\n', b'\n')
    assert hashlib.sha256(raw).hexdigest() == prov['csv_sha256'][name]
    return raw.decode().splitlines()


def _replay():
    """Return {case: array of (t [s], dH, dC, dO [%])} of the stored replay."""
    out = {}
    for row in csv.DictReader(_checked('vulcan_moldiff_replay.csv')):
        out.setdefault(row['case'], []).append(
            [float(row[k]) for k in ('t_s', 'dH_pct', 'dC_pct', 'dO_pct')]
        )
    return {k: np.array(v) for k, v in out.items()}


def _finish_plot(fig, ax):
    """Keep the legend clear of each path in display coordinates."""
    fig.tight_layout()
    fig.canvas.draw()
    box = ax.get_legend().get_window_extent()
    for line in ax.lines:
        path = line.get_transform().transform_path(line.get_path())
        assert not path.intersects_bbox(box, filled=False)
        assert not any(box.contains(x, y) for x, y in path.vertices)
    return fig


def test_the_replay_pressure_weighted_changes(validation_plot):
    """Check the first crossings of 0.01 % and the extrema of the stored replay."""
    run = _replay()
    assert sorted(run) == ['base', 'fix', 'off']
    for case, end, size in (
        ('fix', 1.631382e19, 92),
        ('off', 6.627280e18, 90),
        ('base', 1.042411e16, 90),
    ):
        t = run[case][:, 0]
        assert np.all(np.isfinite(run[case])) and len(t) == size and np.all(np.diff(t) > 0)
        assert 0 < t[0] < 1e-7 and t[-1] == pytest.approx(end, rel=1e-6)
    fix, off, base = run['fix'], run['off'], run['base']
    for column, time in enumerate((8.741450e15, 8.741450e15, 1.748290e16), start=1):
        above = np.flatnonzero(np.abs(fix[:, column]) > 0.01)
        assert above.size and above[0] > 0
        assert fix[above[0], 0] == pytest.approx(time, rel=1e-6)
        assert fix[above[0] - 1, 0] == pytest.approx(time / 2, rel=1e-6)
    row = base[np.argmin(np.abs(base[:, 0] - 1.162596e15))]
    assert row[0] == pytest.approx(1.162596e15, rel=1e-6)
    np.testing.assert_allclose(row[1:], [-4.041, 4.143, -0.481], atol=0.001)
    np.testing.assert_allclose(base[-1, 1:], [-27.185, 29.036, -3.451], atol=0.001)
    for series, end, time, change in (
        (fix, fix[-1, 0], 9.313819e18, 3.082),
        (fix, off[-1, 0], 6.456355e18, 2.771),
        (off, off[-1, 0], 2.109885e17, 0.338),
    ):
        late = series[(series[:, 0] > 1e16) & (series[:, 0] <= end)]
        peak = late[np.argmax(np.abs(late[:, 1]))]
        assert peak[0] == pytest.approx(time, rel=1e-6)
        assert peak[1] == pytest.approx(change, abs=0.001)

    def figure():
        """Plot the change of the H measure against time for the 3 cases."""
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
        ax.axvline(4.4e15, color=plt.rcParams['text.color'], alpha=0.5, ls='--', lw=1)
        ax.set(
            xlabel='Model time [s]',
            ylabel='|change of the H measure| [%]',
            ylim=(floor / 2, 1e4),
            xlim=(1e10, 3e19),
        )
        ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.01), fontsize='small')
        return _finish_plot(fig, ax)

    validation_plot(figure, 'molecular_diffusion_long_replay')


def test_the_coupled_atom_ratios_at_two_step_limits(validation_plot):
    """Check the signed ratio changes and stop times of all four sets of five starts."""
    group = {}
    for r in csv.DictReader(_checked('vulcan_moldiff_coupled.csv')):
        starts = group.setdefault((r['operator'], r['step_limit']), {})
        start = int(r['start'])
        assert start not in starts
        starts[start] = r
    assert sorted(group) == [(o, s) for o in sorted(OPS) for s in ('off', 'on')]
    for (op, _), runs in group.items():
        assert sorted(runs) == [0, 1, 2, 3, 4]
        assert {r['op_sha256_prefix'] for r in runs.values()} == {OPS[op]}
        assert {r['termination'] for r in runs.values()} == {'converged to steady state'}
    num = {
        k: np.array(
            [
                [float(v[i][c]) for c in ('dHO_rel', 'dCO_rel', 'co_max_vmr', 'model_time_s')]
                for i in range(5)
            ]
        )
        for k, v in group.items()
    }
    assert all(
        np.all(np.isfinite(a)) and np.all(a[:, 2:] > 0) and np.all(a[:, 2] < 1)
        for a in num.values()
    )
    fix_on, own_on = num['boundary_gravity', 'on'], num['own_gravity', 'on']
    assert np.abs(fix_on[:, :2]).max() < 2.2e-8 and fix_on[:, 0].max() < 0
    np.testing.assert_allclose(own_on[:, :2], [[-1.491e-4, 1.329e-4]] * 5, rtol=1e-3)
    co_difference = fix_on[:, 2] / own_on[:, 2] - 1
    assert np.all((0 < co_difference) & (co_difference < 3e-5))
    np.testing.assert_allclose(np.r_[fix_on[:, 3], own_on[:, 3]], 5.695e12, rtol=1e-3)
    own_off, fix_off = num['own_gravity', 'off'], num['boundary_gravity', 'off']
    for values, low, high in (
        (own_off, [-0.78395, 0.39597, 1.114914e16], [-0.32762, 0.85401, 3.756053e16]),
        (fix_off, [-0.017372, -0.087668, 2.363802e19], [0.090714, 0.020748, 3.363863e19]),
    ):
        observed = values[:, [0, 1, 3]]
        np.testing.assert_allclose(observed.min(axis=0), low, rtol=1e-6)
        np.testing.assert_allclose(observed.max(axis=0), high, rtol=1e-6)

    def figure():
        """Plot |relative change of H/O| of each run against its model time."""
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        floor = 1e-10  # values below it are drawn on it
        styles = {
            ('boundary_gravity', 'on'): ('o', 'gravity of each layer, step limit'),
            ('own_gravity', 'on'): ('s', 'own gravity, step limit (5 runs overlap)'),
            ('boundary_gravity', 'off'): ('^', 'gravity of each layer, relaxed limit'),
            ('own_gravity', 'off'): ('x', 'own gravity, relaxed limit'),
        }
        for key, (marker, label) in styles.items():
            a = num[key]
            ax.loglog(
                a[:, 3], np.maximum(np.abs(a[:, 0]), floor), marker, mfc='none', label=label
            )
        ax.set(
            xlabel='Model time at the end of the run [s]',
            ylabel='|relative change of H/O|',
            ylim=(floor / 3, 3.0),
        )
        ax.minorticks_off()
        ax.legend(loc='lower right', fontsize='small')
        return _finish_plot(fig, ax)

    validation_plot(figure, 'molecular_diffusion_coupled_runs')


def test_replay_checksum_accepts_crlf(tmp_path):
    """A checkout can use CRLF without changing the table."""
    name = 'vulcan_moldiff_replay.csv'
    lines = (DATA / name).read_text().splitlines()
    (tmp_path / name).write_bytes(('\r\n'.join(lines) + '\r\n').encode())
    (tmp_path / META).write_bytes((DATA / META).read_bytes())
    assert _checked(name, tmp_path) == lines


def test_replay_requires_code_provenance(tmp_path):
    """A matching table checksum cannot identify the solver versions."""
    name = 'vulcan_moldiff_replay.csv'
    provenance = json.loads((DATA / META).read_text())
    del provenance['code']
    (tmp_path / name).write_bytes((DATA / name).read_bytes())
    (tmp_path / META).write_text(json.dumps(provenance))
    with pytest.raises(AssertionError, match='provenance'):
        _checked(name, tmp_path)


def test_replay_rejects_changed_value_and_checksum(tmp_path):
    """The record digest detects a change to both a value and its checksum."""
    name = 'vulcan_moldiff_replay.csv'
    prov = json.loads((DATA / META).read_text())
    rows = _checked(name)
    mid = len(rows) // 2
    fields = rows[mid].split(',')
    fields[rows[0].split(',').index('dH_pct')] = '100'
    assert ','.join(fields) != rows[mid]
    rows[mid] = ','.join(fields)
    raw = ('\n'.join(rows) + '\n').encode()
    (tmp_path / name).write_bytes(raw)
    prov['csv_sha256'][name] = hashlib.sha256(raw).hexdigest()
    (tmp_path / META).write_text(json.dumps(prov))
    with pytest.raises(AssertionError, match='run provenance changed'):
        _checked(name, tmp_path)


def test_no_plot_of_the_docs_names_a_folder_of_a_computer():
    """`--validation-plots=FOLDER` puts the folder into the description of the plot; the plots of
    the docs are written without it."""
    plots = sorted((DATA.parents[2] / 'docs/assets/validation').glob('*.svg'))
    commands = [re.search(r'; command: (.*?); summary: ', p.read_text(), re.S) for p in plots]
    assert len(plots) > 0 and all(commands)
    named = [c[1] for c in commands if not c[1].endswith(' --validation-plots')]
    assert named == []
