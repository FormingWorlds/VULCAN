"""Stored long runs of molecular diffusion: element columns of a chemistry replay and atom ratios
of coupled PROTEUS runs, read from tests/validation/data. These tests run no VULCAN code; they
check that the stored files are intact and hold the numbers on the Validation page."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

pytestmark = [pytest.mark.unit, pytest.mark.timeout(60)]

DATA = Path(__file__).resolve().parent / 'validation' / 'data'
OPS = {'boundary_gravity': 'f469111f05c16c5b', 'own_gravity': '4e4909c273251ea5'}


def _checked(name):
    """Return the text of a stored CSV after checking its sha256 against the provenance."""
    prov = json.loads((DATA / 'vulcan_moldiff_long_runs_provenance.json').read_text())
    raw = (DATA / name).read_bytes()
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


def _at(run, t):
    """Return the stored row nearest to time t [s]."""
    return run[np.argmin(np.abs(run[:, 0] - t))]


def test_the_replay_element_columns_up_to_4e15_s_and_after_1e16_s(validation_plot):
    """With the gravity of each layer at the boundary rows the H, C and O measures stay within
    0.01 % up to 4.4e15 s; with their own gravity H falls by 4.04 % and C rises by 4.14 % by
    1.16e15 s. After 1e16 s the boundary-gravity run changes H by up to 3.08 %, 2.77 % up to
    the end of the run without molecular diffusion, which changes H by up to 0.34 %."""
    run = _replay()
    assert sorted(run) == ['base', 'fix', 'off']
    for case, end in (('fix', 1.6314e19), ('off', 6.6273e18), ('base', 1.0424e16)):
        t = run[case][:, 0]
        assert np.all(np.isfinite(run[case])) and len(t) >= 90 and np.all(np.diff(t) > 0)
        assert t[0] < 1e-7 and t[-1] == pytest.approx(end, rel=1e-4)
    fix, off, base = run['fix'], run['off'], run['base']
    assert np.abs(fix[fix[:, 0] <= 4.4e15, 1:]).max() < 0.01
    assert (
        np.abs(fix[fix[:, 0] < 8.74e15, 1:]).max()
        < 0.01
        < np.abs(_at(fix, 8.7414e15)[1:]).max()
    )
    np.testing.assert_allclose(_at(base, 1.1626e15)[1:], [-4.041, 4.143, -0.480], atol=0.001)
    np.testing.assert_allclose(base[-1, 1:], [-27.185, 29.036, -3.451], atol=0.001)
    late = fix[fix[:, 0] > 1e16]
    assert np.abs(late[:, 1]).max() == pytest.approx(3.082, abs=0.001)
    assert late[np.argmax(np.abs(late[:, 1])), 0] == pytest.approx(9.314e18, rel=1e-3)
    shared = fix[fix[:, 0] <= off[-1, 0], 1]
    assert np.abs(shared).max() == pytest.approx(2.771, abs=0.001)
    assert np.abs(off[off[:, 0] > 1e16, 1]).max() == pytest.approx(0.338, abs=0.001)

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
        ax.axvline(4.4e15, color='0.55', ls='--', lw=1)
        ax.set(
            xlabel='Model time [s]',
            ylabel='|change of the H measure| [%]',
            ylim=(floor / 2, 1e4),
            xlim=(1e10, 3e19),
        )
        ax.legend(loc='upper left', fontsize='small')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'molecular_diffusion_long_replay')


def test_the_coupled_runs_atom_ratios_with_and_without_the_step_limit(validation_plot):
    """In 20 coupled runs (2 operators, step limit on and off, starts 0 to 4) the gravity of each
    layer changes H/O by at most 2.1e-8 with the step limit, own gravity by 1.49e-4; per start
    both reach the same CO maximum to 3e-5. Without the limit H/O changes by up to 78 % (own
    gravity) and 9.1 % (gravity of each layer)."""
    group = {}
    for r in csv.DictReader(_checked('vulcan_moldiff_coupled.csv')):
        group.setdefault((r['operator'], r['step_limit']), {})[int(r['start'])] = r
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
    np.testing.assert_allclose(fix_on[:, 2] / own_on[:, 2] - 1, 2.77e-5, atol=3e-6)
    np.testing.assert_allclose(np.r_[fix_on[:, 3], own_on[:, 3]], 5.695e12, rtol=1e-3)
    own_off, fix_off = num['own_gravity', 'off'], num['boundary_gravity', 'off']
    assert (
        own_off[:, 0].min() == pytest.approx(-0.784, abs=0.001) and own_off[:, 0].max() < -0.3
    )
    assert own_off[:, 1].max() == pytest.approx(0.854, abs=0.001) and own_off[:, 1].min() > 0.3
    assert fix_off[:, 0].max() == pytest.approx(0.0907, abs=0.0005)
    assert np.abs(fix_off[:, 1]).max() == pytest.approx(0.0877, abs=0.0005)
    assert own_off[:, 3].max() < 4e16 < 2e19 < fix_off[:, 3].min()

    def figure():
        """Plot |relative change of H/O| of each run against its model time."""
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        floor = 1e-10  # values below it are drawn on it
        styles = {
            ('boundary_gravity', 'on'): ('o', 'gravity of each layer, step limit'),
            ('own_gravity', 'on'): ('s', 'own gravity, step limit (5 runs overlap)'),
            ('boundary_gravity', 'off'): ('^', 'gravity of each layer, no limit'),
            ('own_gravity', 'off'): ('x', 'own gravity, no limit'),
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
        fig.tight_layout()
        return fig

    validation_plot(figure, 'molecular_diffusion_coupled_runs')


def test_replay_checksum_accepts_crlf(tmp_path, monkeypatch):
    """A checkout can use CRLF without changing the table."""
    name = 'vulcan_moldiff_replay.csv'
    meta = 'vulcan_moldiff_long_runs_provenance.json'
    lines = (DATA / name).read_text().splitlines()
    (tmp_path / name).write_bytes(('\r\n'.join(lines) + '\r\n').encode())
    (tmp_path / meta).write_bytes((DATA / meta).read_bytes())
    monkeypatch.setitem(globals(), 'DATA', tmp_path)
    assert _checked(name) == lines


def test_replay_requires_code_provenance(tmp_path, monkeypatch):
    """A matching table checksum cannot identify the solver versions."""
    name = 'vulcan_moldiff_replay.csv'
    meta = 'vulcan_moldiff_long_runs_provenance.json'
    provenance = json.loads((DATA / meta).read_text())
    del provenance['code']
    (tmp_path / name).write_bytes((DATA / name).read_bytes())
    (tmp_path / meta).write_text(json.dumps(provenance))
    monkeypatch.setitem(globals(), 'DATA', tmp_path)
    with pytest.raises(AssertionError, match='provenance'):
        _checked(name)
