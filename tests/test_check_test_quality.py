"""Tests of the two checks of the test files: one bad example per rule must fail."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

TOOLS = Path(__file__).parents[1] / 'tools'
GOOD = '''import pytest
pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]
def test_a():
    """Docstring."""
    x = 2.0
    assert x > 0
    assert x == pytest.approx(2.0)
'''


def _run(command, folder, source):
    """Exit status and output of one check of a test folder that holds one file."""
    (folder / 'test_a.py').write_text(source)
    result = subprocess.run([*command, str(folder)], capture_output=True, text=True)
    return result.returncode, result.stdout + result.stderr


@pytest.mark.parametrize(
    ('old', 'new', 'rule'),
    [
        ('unit, ', 'physics_invariant, ', 'missing_module_pytestmark: tests/test_a.py::module'),
        ('import pytest\n', 'import pytest\nimport hypothesis\n', 'missing_importorskip: '),
        ('    """Docstring."""\n', '', 'missing_docstring: tests/test_a.py::test_a'),
        ('assert x', 'print(x) # ', 'no_assertions: '),
        ('assert x > 0', 'pass', 'single_assert: '),
        ('assert x == pytest.approx(2.0)', 'pass', 'weak_assert: '),
        ('pytest.approx(2.0)', '2.0', 'float_eq_literal: '),
        ('x == pytest.approx(2.0)', '-2.0 == -x', 'float_eq_literal: '),
    ],
)
def test_quality_check_reports_each_kind_of_weak_test(tmp_path, old, new, rule):
    """The good example passes; each change of it breaks one rule and names it."""
    folder = tmp_path / 'tests'
    folder.mkdir()
    check = [sys.executable, str(TOOLS / 'check_test_quality.py'), '--baseline-file', 'none']
    command = [*check, '--check', '--tests']
    assert _run(command, folder, GOOD)[0] == 0
    assert old in GOOD
    status, output = _run(command, folder, GOOD.replace(old, new))
    assert status == 1
    assert rule in output


@pytest.mark.parametrize(
    ('old', 'new', 'message'),
    [
        ('unit, ', 'physics_invariant, ', '0 tier markers'),
        ('unit, ', 'unit, pytest.mark.smoke, ', '2 tier markers'),
        ('timeout(30)', 'timeout(60)', 'a unit file has the time limit 30 s'),
        (', pytest.mark.timeout(30)', '', 'a unit file has the time limit 30 s'),
        ('def test_a', '@pytest.mark.slow\ndef test_a', 'test_a has a tier marker of its own'),
        (
            'def test_a()',
            "@pytest.mark.parametrize('n', [pytest.param(1, marks=pytest.mark.slow)])\ndef test_a(n)",
            'test_a has a tier marker of its own',
        ),
    ],
)
def test_structure_check_reports_a_wrong_tier_or_time_limit(tmp_path, old, new, message):
    """The good example passes; each change of the markers fails with its message."""
    command = ['bash', str(TOOLS / 'validate_test_structure.sh')]
    assert _run(command, tmp_path, GOOD)[0] == 0
    status, output = _run(command, tmp_path, GOOD.replace(old, new))
    assert status == 1
    assert message in output


def test_the_baseline_can_fall_but_not_rise(tmp_path):
    """`--baseline` stores lower counts and keeps the file when a count is higher."""
    folder, stored = tmp_path / 'tests', tmp_path / 'baseline.json'
    folder.mkdir()
    check = [
        sys.executable,
        str(TOOLS / 'check_test_quality.py'),
        '--baseline-file',
        str(stored),
    ]
    write = [*check, '--baseline', '--tests']
    bad = GOOD.replace('    """Docstring."""\n', '')
    assert _run(write, folder, bad)[0] == 0
    assert _run([*check, '--check', '--tests'], folder, bad)[0] == 0
    assert _run(write, folder, GOOD)[0] == 0
    assert stored.read_text() == '{}\n'
    assert _run(write, folder, bad)[0] == 1
    assert stored.read_text() == '{}\n'
