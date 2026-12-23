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
        (
            'import pytest\n',
            'import pytest\nfrom hypothesis import given\n',
            'missing_importorskip: ',
        ),
        ('    """Docstring."""\n', '', 'missing_docstring: tests/test_a.py::test_a'),
        (
            'def test_a():',
            'class TestB:\n  def test_b(self):\n    assert 1 + 1 == 2\n    assert 2 + 2 == 4\ndef test_a():',
            'missing_docstring: tests/test_a.py::test_b',
        ),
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


def test_an_expected_error_with_its_message_counts_as_two_checks(tmp_path):
    """`pytest.raises` with `match` is enough for one test; without `match` it is a single check."""
    command = [sys.executable, str(TOOLS / 'check_test_quality.py'), '--baseline-file', 'none']
    raises = (
        GOOD.split('    x =')[0]
        + "    with pytest.raises(ValueError, match='bad'):\n        int('bad')\n"
    )
    assert _run([*command, '--check', '--tests'], tmp_path, raises)[0] == 0
    status, output = _run(
        [*command, '--check', '--tests'], tmp_path, raises.replace(", match='bad'", '')
    )
    assert status == 1
    assert 'single_assert: ' in output


@pytest.mark.parametrize(
    ('tier', 'limit'), [('unit', 30), ('smoke', 60), ('integration', 300), ('slow', 3600)]
)
def test_structure_check_accepts_the_time_limit_of_each_tier(tmp_path, tier, limit):
    """Each tier has the limit of the table in `tests/AGENTS.md`."""
    source = GOOD.replace('unit', tier).replace('timeout(30)', f'timeout({limit})')
    command = ['bash', str(TOOLS / 'validate_test_structure.sh')]
    assert _run(command, tmp_path, source)[0] == 0
    assert _run(command, tmp_path, source.replace(f'({limit})', '(31)'))[0] == 1


def test_structure_check_fails_without_test_files(tmp_path):
    """An empty folder, such as a wrong path, does not pass."""
    script = str(TOOLS / 'validate_test_structure.sh')
    result = subprocess.run(['bash', script, str(tmp_path)], capture_output=True, text=True)
    assert result.returncode == 1
    assert 'no test file' in result.stdout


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
