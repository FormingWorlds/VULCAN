"""Tests of the two checks of the test files: one bad example per rule must fail."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

TOOLS = Path(__file__).parents[1] / 'tools'
QUALITY = [sys.executable, str(TOOLS / 'check_test_quality.py'), '--baseline-file']
CHECK = [*QUALITY, 'none', '--check', '--tests']
STRUCTURE = ['bash', str(TOOLS / 'validate_test_structure.sh')]
GOOD = '''import pytest
pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]
def test_a():
    """Docstring."""
    x = 2.0
    assert x > 0
    assert x == pytest.approx(2.0)
'''
LIMITS = {'unit': 30, 'smoke': 60, 'integration': 300, 'slow': 3600}  # [s], for each tier


def _good(tier):
    """The good example as a file of `tier`."""
    return GOOD.replace('unit', tier).replace('timeout(30)', f'timeout({LIMITS[tier]})')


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
        (
            'assert x > 0\n    assert x == pytest.approx(2.0)',
            'if x:\n        assert x > 0',
            'weak_assert: ',
        ),
        ('pytest.approx(2.0)', '2.0', 'float_eq_literal: '),
        ('x == pytest.approx(2.0)', '-2.0 == -x', 'float_eq_literal: '),
    ],
)
def test_quality_check_reports_each_kind_of_weak_test(tmp_path, old, new, rule):
    """The good example passes; each change of it breaks one rule and names it."""
    folder = tmp_path / 'tests'
    folder.mkdir()
    assert _run(CHECK, folder, GOOD)[0] == 0
    assert old in GOOD
    status, output = _run(CHECK, folder, GOOD.replace(old, new))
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
    assert _run(STRUCTURE, tmp_path, GOOD)[0] == 0
    status, output = _run(STRUCTURE, tmp_path, GOOD.replace(old, new))
    assert status == 1
    assert message in output


def test_a_bound_is_neither_a_weak_check_nor_an_equality(tmp_path):
    """`x >= 2.0` is no `==`, and `x > 1` as the only assertion is single but not weak."""
    assert _run(CHECK, tmp_path, GOOD.replace('x > 0', 'x >= 2.0'))[0] == 0
    single = GOOD.replace('x > 0', 'x > 1').replace('assert x == pytest.approx(2.0)', 'pass')
    status, output = _run(CHECK, tmp_path, single)
    assert status == 1
    assert 'single_assert: ' in output
    assert 'weak_assert: ' not in output


def test_an_expected_error_with_its_message_counts_as_two_checks(tmp_path):
    """`pytest.raises` with `match` is enough for one test; without `match` it is a single check."""
    raises = (
        GOOD.split('    x =')[0]
        + "    with pytest.raises(ValueError, match='bad'):\n        int('bad')\n"
    )
    assert _run(CHECK, tmp_path, raises)[0] == 0
    status, output = _run(CHECK, tmp_path, raises.replace(", match='bad'", ''))
    assert status == 1
    assert 'single_assert: ' in output


@pytest.mark.parametrize('tier', LIMITS)
def test_structure_check_accepts_the_time_limit_of_each_tier(tmp_path, tier):
    """Each tier has the limit of the table in `tests/AGENTS.md`."""
    assert _run(STRUCTURE, tmp_path, _good(tier))[0] == 0
    wrong = _good(tier).replace(f'({LIMITS[tier]})', '(31)')
    assert _run(STRUCTURE, tmp_path, wrong)[0] == 1


@pytest.mark.parametrize('command', [STRUCTURE, CHECK], ids=['structure', 'quality'])
def test_both_checks_fail_without_test_files(tmp_path, command):
    """An empty folder, such as a wrong path, does not pass."""
    result = subprocess.run([*command, str(tmp_path)], capture_output=True, text=True)
    assert result.returncode != 0
    assert 'no test file' in result.stdout + result.stderr


@pytest.mark.parametrize(
    ('old', 'new'),
    [
        ('pytest.mark.unit, ', ''),
        (', pytest.mark.timeout(30)', ''),
        ('timeout(30)', 'timeout(31)'),
        ('timeout(30)', 'timeout(30, func_only=True)'),
        ('def test_a', '@pytest.mark.timeout(0)\ndef test_a'),
        ('pytest.mark.unit', 'pytest.mark.unit, pytest.mark.slow'),
        ('def test_a', 'pytestmark = []\ndef test_a'),
        (
            'def test_a():',
            'class TestB:\n  pytestmark = pytest.mark.slow\n  def test_b(self): pass\ndef test_a():',
        ),
        (
            'def test_a()',
            "SLOW = [pytest.param(1, marks=pytest.mark.slow)]\n@pytest.mark.parametrize('n', SLOW)\ndef test_a(n)",
        ),
    ],
    ids=[
        'no tier',
        'no limit',
        'wrong limit',
        'limit without the fixtures',
        'second limit of the function',
        'second tier of the module',
        'markers replaced',
        'second tier of a class',
        'second tier of a parameter',
    ],
)
def test_collection_refuses_a_wrong_tier_or_limit(tmp_path, old, new):
    """The hook of `conftest.py` stops pytest on markers that the layout of the file hides.

    A good file of each tier comes before the changed one and passes. The hook must see a test
    that the choice of the tiers would leave out.
    """
    hook = Path(__file__).with_name('conftest.py').read_text().split('def pytest_configure')[0]
    (tmp_path / 'conftest.py').write_text(hook)
    (tmp_path / 'pytest.ini').write_text('[pytest]\n')
    for tier in LIMITS:
        (tmp_path / f'test_0_{tier}.py').write_text(_good(tier))
    command = [sys.executable, '-m', 'pytest', '--collect-only', '-q', '-m', 'unit or smoke']
    assert _run(command, tmp_path, GOOD)[0] == 0
    status, output = _run(command, tmp_path, GOOD.replace(old, new))
    assert status == 4  # usage error
    assert 'test_a.py::' in output


def test_the_baseline_can_fall_but_not_rise(tmp_path):
    """`--baseline` stores lower counts and keeps the file when a count is higher."""
    folder, stored = tmp_path / 'tests', tmp_path / 'baseline.json'
    folder.mkdir()
    check = [*QUALITY, str(stored), '--check', '--tests']
    write = [*QUALITY, str(stored), '--baseline', '--tests']
    bad = GOOD.replace('    """Docstring."""\n', '')
    assert _run(write, folder, bad)[0] == 0
    assert _run(check, folder, bad)[0] == 0
    one = stored.read_text()
    head, test = bad.split('def ')
    for wrong in (f'{head}def {test}def {test.replace("test_a", "test_b")}', head):  # 2 or none
        assert _run(check, folder, wrong)[0] != 0
        assert _run(write, folder, wrong)[0] != 0
        assert stored.read_text() == one
    assert _run(write, folder, GOOD)[0] == 0
    assert stored.read_text() == '{}\n'
    assert _run(write, folder, bad)[0] == 1
    assert _run(check, folder, bad)[0] == 1
    assert stored.read_text() == '{}\n'


def test_a_stored_count_cannot_rise_above_the_base_branch(tmp_path):
    """A higher stored count fails, although the tests themselves did not get worse."""
    folder, stored, base = tmp_path / 'tests', tmp_path / 'stored.json', tmp_path / 'base.json'
    folder.mkdir()
    bad = GOOD.replace('    """Docstring."""\n', '')
    command = [*QUALITY, str(stored), '--base-file', str(base), '--check', '--tests']
    base.write_text('{"missing_docstring": 1}')
    stored.write_text('{"missing_docstring": 1}')
    assert _run(command, folder, bad)[0] == 0
    stored.write_text('{"missing_docstring": 2}')
    status, output = _run(command, folder, bad)
    assert status == 1
    assert 'missing_docstring: stored count 2, base branch 1' in output
    base.write_text('{}')
    status, output = _run(command, folder, bad)
    assert status == 1
    assert 'missing_docstring: stored count 2, base branch 0' in output


def test_only_the_network_start_has_two_minutes(tmp_path):
    """Both checks reserve 120 s for compilation of the sulfur network."""
    hook = Path(__file__).with_name('conftest.py').read_text().split('def pytest_configure')[0]
    (tmp_path / 'conftest.py').write_text(hook)
    (tmp_path / 'pytest.ini').write_text('[pytest]\n')
    collect = [sys.executable, '-m', 'pytest', '--collect-only', '-q']
    for name, seconds, allowed in (
        ('test_network_start.py', 120, True),
        ('test_network_start.py', 60, False),
        ('test_other.py', 120, False),
    ):
        folder = tmp_path / f'{name}_{seconds}'
        folder.mkdir()
        (folder / name).write_text(_good('smoke').replace('(60)', f'({seconds})'))
        for command, error in ((STRUCTURE, 1), (collect, 4)):
            run = subprocess.run([*command, str(folder)], capture_output=True, text=True)
            assert run.returncode == (0 if allowed else error), run.stdout + run.stderr
            if not allowed:
                assert name in run.stdout + run.stderr
