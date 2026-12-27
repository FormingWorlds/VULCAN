"""Tests of `tools/check_coverage_floor.py`."""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

SCRIPT = Path(__file__).parents[1] / 'tools' / 'check_coverage_floor.py'
spec = importlib.util.spec_from_file_location('check_coverage_floor', SCRIPT)
check = importlib.util.module_from_spec(spec)
spec.loader.exec_module(check)


def _pyproject(every_tier, fast):
    """Parsed `pyproject.toml` with the two floors; None leaves a floor out."""
    return {
        'tool': {
            'coverage': {'report': {} if every_tier is None else {'fail_under': every_tier}},
            'vulcan': {'coverage_fast': {} if fast is None else {'fail_under': fast}},
        }
    }


@pytest.mark.parametrize(
    ('base', 'head', 'refused'),
    [
        ((70, 60), (70, 60), []),
        ((70, 60), (90, 61.5), []),
        ((10, None), (70, 60), []),  # a new floor
        ((95, 60), (90, 60), []),  # down to the ceiling
        ((70, 60), (69.9, 60), ['every tier']),
        ((70, 60), (70, 59), ['unit and smoke']),
        ((70, 60), (None, None), ['every tier', 'unit and smoke']),
        ((95, 60), (89, 91), ['every tier', 'unit and smoke']),
    ],
)
def test_a_coverage_floor_can_only_rise_up_to_the_ceiling(base, head, refused):
    """Each floor that falls, disappears or exceeds 90 % is reported, and no other."""
    found = check.errors(_pyproject(*base), _pyproject(*head))
    assert [message.split(':')[0] for message in found] == refused


@pytest.mark.parametrize('base', [{}, _pyproject(None, 60)], ids=['empty', 'no floor'])
def test_an_older_file_without_a_floor_is_refused(base):
    """An empty or wrong base file cannot let a lower floor pass."""
    found = check.errors(base, _pyproject(70, 60))
    assert len(found) == 1
    assert 'no coverage floor' in found[0]


def test_the_command_fails_and_names_the_floor_that_falls(tmp_path):
    """The command compares the file it is given with `pyproject.toml` of the present folder."""
    text = '[tool.coverage.report]\nfail_under = {}\n[tool.vulcan.coverage_fast]\nfail_under = 60\n'
    (tmp_path / 'pyproject.toml').write_text(text.format(70))
    for base, status, message in ((70, 0, ''), (71, 1, 'every tier: coverage floor 70')):
        run = subprocess.run(
            [sys.executable, str(SCRIPT), '-'],
            input=text.format(base),
            cwd=tmp_path,
            capture_output=True,
            text=True,
        )
        assert run.returncode == status
        assert message in run.stderr
