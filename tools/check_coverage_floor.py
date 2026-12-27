"""Fail when a coverage floor of `pyproject.toml` is lower than in an older copy of the file.

Usage: `git show main:pyproject.toml | python tools/check_coverage_floor.py -`, from the
repository root. A floor can rise up to `CEILING`; the floor of the unit and smoke tiers can be new.
"""

from __future__ import annotations

import sys
import tomllib
from pathlib import Path

CEILING = 90.0  # [%], the highest floor that the PROTEUS modules use
FLOORS = {
    'every tier': ('coverage', 'report'),
    'unit and smoke': ('vulcan', 'coverage_fast'),
}


def floor(pyproject: dict, table: tuple[str, str]) -> float | None:
    """Coverage floor `fail_under` [%] of `[tool.<table>]`, or None when it is not set."""
    return pyproject.get('tool', {}).get(table[0], {}).get(table[1], {}).get('fail_under')


def errors(base: dict, head: dict) -> list[str]:
    """One message for each floor of `head` that is below its value in `base` or above `CEILING`."""
    if floor(base, FLOORS['every tier']) is None:
        return ['the older file has no coverage floor: is it a `pyproject.toml` of VULCAN?']
    found = []
    for name, table in FLOORS.items():
        old, new = floor(base, table), floor(head, table)
        if new is None or not min(old or 0.0, CEILING) <= new <= CEILING:
            found.append(f'{name}: coverage floor {new}, base branch {old}, ceiling {CEILING}')
    return found


if __name__ == '__main__':
    source = sys.stdin.read() if sys.argv[1] == '-' else Path(sys.argv[1]).read_text()
    head = tomllib.loads(Path('pyproject.toml').read_text())
    sys.exit('\n'.join(errors(tomllib.loads(source), head)) or 0)
