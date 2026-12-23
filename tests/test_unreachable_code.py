"""The code that the coverage count leaves out cannot run in any supported configuration.

`exclude_lines` in `pyproject.toml` names the functions; each one has its reason there.
"""

from __future__ import annotations

import ast
import re
import tomllib
from pathlib import Path

import pytest
from coverage import Coverage

import vulcan
from vulcan import Config, op

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

ROOT = Path(__file__).parents[1]
SOURCES = [p for p in Path(vulcan.__file__).parent.glob('*.py') if p.name != 'chem_funs.py']


def _excluded_functions():
    """Names of the functions of `src/vulcan` that the coverage count leaves out."""
    config = tomllib.loads((ROOT / 'pyproject.toml').read_text())['tool']['coverage']
    pattern = re.compile('|'.join(config['report']['exclude_lines']))
    lines = [line for path in SOURCES for line in path.read_text().splitlines()]
    return {
        line.split('def ')[1].split('(')[0]
        for line in lines
        if re.search(r'^\s*def ', line) and pattern.search(line)
    }


def _references(tree, names):
    """Line and name of each use of one of `names`, as a variable, an attribute or a string."""
    for node in ast.walk(tree):
        used = [getattr(node, field, None) for field in ('id', 'attr', 'value')]
        yield from ((node.lineno, u) for u in used if isinstance(u, str) and u in names)


def test_excluded_functions_have_no_caller_in_code_that_runs():
    """Each use of an excluded function is itself in excluded code."""
    names = _excluded_functions()
    assert len(names) == 8
    cov = Coverage(data_file=None, config_file=str(ROOT / 'pyproject.toml'))
    defined, uses, calls_that_run = set(), 0, []
    for path in SOURCES:
        tree, excluded = ast.parse(path.read_text()), set(cov.analysis2(str(path))[2])
        functions = [n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)]
        defined |= {f.name for f in functions if f.name in names and f.lineno in excluded}
        for line, name in _references(tree, names):
            uses += 1
            if line not in excluded:
                calls_that_run.append(f'{path.name}:{line} {name}')
    assert defined == names
    assert uses >= 4  # the search finds the uses inside the excluded code
    assert calls_that_run == []


def test_upwind_scheme_is_refused_at_the_start():
    """`use_vm_mol = True`, the only way into the upwind scheme, stops the run."""
    cfg = Config()
    assert cfg.use_vm_mol is False
    cfg.use_vm_mol = True
    with pytest.raises(RuntimeError, match='use_vm_mol=False'):
        op.Integration(op.Ros2(cfg), None, cfg)
