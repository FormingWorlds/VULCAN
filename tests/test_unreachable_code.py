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


def _excluded_starts():
    """Names of the functions and other lines of `src/vulcan` that start excluded code."""
    config = tomllib.loads((ROOT / 'pyproject.toml').read_text())['tool']['coverage']
    pattern = re.compile('|'.join(config['report']['exclude_lines']))
    lines = [line.strip() for path in SOURCES for line in path.read_text().splitlines()]
    starts = {line for line in lines if pattern.search(line)}
    functions = {line for line in starts if line.startswith('def ')}
    return {f[4:].split('(')[0] for f in functions}, starts - functions


def _references(tree, names):
    """Line and name of each use of one of `names`, as a variable, an attribute or a string."""
    for node in ast.walk(tree):
        used = [getattr(node, field, None) for field in ('id', 'attr', 'value')]
        yield from ((node.lineno, u) for u in used if isinstance(u, str) and u in names)


def test_excluded_functions_have_no_caller_in_code_that_runs():
    """Each use of an excluded function is itself in excluded code.

    Besides these functions, only the choice of the upwind scheme, the script entry and the rate
    functions `k_fun_new` are left out: any other excluded line needs its own reason and check.
    """
    names, blocks = _excluded_starts()
    assert len(names) == 8
    assert blocks == {
        "if __name__ == '__main__':",
        'else:  # vulcan_cfg.use_vm_mol :',
        'k_fun_new[i] = lambda temp, mm, i=i: (',
    }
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


def test_no_source_line_calls_the_pressure_dependent_rate_functions():
    """`k_fun_new` joins `k_fun` after the last call of `k_fun`, and no line calls either later.

    The function of OH + CH3 + M lacks the broadening factor of the stored rate, so a new call
    would get a wrong rate. The list holds every line that names the functions from there on.
    """
    lines, functions = [], {'k_fun', 'k_fun_new'}
    for path in sorted(SOURCES):
        source = path.read_text()
        used = sorted({line for line, _ in _references(ast.parse(source), functions)})
        lines += [source.splitlines()[line - 1].strip() for line in used]
    merged = lines.index('k_fun.update(k_fun_new)')
    assert not [line for line in lines[:merged] if re.search(r'k_fun_new\[.*\]\(', line)]
    assert lines[merged + 1 :] == [
        'var.k_fun = k_fun',
        'var.k_fun[i] = lambda temp, mm, i=i: (',  # reverse rate: a new function, no call
        'var.k_fun[i - 1](temp, mm) / Gibbs(i - 1, temp)',
        'var.k_fun[i] = lambda temp, mm, i=i: np.repeat(0.0, nz)',
        'self.k_fun, self.k_inf = [{} for i in range(2)]',  # store.py
        'self.k_fun_new = {}',
    ]
