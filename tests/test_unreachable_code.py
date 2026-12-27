"""The code that the coverage count leaves out cannot run in any supported configuration.

`exclude_lines` in `pyproject.toml` names the functions; each one has its reason there.
"""

from __future__ import annotations

import ast
from fnmatch import fnmatch
from pathlib import Path

import pytest
from coverage import Coverage

import vulcan
from vulcan import Config, op

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

ROOT = Path(__file__).parents[1]
SOURCES = [p for p in Path(vulcan.__file__).parent.glob('*.py') if p.name != 'chem_funs.py']


# The first line of each block that the coverage count leaves out, in the order of the file
EXCLUDED = {
    'build_atm.py': ['def abun_highT(self, x):'],
    'make_chem_funs.py': ["if __name__ == '__main__':"],
    'op.py': [
        'def h2o_conden_relax(self, var, atm):',
        'def diffdf_settling_vm(self, y, atm):',
        'def lhs_jac_tot_vm(self, var, atm):',
        'def lhs_jac_fix_all_bot(self, var, atm):',
        'def lhs_jac_no_mol_fix_all_bot(self, var, atm):',
        'def lhs_jac_settling_vm(self, var, atm):',
        'else:  # vulcan_cfg.use_vm_mol :',
        'def solver_fix_all_bot(self, var, atm, para):',
    ],
    'vulcan.py': ["if __name__ == '__main__':"],
}


def _references(tree, names):
    """Line and name of each use of one of `names`, as a variable, an attribute or a string."""
    for node in ast.walk(tree):
        used = [getattr(node, field, None) for field in ('id', 'attr', 'value')]
        yield from ((node.lineno, u) for u in used if isinstance(u, str) and u in names)


def _omitted(cov):
    """Source files that a pattern of `omit` leaves out, in the run or in the report."""
    patterns = [p for key in ('run:omit', 'report:omit') for p in cov.get_option(key) or []]
    return [path.name for path in SOURCES if any(fnmatch(path.as_posix(), p) for p in patterns)]


@pytest.mark.parametrize('key', ['run:omit', 'report:omit'])
def test_a_source_file_that_is_left_out_is_found(key):
    """A pattern that leaves out the solver is seen in both tables of `pyproject.toml`."""
    cov = Coverage(data_file=None, config_file=str(ROOT / 'pyproject.toml'))
    assert _omitted(cov) == []
    cov.set_option(key, ['*/op.py'])
    assert _omitted(cov) == ['op.py']


def test_excluded_functions_have_no_caller_in_code_that_runs():
    """Coverage leaves out exactly the blocks of `EXCLUDED`, and no other code uses them.

    A new exclusion needs its reason in `pyproject.toml` and its own check here.
    """
    cov = Coverage(data_file=None, config_file=str(ROOT / 'pyproject.toml'))
    assert _omitted(cov) == []
    found, calls_that_run = {}, []
    names = {
        line[4:].split('(')[0]
        for block in EXCLUDED.values()
        for line in block
        if line.startswith('def ')
    }
    for path in sorted(SOURCES):
        source, excluded = path.read_text(), set(cov.analysis2(str(path))[2])
        starts = sorted(line for line in excluded if line - 1 not in excluded)
        if starts:
            found[path.name] = [source.splitlines()[line - 1].strip() for line in starts]
        uses = [(n, name) for n, name in _references(ast.parse(source), names)]
        calls_that_run += [f'{path.name}:{n} {name}' for n, name in uses if n not in excluded]
    assert found == EXCLUDED
    assert calls_that_run == []


def test_upwind_scheme_is_refused_at_the_start():
    """`use_vm_mol = True`, the only way into the upwind scheme, stops the run."""
    cfg = Config()
    assert cfg.use_vm_mol is False
    cfg.use_vm_mol = True
    with pytest.raises(RuntimeError, match='use_vm_mol=False'):
        op.Integration(op.Ros2(cfg), None, cfg)
