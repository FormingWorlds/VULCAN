"""The code that the coverage count leaves out cannot run in any supported configuration.

`exclude_lines` in `pyproject.toml` names the functions; each one has its reason there.
"""

from __future__ import annotations

import ast
import re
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
        'k_fun_new[i] = lambda temp, mm, i=i: (',
        'k_fun_new[i] = lambda temp, mm, i=i: (',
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


def test_excluded_functions_have_no_caller_in_code_that_runs():
    """Coverage leaves out exactly the blocks of `EXCLUDED`, and no other code uses them.

    A new exclusion needs its reason in `pyproject.toml` and its own check here.
    """
    cov = Coverage(data_file=None, config_file=str(ROOT / 'pyproject.toml'))
    found, calls_that_run = {}, []
    names = {
        line[4:].split('(')[0]
        for block in EXCLUDED.values()
        for line in block
        if line.startswith('def ')
    }
    for path in sorted(SOURCES):
        assert not [p for p in cov.get_option('run:omit') if fnmatch(path.as_posix(), p)]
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


def test_no_source_line_calls_the_pressure_dependent_rate_functions():
    """The list holds every line that names `k_fun` or `k_fun_new`; none calls `k_fun_new`.

    `k_fun_new` joins `k_fun` after the last call of `k_fun`. The function of OH + CH3 + M lacks
    the broadening factor of the stored rate, so a new call would get a wrong rate.
    """
    lines = []
    for path in sorted(SOURCES):
        source = path.read_text()
        used = sorted({n for n, _ in _references(ast.parse(source), {'k_fun', 'k_fun_new'})})
        lines += [source.splitlines()[n - 1].strip() for n in used]
    assert not [line for line in lines if re.search(r'k_fun_new\[.+?\]\(', line)]
    assert lines == [
        'k_fun,',  # the names that `read_rate` takes from `var`
        'k_fun_new,',
        'var.k_fun,',
        'var.k_fun_new,',
        'k_fun[i] = lambda temp, mm, i=i: a[i] * temp ** n[i] * np.exp(-E[i] / temp)',
        'k[i] = k_fun[i](Tco, M)',
        'k_fun_new[i] = lambda temp, mm, i=i: (',
        'k[i] = k_fun[i](Tco, M)',
        'k[i] = k_fun[i](Tco, M)',
        'k_fun[i] = lambda temp, mm, i=i: (',  # OH + CH3 + M
        'k_fun_new[i] = lambda temp, mm, i=i: (',
        'k_fun.update(k_fun_new)',
        'var.k_fun = k_fun',
        'var.k_fun[i] = lambda temp, mm, i=i: (',  # reverse rate: a new function, no call
        'var.k_fun[i - 1](temp, mm) / Gibbs(i - 1, temp)',
        'var.k_fun[i] = lambda temp, mm, i=i: np.repeat(0.0, nz)',
        'self.k_fun, self.k_inf = [{} for i in range(2)]',  # store.py
        'self.k_fun_new = {}',
    ]
