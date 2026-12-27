#!/usr/bin/env python3
"""Count weak spots in the tests and compare the counts with a stored baseline.

`--check` fails when the count of any rule is above `tools/test_quality_baseline.json`, and
prints each offender of that rule. With `--base-file` it also fails when a stored count is above the
one of the base branch. `--baseline` writes the present counts; it refuses to raise one.

Rules, counted once per test function unless noted:

- `missing_module_pytestmark` (per file): no tier marker in a module-level `pytestmark`
- `missing_importorskip` (per file): an optional dependency imported without `pytest.importorskip`
- `missing_docstring`
- `no_assertions`, `single_assert`: `pytest.raises` and `pytest.warns` count as one assertion, or
  two with `match=`; the `np.testing.assert_*` and `Mock.assert_*` calls and `pytest.fail` as one
- `weak_assert`: the only assertion is `is None`, `is not None`, `> 0`, `len(...) > 0` or `isinstance`
- `float_eq_literal`: `==` next to a float literal other than 0.0
"""

from __future__ import annotations

import argparse
import ast
import json
import sys
from collections import defaultdict
from pathlib import Path

TESTS = Path(__file__).resolve().parents[1] / 'tests'
BASELINE = Path(__file__).with_name('test_quality_baseline.json')
TIERS = {'unit', 'smoke', 'integration', 'slow'}
OPTIONAL = {'hypothesis'}  # not in the develop extra


def dotted(node: ast.AST) -> str:
    """Dotted name of a node, such as 'pytest.mark.unit'; of the function when it is a call."""
    return ast.unparse(node.func if isinstance(node, ast.Call) else node)


def module_marks(tree: ast.Module) -> list[str]:
    """Names of the markers in the module-level `pytestmark`."""
    marks = []
    for node in tree.body:
        if isinstance(node, ast.Assign) and dotted(node.targets[0]) == 'pytestmark':
            value = node.value
            items = value.elts if isinstance(value, ast.List | ast.Tuple) else [value]
            marks += [dotted(item).removeprefix('pytest.mark.') for item in items]
    return marks


def unguarded_imports(tree: ast.Module) -> set[str]:
    """Optional dependencies that the module imports without `pytest.importorskip`."""
    imported, guarded = set(), set()
    for node in tree.body:
        if isinstance(node, ast.Import):
            imported |= {alias.name.split('.')[0] for alias in node.names}
        elif isinstance(node, ast.ImportFrom):
            imported.add((node.module or '').split('.')[0])
        elif isinstance(getattr(node, 'value', None), ast.Call):
            if dotted(node.value) == 'pytest.importorskip':
                guarded.add(node.value.args[0].value)
    return (imported & OPTIONAL) - guarded


def assertion_count(test: ast.AST) -> int:
    """Number of checks in a test function that can fail."""
    count = 0
    for node in ast.walk(test):
        if isinstance(node, ast.Assert):
            count += 1
        elif isinstance(node, ast.Call):
            name = dotted(node)
            if name in ('pytest.raises', 'pytest.warns'):
                count += 1 + any(keyword.arg == 'match' for keyword in node.keywords)
            elif name == 'pytest.fail' or name.split('.')[-1].startswith('assert_'):
                count += 1
    return count


def is_weak(check: ast.expr) -> bool:
    """True for `x is None`, `x is not None`, `x > 0`, `len(x) > 0` and `isinstance(x, T)`."""
    if isinstance(check, ast.Call):
        return dotted(check) == 'isinstance'
    if not isinstance(check, ast.Compare) or not isinstance(check.comparators[0], ast.Constant):
        return False
    operator, value = check.ops[0], check.comparators[0].value
    return (isinstance(operator, ast.Is | ast.IsNot) and value is None) or (
        isinstance(operator, ast.Gt) and value == 0
    )


def compares_float_literal(test: ast.AST) -> bool:
    """True when `==` stands next to a float literal other than 0.0, of either sign."""
    for node in ast.walk(test):
        if isinstance(node, ast.Compare):
            sides = [node.left, *node.comparators]
            for operator, *pair in zip(node.ops, sides, sides[1:]):
                values = [s.operand if isinstance(s, ast.UnaryOp) else s for s in pair]
                floats = [v.value for v in values if isinstance(v, ast.Constant)]
                if isinstance(operator, ast.Eq) and any(isinstance(f, float) and f for f in floats):
                    return True
    return False


def violations(source: str) -> list[tuple[str, str]]:
    """Each broken rule of one test file, with the name of the test or import that breaks it."""
    tree, found = ast.parse(source), []
    if TIERS.isdisjoint(module_marks(tree)):
        found.append(('missing_module_pytestmark', 'module'))
    found += [('missing_importorskip', name) for name in sorted(unguarded_imports(tree))]
    scopes = [tree, *(node for node in tree.body if isinstance(node, ast.ClassDef))]
    for test in (node for scope in scopes for node in scope.body):
        if not isinstance(test, ast.FunctionDef) or not test.name.startswith('test_'):
            continue
        count = assertion_count(test)
        asserts = (node.test for node in ast.walk(test) if isinstance(node, ast.Assert))
        broken = {
            'missing_docstring': ast.get_docstring(test) is None,
            'no_assertions': count == 0,
            'single_assert': count == 1,
            'weak_assert': count == 1 and any(map(is_weak, asserts)),
            'float_eq_literal': compares_float_literal(test),
        }
        found += [(rule, test.name) for rule, is_broken in broken.items() if is_broken]
    return found


def main() -> int:
    """Run the check or write the baseline; return the exit status."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check', action='store_true', help='fail when a count is above the baseline')
    mode.add_argument('--baseline', action='store_true', help='write the present counts')
    parser.add_argument('--tests', type=Path, default=TESTS, help='test folder')
    parser.add_argument('--baseline-file', type=Path, default=BASELINE, help='stored counts')
    parser.add_argument('--base-file', type=Path, help='stored counts of the base branch')
    args = parser.parse_args()

    files, found = sorted(args.tests.rglob('test_*.py')), defaultdict(list)
    if not any('def test_' in path.read_text() for path in files):
        parser.error(f'no test file with a test in {args.tests}')
    for path in files:
        for rule, name in violations(path.read_text()):
            found[rule].append(f'{path.relative_to(args.tests.parent)}::{name}')
    stored = json.loads(args.baseline_file.read_text()) if args.baseline_file.exists() else None
    base = json.loads(args.base_file.read_text()) if args.base_file else stored
    raised = []
    for rule in sorted({*found, *(stored or {})}):
        limit = 0 if stored is None else stored.get(rule, 0)
        print(f'{rule:28} {len(found[rule]):4} (baseline {limit})')
        if len(found[rule]) > limit:
            raised += [f'  {rule}: {where}' for where in found[rule]]
        if stored and limit > base.get(rule, 0):
            raised.append(f'  {rule}: stored count {limit}, base branch {base.get(rule, 0)}')
    if raised and not (args.baseline and stored is None):
        print('Above the baseline:', *raised, sep='\n')
        return 1
    if args.baseline:
        counts = {rule: len(found[rule]) for rule in sorted(found) if found[rule]}
        args.baseline_file.write_text(json.dumps(counts, indent=2) + '\n')
    return 0


if __name__ == '__main__':
    sys.exit(main())
