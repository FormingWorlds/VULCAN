#!/usr/bin/env bash
# Check that each test file belongs to one tier and has the time limit of that tier:
#
#     pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]
#
# and that no function in it has a tier marker of its own.
# Usage, from the repository root: bash tools/validate_test_structure.sh [test folder]
set -euo pipefail

python3 - "${1:-tests}" <<'PY'
import ast
import re
import sys
from pathlib import Path

LIMITS = {'unit': 30, 'smoke': 60, 'integration': 300, 'slow': 3600}  # [s]
TIER = re.compile(rf'pytest\.mark\.({"|".join(LIMITS)})\b')

files, errors = sorted(Path(sys.argv[1]).rglob('test_*.py')), []
for path in files:
    tree = ast.parse(path.read_text())
    marks = ''.join(
        ast.unparse(node.value)
        for node in tree.body
        if isinstance(node, ast.Assign) and ast.unparse(node.targets[0]) == 'pytestmark'
    )
    tiers, limits = TIER.findall(marks), re.findall(r'pytest\.mark\.timeout\((\d+)\)', marks)
    if len(tiers) != 1:
        errors.append(f'{path}: {len(tiers)} tier markers in the module-level pytestmark, not 1')
    elif limits != [str(LIMITS[tiers[0]])]:
        errors.append(f'{path}: a {tiers[0]} file has the time limit {LIMITS[tiers[0]]} s, not {limits}')
    for node in ast.walk(tree):
        decorators = getattr(node, 'decorator_list', [])
        names = (sub for d in decorators for sub in ast.walk(d) if isinstance(sub, ast.Attribute))
        if any(TIER.match(ast.unparse(name)) for name in names):
            errors.append(f'{path}:{node.lineno}: {node.name} has a tier marker of its own')
if not files:
    errors.append(f'no test file in {sys.argv[1]}')
print(*errors or [f'{len(files)} test files: one tier and its time limit each'], sep='\n')
sys.exit(bool(errors))
PY
