# VULCAN test instructions

<!-- fwl-tests-core:begin sha256=0d210e346c572a96 -->
## Test rules shared by the PROTEUS ecosystem

Each test file starts with a module-level tier marker and a timeout. CI selects tests by marker, so a file without one runs in no CI job; the timeout stops a hang, it is not a target.

```python
pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]
```

| tier | what it tests | timeout |
|---|---|---|
| `unit` | Python logic with the heavy physics mocked; aim for < 100 ms | 30 s |
| `smoke` | the real binaries or solvers, one step, low resolution | 60 s |
| `integration` | several modules coupled | 300 s |
| `slow` | full physics validation | 3600 s |

Each test carries exactly one tier marker, so that the tier filters select it in the one CI job meant for it; a function marker for a second tier breaks that. Split a file whose tests need different tiers. `skip` excludes a test from every CI job.

Every new test covers an edge case (a boundary value, an empty input, an extreme physical parameter), exercises the error contract (a documented exception with the check that no side effect ran, a guard, a clamp, or the limit input of the formula), and asserts values that do not follow trivially from the implementation. A pinned value of 1 that every exponent reproduces checks nothing.

`python tools/check_test_quality.py --check` fails when the count of any rule rises above `tools/test_quality_baseline.json`; the offenders it prints are the first few of that rule in the tree, not necessarily yours. The rules: a file without a tier marker, a test without a docstring, a test with one assertion or none, a weak assertion as the only one (`is None`, `is not None`, `> 0`, `len(...) > 0`, `isinstance`), `==` next to a non-zero float literal, and an optional dependency imported without `pytest.importorskip`. `bash tools/validate_test_structure.sh` runs the repository's own structure check; the repository part of this file says what it checks.

Physics tests carry markers so their coverage is tracked apart from line coverage:
- `@pytest.mark.physics_invariant` on each test function that asserts a conservation law, a bound (T > 0, fractions in [0, 1]), a monotonicity or symmetry, or a pinned value with a discrimination guard. The marker goes on the function, not the module: structural tests in the same file do not carry it.
- `@pytest.mark.reference_pinned` (together with `physics_invariant`) on a test that pins a published benchmark, an analytical limit or a cross-implementation result; cite the paper, table or figure in the docstring.
- A discrimination guard asserts that the most plausible wrong formula (a missing factor, a swapped exponent, the wrong unit) gives a result outside the tolerance of the pinned value.

Floats: compare with `pytest.approx` or `np.testing.assert_allclose` and a tolerance you can justify from the method, not the one that makes the test pass.

Mocks: mock at the narrowest scope (the one external call), and return physically plausible values, so the code under test runs its real branches. Set random seeds and write files only under `tmp_path`.

A module-level constant read from an environment variable at import time does not change with `monkeypatch.setenv`; patch the constant with `monkeypatch.setattr`.
<!-- fwl-tests-core:end -->

## VULCAN specifics

The smoke tests in `test_network_start.py` have 120 s each because the first run compiles the sulfur network. The other smoke tests have 60 s each.

Both checks run on every pull request. `bash tools/validate_test_structure.sh` checks that each test file has one module-level tier marker with the time limit of that tier, and that no function has a tier marker of its own; `tests/conftest.py` checks the markers of every collected test and stops pytest on a wrong tier or limit. `python tools/check_test_quality.py --check` prints every offender of a rule whose count is above the baseline; after you repair old findings, `--baseline` stores the lower counts and refuses higher ones.

Test files by tier: unit `test_make_chem_funs.py` (the network files in `thermo/` and their rates), `test_op.py` (rate reading, the solvers, the integration loop, climate updates), `test_build_atm.py` (saturation, viscosity, boundary files), `test_linear_solve.py` (the linear system of a step), `test_time_step_properties.py` (a time step for random input, with Hypothesis), `test_climate.py`, `test_climate_properties.py` (the gases handed to a climate model, with Hypothesis), `test_agni.py`, `test_vulcan.py`, `test_netcdf.py`, `test_plot.py`, `test_logging.py`, `test_imports.py`, `test_unreachable_code.py`, `test_check_coverage_floor.py`, `test_check_test_quality.py`, `test_moldiff_long_runs.py` (stored data), `test_water_hold.py` (columns with held water) and `test_water_hold_properties.py` (Hypothesis); smoke `test_fastchem.py`, `test_network_start.py` (one step of a run with the 2025 sulfur network), `test_op_smoke.py` (one real step for each transport option) and `test_vulcan_smoke.py` (runs of a few steps); integration `test_integration.py`, `test_integration_quick.py` and `test_hash_seed.py`; slow `test_column_runs.py` (whole columns until their steady state, started through `column_run.py`) and `test_agni_run.py`, which runs only where Julia starts through juliacall. Markers registered in `pyproject.toml`: `unit`, `smoke`, `integration`, `slow`, `physics_invariant`, `reference_pinned`; pytest runs with `--strict-markers`, so a new marker is registered there first. CI runs the unit and smoke tiers on every pull request (`tests.yaml`) and every tier each night (`nightly.yml`), so run `pytest -m integration` yourself before you push a change of the solver. The coverage is measured on Python 3.13 only, because on 3.12 the coverage tracer makes the model runs about 10 times slower. The floors in `pyproject.toml` (`[tool.coverage.report]`, `[tool.vulcan.coverage_fast]`) never fall; code that no configuration reaches is listed there under `exclude_lines` with its reason, and `test_unreachable_code.py` checks it. Run one pytest process at a time in a checkout: each one writes `src/vulcan/chem_funs.py` again when it starts.

The smoke and integration tests need the FastChem executable (`make` in `fastchem_vulcan/`) and need no data outside the repository. `test_integration_quick.py` writes to `tmp_path`; `test_integration.py` runs the default configuration with `save_type = ['netcdf', 'pickle']`, which deletes and recreates `output/` of the repository (`clean_output = True`) and writes its results there. `tests/conftest.py` holds 1 fixture, `plot_of_run`, which a test takes in place of `validation_plot` when round-off changes the values of its plot from one computer to another. It also defaults `OMP_NUM_THREADS` to 1, selects the Agg backend and generates `chem_funs.py` in `pytest_configure`; all other fixtures are in the test files. The tests that take the `validation_plot` fixture need `proteus-mpl` from the develop extra.

`docs/Validation/` lists the cases that compare VULCAN with an independent result; a new `reference_pinned` test gets a subsection there with its reference, tolerance, test id and command.
