# Testing suite

[![Coverage](https://gist.githubusercontent.com/nichollsh/59f094e7d22cd6af9a1cb3ea665b4260/raw/covbadge.svg)](https://github.com/FormingWorlds/VULCAN/actions/workflows/nightly.yml)
[![Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/VULCAN/tests.yaml?branch=main&label=Tests)](https://github.com/FormingWorlds/VULCAN/actions/workflows/tests.yaml)
[![tests](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/FormingWorlds/VULCAN/badges/tests-total.json)](https://proteus-framework.org/testing)
[![unit tests](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/FormingWorlds/VULCAN/badges/tests-unit.json)](https://proteus-framework.org/testing)
[![integration tests](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/FormingWorlds/VULCAN/badges/tests-integration.json)](https://proteus-framework.org/testing)

The badge row above shows, left to right, the fraction of the code that the unit, smoke and integration tests run, the status of the `Tests` workflow on `main`, and the live counts of total, unit, and integration tests. The coverage badge comes from the nightly workflow on `main`, the status badge from the workflow that runs on each pull request; the three count badges read `tests-{total,unit,integration}.json` on the repository's `badges` branch, which a workflow writes whenever a push to `main` changes the tests, the `src/vulcan` package, `pyproject.toml`, or the badge tooling, and on manual dispatch.

Tests verify that the code keeps doing what was written. A passing suite confirms that a recent change has not perturbed locked behaviour; it is a regression net, not a proof of physical correctness, which is judged separately against data and published references.

## Markers

VULCAN registers six pytest markers under `[tool.pytest.ini_options]` in `pyproject.toml`, with `--strict-markers` enforced:

- `unit` (time limit 30 s per test): fast, isolated checks, such as the transport terms on a small grid and the output of the logger.
- `smoke` (60 s): the real FastChem executable and one real step of the solver on 10 layers, for each transport option (`test_op_smoke.py`), and a whole run of one step (`test_vulcan_smoke.py`). The tests in `test_network_start.py` have 120 s each because the first run compiles the sulfur network.
- `integration` (300 s): whole model runs: on a coarse grid, to the steady state or to a step limit (`test_integration_quick.py`), and with the default configuration, where the test checks the output files and not the convergence (`test_integration.py`); also the comparison of processes with different hash seeds (`test_hash_seed.py`).
- `slow` (3600 s): 12 runs of whole columns until their steady state (`test_column_runs.py`), and 2 tests with a real AGNI (`test_agni_run.py`), which compiles on its first call to Julia: the set-up of an atmosphere, and the saturation pressures in `thermo/saturation/`. The second test needs `AGNI_SATURATION`, the folder of the version that wrote the tables. `VULCAN_TEST_JOBS=4` runs 4 columns at the same time; with `VULCAN_COLUMN_RUNS=<folder>` the output files stay in that folder, and the next call of pytest reads them instead of running the columns again.
- `physics_invariant`: a test that asserts a physical invariant (conservation, positivity, boundedness, monotonicity, symmetry).
- `reference_pinned`: a test that pins behaviour against a published benchmark, an analytical limit or an independent implementation, with the source in its docstring; the [Validation](../Validation/index.md) tab lists these cases.

Each test file starts with one tier marker and its time limit, so each test belongs to exactly one tier. The time limit stops a test that hangs; it is no target. A file whose tests need two tiers is split.

Two checks run on each pull request:

- `bash tools/validate_test_structure.sh` fails when a test file does not have exactly one tier with its time limit. When pytest collects the tests, `tests/conftest.py` checks the same for each test, with the markers of its class and its parameters.
- `python tools/check_test_quality.py --check` reads the source of each function `test_*` at the top level of a test file or directly in a class, without running it. It counts 5 weak spots: a missing docstring, no assertion, only one assertion, one assertion that almost any result passes (such as `x is not None`), and `==` next to a decimal number. For each file it also checks the tier marker and the import of `hypothesis`. It does not read `async` tests and classes inside a class, and it cannot tell whether an assertion is the right one. It fails when a count is above `tools/test_quality_baseline.json`; a pull request cannot raise the stored counts above those of `main`. After you repair old findings, `--baseline` stores the lower counts.

## Running tests by marker

```console
pytest -m unit
pytest -m smoke         # needs FastChem: make in fastchem_vulcan/
pytest -m integration   # needs FastChem
pytest                  # full suite
```

The test of the default configuration (`integration`) deletes and writes `output/` again: save your results first.

`pytest --collect-only -m <marker>` reports the live count and runs no test.

## When the tests run

Each pull request to `main` that is no draft runs the unit and smoke tiers on Python 3.11, 3.12 and 3.13 (`tests.yaml`), with a limit of 10 minutes, and on Python 3.11 also the integration tests without the run of the default configuration. The nightly workflow (`nightly.yml`) runs the unit, smoke and integration tiers on Python 3.11 and 3.13, and the slow tier on Python 3.13 in 2 jobs. The first one runs the columns. The second one builds SOCRATES and AGNI at the commits that PROTEUS uses, and it fails unless both tests with the real AGNI pass. Keep `SOCRATES_REF` and `AGNI_REF` in `nightly.yml` at the revisions in `pyproject.toml` on the `main` branch of PROTEUS. `AGNI_SATURATION_REF` is the version that wrote the saturation tables. Both workflows use Linux only.

## Coverage

Coverage is the fraction of the statements and branches of `src/vulcan` that the tests run; the generated file `chem_funs.py` is not counted. It shows code that no test runs. It does not show that the code is right.

`pyproject.toml` holds 2 lower limits: `[tool.coverage.report]` for the unit, smoke and integration tiers and `[tool.vulcan.coverage_fast]` for the unit and smoke tiers. A run below its limit fails. A limit can rise up to 90 %, and `tools/check_coverage_floor.py` refuses a pull request that lowers one.

The count leaves out 301 of the 3,937 statements, because no supported configuration reaches them: the upwind scheme for the molecular diffusion, which VULCAN refuses at the start, a solver with every species fixed at the bottom, and 2 older functions that nothing calls. `pyproject.toml` lists them under `exclude_lines` with the reason for each, and `tests/test_unreachable_code.py` checks that nothing outside this code calls them and that neither another line of these files nor a whole file is left out. Without them the unit, smoke and integration tiers cover 73.9 % (version 26.12.02); with them, 69.6 %.

## Public categories

The public badges collapse `smoke + integration + slow` into a single "integration tests" category, because a four-way split is confusing to non-developer readers. The "tests" badge counts the tests that `pytest -m "not skip"` selects and is the sum of the two sub-categories, because each test has one tier.

## Prerequisites

Install the development extra:

```console
pip install -e ".[develop]"
```

## Canonical specification

The central test-count dashboard for the ecosystem is at <https://proteus-framework.org/testing>. The full PROTEUS Ecosystem Testing Standard is documented at <https://proteus-framework.org/PROTEUS/Explanations/ecosystem_testing_standard/>.
