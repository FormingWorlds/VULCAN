# Testing suite

[![Coverage](https://gist.githubusercontent.com/nichollsh/59f094e7d22cd6af9a1cb3ea665b4260/raw/covbadge.svg)](https://github.com/FormingWorlds/VULCAN/actions/workflows/nightly.yml)
[![Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/VULCAN/tests.yaml?branch=main&label=Tests)](https://github.com/FormingWorlds/VULCAN/actions/workflows/tests.yaml)
[![tests](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/FormingWorlds/VULCAN/badges/tests-total.json)](https://proteus-framework.org/testing)
[![unit tests](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/FormingWorlds/VULCAN/badges/tests-unit.json)](https://proteus-framework.org/testing)
[![integration tests](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/FormingWorlds/VULCAN/badges/tests-integration.json)](https://proteus-framework.org/testing)

This page explains how the tests of VULCAN are sorted, how to run them and how much of the code they run. Tests verify that the code keeps doing what was written. A passing suite confirms that a recent change has not perturbed locked behaviour; it is a regression net, not a proof of physical correctness, which is judged separately against data and published references ([Validation](../Validation/index.md)).

The badges show, from left to right, the fraction of the code that the unit, smoke and integration tests run, the status of the workflow `CI Test Suite for VULCAN` on `main`, and the counts of all, unit and integration tests.

## Markers

VULCAN registers six pytest markers under `[tool.pytest.ini_options]` in `pyproject.toml`, with `--strict-markers` enforced:

- `unit` (time limit 30 s per test): fast, isolated checks, such as the transport terms on a small grid, the reaction rates and the data of the gases.
- `smoke` (60 s): the real FastChem executable and single steps of the solver on 10 layers, with several transport options (`test_op_smoke.py`), and whole runs of a few steps (`test_vulcan_smoke.py`). The tests in `test_network_start.py` have 120 s each because the first run compiles the sulfur network.
- `integration` (300 s): whole model runs: on a coarse grid, to the steady state or to a step limit (`test_integration_quick.py`), and with the default configuration, where the test checks the output files and not the convergence (`test_integration.py`); also the comparison of processes with different hash seeds (`test_hash_seed.py`).
- `slow` (3600 s): the set-up of a real AGNI atmosphere (`test_agni_run.py`), which compiles AGNI on its first call to Julia.
- `physics_invariant`: a test that asserts a physical invariant (conservation, positivity, boundedness, monotonicity, symmetry).
- `reference_pinned`: a test that pins behaviour against a published benchmark, an analytical limit or an independent implementation, with the source in its docstring; the [Validation](../Validation/index.md) tab lists these cases.

Each test file starts with one tier marker and its time limit, so each test belongs to exactly one tier. The time limit stops a test that hangs; it is no target. A file whose tests need two tiers is split.

Two checks run on each pull request:

- `bash tools/validate_test_structure.sh` fails when a test file does not have exactly one tier with its time limit. When pytest collects the tests, `tests/conftest.py` checks the same for each test, with the markers of its class and its parameters.
- `python tools/check_test_quality.py --check` reads the source of each function `test_*` at the top level of a test file or directly in a class, without running it. It counts 5 weak spots: a missing docstring, no assertion, only one assertion, one assertion that almost any result passes (such as `x is not None`), and `==` next to a decimal number other than 0.0. For each file it also checks the tier marker and the import of `hypothesis`. It does not read `async` tests and classes inside a class, and it cannot tell whether an assertion is the right one. It fails when a count is above `tools/test_quality_baseline.json`; a pull request cannot raise the stored counts above those of `main`. After you repair old findings, `--baseline` stores the lower counts.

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

Each pull request to `main` that is no draft, each push to `main` and each manual start runs the unit and smoke tiers on Python 3.11, 3.12 and 3.13 (`tests.yaml`), with a limit of 10 minutes, and on Python 3.11 also the integration tests without the run of the default configuration. The nightly workflow (`nightly.yml`) runs the unit, smoke and integration tiers on Python 3.11 and 3.13, and the slow tier on Python 3.13 in a job that first builds SOCRATES and AGNI. `SOCRATES_REF` and `AGNI_REF` in `nightly.yml` are the commits that `pyproject.toml` on the `main` branch of PROTEUS pins; change them when the pins of PROTEUS change. That job fails when the test of the real AGNI does not pass, also when it is skipped. Both workflows use Linux only.

## Coverage

Coverage is the fraction of the statements and branches of `src/vulcan` that the tests run; the generated file `chem_funs.py` is not counted. It shows code that no test runs. It does not show that the code is right.

`pyproject.toml` holds 2 lower limits: `[tool.coverage.report]` for the unit, smoke and integration tiers and `[tool.vulcan.coverage_fast]` for the unit and smoke tiers. A run below its limit fails. Both limits are 90 %, the highest value that they can have, and `tools/check_coverage_floor.py` refuses a pull request that lowers one.

The count leaves out 306 of the 4,134 statements, because no supported configuration reaches them:

- the upwind scheme for the molecular diffusion, which VULCAN refuses at the start,
- a solver with every species fixed at the bottom, and
- 2 older functions that nothing calls.

`pyproject.toml` lists them under `exclude_lines` with the reason for each. `tests/test_unreachable_code.py` checks in `src/vulcan` that nothing outside this code calls them, and that neither another line of these files nor a whole file is left out. The unit, smoke and integration tiers cover 92 % of the counted code. With the 306 statements in the count it would be 86 %.

## Public categories

The public badges collapse `smoke + integration + slow` into a single "integration tests" category, because a four-way split is confusing to non-developer readers. The "tests" badge counts the tests that `pytest -m "not skip"` selects and is the sum of the two sub-categories, because each test has one tier.

The coverage badge comes from the nightly workflow on `main`, the status badge from the workflow that runs on each pull request. The 3 count badges read `tests-{total,unit,integration}.json` on the `badges` branch of the repository. A workflow writes these files when it is started by hand, and when a push to `main` changes the tests, the `src/vulcan` package, `pyproject.toml` or the badge tooling.

## Prerequisites

Install the development extra:

```console
pip install -e ".[develop]"
```

## Canonical specification

The central test-count dashboard for the ecosystem is at <https://proteus-framework.org/testing>. The full PROTEUS Ecosystem Testing Standard is documented at <https://proteus-framework.org/PROTEUS/Explanations/ecosystem_testing_standard/>.
