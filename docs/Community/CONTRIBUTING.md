# Contributing guidelines

This page provides an overview on contributing to VULCAN, which is one of the modules of the PROTEUS ecosystem.
Anyone who makes a Pull Request to the `main` branch should read this document *fully* first.

## Licensing and credit

PROTEUS and its submodules are *free* software and also *open source* software. Roughly, this means that the users have the freedom to run, copy, distribute, study, change and improve the software. The term "free software" is a matter of liberty, not price or monetary value [[ref]](https://www.gnu.org/philosophy/free-sw.html).

The principle purpose of PROTEUS is to generate data to make scientific conclusions and write papers. It is generally expected that the primary author of a paper is the person who contributed the most work to that project. We ask that:

1. authorship is offered to the Contributors to PROTEUS based on the relevance of their work in a paper,
2. appropriate credit is provided in the Acknowledgements section of the paper,
3. the Maintainers are made aware of when PROTEUS results are used in a scientific paper.

A suggested acknowledgement is:
> We thank the people who have contributed to PROTEUS and its broader ecosystem for their support and enabling the scientific outputs of this paper. PROTEUS (version XX.XX.XX) may be found online at https://github.com/FormingWorlds

<b>
In summary:

* you generally own all of the code you write and material you create,
* you give irrevocable permission for the code to be used under the license when distributed,
* you are requested to offer authorship and give credit in papers as appropriate.
</b>

PROTEUS would not exist without the efforts of the wider community. Contributions from research scientists, software developers, students, and many others have made development of the current framework possible. Thank you for your interest in contributing to VULCAN and PROTEUS, and the immense task of simulating the lifetimes of entire planets and stars.

"Alone we can do so little; together we can do so much." - Helen Keller

## How do I contribute?

Contributing to VULCAN is relatively straightforward. We use Git to manage the source code, and GitHub to host it online. Here is a simple workflow:

1. Download the code and make sure that it runs on your machine
2. Create a new 'branch' called `MY_BRANCH` using Git: `git checkout -b MY_BRANCH`
3. Make changes to the code as you so desire
4. Add these changes to the repository: `git add .`
5. Commit these changes with a message: `git commit -m MESSAGE`
6. Push these changes to GitHub: `git push -u origin MY_BRANCH`
7. When you've got a neat set of changes, make a 'pull request' on GitHub [here](https://github.com/FormingWorlds/VULCAN/pulls). This makes you a Contributor to the project.
8. One of the Maintainers of the project will review the request.
9. When ready, the changes will be merged into the `main` branch and are made live!

A series of 'hooks' will check the syntax and validity of your code when committing. With a significant number of people contributing to the codebase, automatic checks are important for preventing programming errors, bugs, stylistic problems, and large files from being committed to the repositories [[ref]](https://en.wikipedia.org/wiki/Lint_(software)).

Currently, the Maintainers of the code are: Harrison Nicholls and Tim Lichtenberg.

## Development rules

### Versioning

VULCAN needs Python 3.11 or later. The automatic tests run on Python 3.11, 3.12 and 3.13.
We also target Linux and MacOS as the *only* supported operating systems. Windows and BSD are not supported.

The version of VULCAN is defined using calendar versioning in the format `YY.MM.DD`. It stands in `src/vulcan/__init__.py`, `pyproject.toml` and `CITATION.cff`, and `bump-my-version` changes all 3 files (see [Making a release](#making-a-release)).

### Code style

1. Variables should be written in lowercase with underscores: `example_variable`.
2. Functions should be written in lowercase with underscores: `example_function()`.
3. Constants should be written in block capitals: `CONSTANT_VALUE`.
4. Lines of code should avoid being longer than 96 characters where possible
5. Functions should include a docstring where possible, describing the function's purpose and parameters.
6. Indentation deeper than 3 levels should be avoided.

### Large files, output, and input data

Large files should **not** be committed to the repository. This means that model results, plots, and files you create during analysis should not be staged and committed to an online branch. The plots of the validation tests in `docs/assets/validation/` are the exception. Including these (even accidentally) in the repository will make Git operations sluggish and make version control tricky, as Git is only meant for managing text (e.g. code) files.

You can make files/folders invisible to Git by prepending `nogit_` to their names. For example, anything in a folder called `nogit_analysis/` will be ignored by Git. Large files could then be safely placed in this folder. Model outputs are generated in the `output/` folder, which is also ignored by Git.

The input data of VULCAN are part of the repository: the reaction networks, the thermodynamic data and the cross sections in `thermo/`, and the temperature profiles, stellar spectra and boundary conditions in `atm/`. Name the source of new data in the header of the file.

### Linting

Linting is a term for static code analysis to flag programming errors,
bugs, stylistic errors and suspicious constructs [[ref]](https://en.wikipedia.org/wiki/Lint_(software)).

VULCAN uses [`ruff`](https://astral.sh/ruff) for linting. The linting [rules](https://docs.astral.sh/ruff/rules/) are defined in [`pyproject.toml`](https://github.com/FormingWorlds/VULCAN/blob/main/pyproject.toml). This check runs automatically via a Github Action: [code style](https://github.com/FormingWorlds/VULCAN/blob/main/.github/workflows/code-style.yaml).

With the option `--fix`, it can also fix some issues for you:

```console
ruff check . --fix
```

You can also use [pre-commit](https://pre-commit.com/#usage) to automatically run `ruff` on every commit, e.g.:

```console
pre-commit install
```

### Running tests

VULCAN uses [pytest](https://docs.pytest.org/en/latest/) to run the tests on the code. Tests are important for ensuring that the code behaves as expected, and for finding bugs/errors as soon as they arise. You can read more about software testing in general [here](https://www.geeksforgeeks.org/software-testing/software-testing-basics/).

Our tests are run automatically via a Github Action. You can also run the tests for yourself. This command leaves out the model runs that take minutes and the test that needs AGNI; [Testing](../Explanations/testing.md) explains the tiers:

```console
pytest -m "unit or smoke"
```

Or to run a specific test containing a keyword:

```console
pytest -k keyword
```

To check the 'coverage' of the tests:

```console
coverage run -m pytest -m "not slow"
coverage report  # to output to terminal
coverage html    # to generate html report
```

The 'coverage' of the tests describes the fraction of the code which is executed while tests are being run. However, care should also be taken to ensure that the *output* of the tests meets expectations.

The test files are located in the `tests/` folder. The pytest library runs each function whose name starts with `test_`, in the files `test_*.py` of this folder. A test fails if the function raises an error or fails an assertion.

### Building the documentation

The documentation is written in [Markdown](https://www.markdownguide.org/basic-syntax/) and generated using [Zensical](https://zensical.org/docs/get-started/). Zensical is fully compatible with a `mkdocs.yml` configuration file, which we use for the build process.

To build the documentation for yourself:

```console
pip install -e '.[docs]'
zensical serve
```

This will build the website from the Markdown files and serve it on a local server. You can view documentation while you edit by copy-pasting the displayed URL into your browser (e.g., `http://127.0.0.1:8000`).

You can find the documentation source in the [docs](https://github.com/FormingWorlds/VULCAN/tree/main/docs) directory.
If you are adding new pages, make sure to update the listing in the [`mkdocs.yml`](https://github.com/FormingWorlds/VULCAN/blob/main/mkdocs.yml) under the `nav` entry.

The documentation is hosted on the [PROTEUS website](https://proteus-framework.org/VULCAN/).

### Making a release

The versioning scheme we use is [CalVer](https://calver.org/), in the format `YY.MM.DD`, without a leading 'v'. This means that releases are made based on the date of the release.

1. Bump the version (`release`/`patch`) as needed

```console
bump-my-version bump release
# 24.08.12
```

2. Commit and push your changes.

3. Make a new [release](https://github.com/FormingWorlds/VULCAN/releases). Make sure to set the tag to the specified version, e.g. `24.08.12`.

4. The [upload to pypi](https://pypi.org/project/fwl-vulcan) is triggered when a release is published and handled by [this workflow](https://github.com/FormingWorlds/VULCAN/actions/workflows/publish.yaml).
