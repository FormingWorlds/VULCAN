from __future__ import annotations

import os

os.environ.setdefault('OMP_NUM_THREADS', '1')

import matplotlib  # noqa: E402
import pytest  # noqa: E402

matplotlib.use('Agg')  # tests never open GUI windows


LIMITS = {'unit': 30, 'smoke': 60, 'integration': 300, 'slow': 3600}  # [s], for each tier


@pytest.fixture
def plot_of_run(request):
    """`validation_plot` for values that round-off changes from one computer to another.

    `--validation-plots` writes the pair. Without it the figure is drawn in memory and the
    committed pair must exist, but its values are not compared: `validation_plot` allows a change
    of 1e-6.
    """
    if request.config.getoption('validation_plots', default=None) is not None:
        return request.getfixturevalue('validation_plot')

    def check(figure, name):
        import matplotlib.pyplot as plt

        before = set(plt.get_fignums())
        try:
            figure().canvas.draw()
        finally:
            for number in set(plt.get_fignums()) - before:
                plt.close(number)
        for file in (f'{name}.svg', f'{name}_dark.svg'):
            assert (request.config.rootpath / 'docs/assets/validation' / file).is_file()

    return check


@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(items):
    """Refuse a test that has not one tier, or another time limit than that of its tier.

    This reads the markers that pytest applies, from the module, the class, the function and
    the parameters. `tools/validate_test_structure.sh` checks the layout of the files only.
    """
    for item in items:
        tiers = [mark.name for mark in item.iter_markers() if mark.name in LIMITS]
        limits = [(mark.args, mark.kwargs) for mark in item.iter_markers('timeout')]
        seconds = LIMITS[tiers[0]] if len(tiers) == 1 else None
        if tiers == ['smoke'] and item.path.name == 'test_network_start.py':
            seconds = 120
        if seconds is None or limits != [((seconds,), {})]:
            raise pytest.UsageError(f'{item.nodeid}: tiers {tiers}, time limits {limits}')


def pytest_configure(config):
    """Generate chem_funs.py for the default network before any test module is collected.

    `vulcan.op`, `vulcan.build_atm` and `vulcan.store` import the generated module at
    import time, so it must exist before test modules that import them are collected (a
    fresh checkout, as in CI, does not have it).

    It is regenerated even if present: the argument order of the generated rate functions
    depends on the per-process string hash seed, so a file written by another process can
    disagree with one regenerated later in this process (e.g. by the integration test).
    Code already bound to the old `chemdf` would then call the new rate functions with
    arguments in the wrong order. Generating it here keeps every regeneration in this
    session identical. Generation takes a few seconds.
    """
    from vulcan import Config
    from vulcan.make_chem_funs import make_all

    make_all(Config())
