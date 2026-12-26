"""When a run counts as steady: the window that the test looks back on, and its limits."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip('hypothesis')
from hypothesis import example, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

from vulcan import Config, op, store  # noqa: E402

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

EVEN = np.linspace(0.005, 1.0, 200)  # times of the steps, as fractions of the run
STALLED = np.r_[np.linspace(0.004, 0.5, 125), np.linspace(0.996, 1.0, 501)]
COLD_COLUMN = Path(__file__).parent / 'validation/data/cold_column_sulfur.npz'
RUN_TIMES = np.array([0.01, 0.03, 0.12, 0.6, 1.0, 2.0])  # in relaxation times of the gas


def _conv(times, ratio, climate_count=0, light=0.0, slow_mixing=1e7, **options):
    """Ask `Integration.conv` about a gas with the mixing ratio `ratio` at `times` [s], in H2.

    `slow_mixing` is the Kzz of the upper layers [cm2 s-1], 1e10 cm2 times the relaxed limit of
    the slope between its bounds of 1e-10 and 1e-8 s-1. The measures start as 0.3 and 0.2 s-1.
    """
    cfg = Config()
    cfg.nz = 3
    for name, value in options.items():
        assert hasattr(cfg, name), name
        setattr(cfg, name, value)
    var, atm, para = store.Variables(cfg), store.AtmData(cfg), store.Parameters(cfg)
    atm.n_0[:] = 1e12, 1e11, 1e10  # [cm-3]
    atm.Hp[:], atm.Kzz[:] = 1e6, (1e7, slow_mixing)  # [cm], [cm2 s-1]
    var.longdy, var.longdydt = 0.3, 0.2
    ratio = np.reshape(ratio, (-1, 1))
    ymix = np.zeros((len(times), *var.ymix.shape))
    ymix[:, :, op.species.index('CO')] = ratio
    ymix[:, :, op.species.index('H2')] = 1 - ratio
    var.y_time, var.t_time = list(ymix * atm.n_0[:, None]), list(times)
    var.y, var.ymix, var.t = var.y_time[-1], ymix[-1], times[-1]
    var.aflux_change, para.count, para.climate_count = light, len(times), climate_count
    steady = op.Integration(op.Ros2(cfg), None, cfg).conv(var, para, atm)
    return SimpleNamespace(steady=steady, change=var.longdy, slope=var.longdydt)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_a_relaxing_gas_is_steady_when_the_last_half_of_the_run_says_so(validation_plot):
    """A gas that falls as exp(-t/tau) changes by exp(t/(2 tau)) - 1 over the last half of a run.

    Reference: Tsai et al. (2017), https://doi.org/10.3847/1538-4365/228/2/20, Eqs. 10 and 11,
    with the window from half of the time to its end; both runs have a step at half of it.
    The last 500 steps of the stalled run cover 0.4 % of its time and give 0.4 % at t = tau.
    A run without a step at half of the time has a longer window, from the step before it.
    """
    law, stalled_law = np.expm1(RUN_TIMES / 2), np.expm1(0.004 * RUN_TIMES)
    assert np.all(stalled_law < 0.01 * law)
    measured = {}
    # the strict pair of limits decides at 1e5 s, the relaxed pair at 1e9 s
    for end, key, limits in ((1e5, 'yconv_cri', (0.01, 0.05)), (1e9, 'yconv_min', (0.1, 0.5))):
        for name, steps in (('even steps', EVEN), ('stalled steps', STALLED)):
            for limit in limits:
                runs = [
                    _conv(steps * end, 0.1 * np.exp(-steps * x), **{key: limit})
                    for x in RUN_TIMES
                ]
                measured[name] = np.array([run.change for run in runs])
                np.testing.assert_allclose(measured[name], law, rtol=1e-12)
                np.testing.assert_allclose(
                    [run.slope for run in runs], law / (0.5 * end), rtol=1e-12
                )
                assert [run.steady for run in runs] == list(law < limit), (name, limit)
    assert not hasattr(Config(), 'conv_step')

    steps = np.array([0.4, 0.55, 1.0])
    run = _conv(steps * 1e5, 0.1 * np.exp(-0.018 * steps))
    assert run.change == pytest.approx(np.expm1(0.018 * 0.6), rel=1e-12)
    assert np.expm1(0.018 / 2) < 0.01 < run.change and not run.steady

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8.4, 4.2))
        x = np.geomspace(0.008, 2.5, 25)
        ax.loglog(x, 100 * np.expm1(x / 2), '-', label='law, last half')
        ax.loglog(x, 100 * np.expm1(0.004 * x), ':', label='law, last 0.4 %')
        for (name, change), marker, size in zip(measured.items(), 'ox', (9, 6)):
            ax.loglog(RUN_TIMES, 100 * change, marker, ms=size, mfc='none', label=name)
        ax.axhline(1.0, color='0.55', ls='--', label='limit of 1 %')
        ax.set(xlabel='Run time / relaxation time', ylabel='Change of the gas [%]')
        legend = ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize='small')
        fig.tight_layout()
        assert not legend.get_window_extent().overlaps(ax.get_window_extent())
        return fig

    validation_plot(figure, 'steady_state_relaxing_gas')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_a_gas_in_a_burst_is_not_steady(validation_plot):
    """Sulfur of a cold column stays at 11 ppm for 5300 steps; its end state has 1 ppm.

    Reference: the end state of the same VULCAN run, at 1.4e12 s. The data are the atomic sulfur
    of 1 layer after each step, and `conv` sees it as the only gas in H2. No step of the burst
    is steady, because there was little sulfur at half of the time. Over the last 100 steps most
    steps of the burst change by less than the limit of 5 % that PROTEUS sets.
    """
    with np.load(COLD_COLUMN) as data:
        times, sulfur, first = data['t'], data['x'].astype(float), int(data['first_step'])
    burst = np.flatnonzero((sulfur > 8e-6) & (times > 4e7))
    burst = np.arange(burst[0], burst[-1] + 1)
    assert sulfur[burst].min() > 2.5 * sulfur[times <= times[burst[-1]] / 2].max()
    assert sulfur[-1] < 0.1 * sulfur[burst].max() and _conv(times, sulfur).steady

    step_2802 = 2802 - first  # where a window of 100 steps ends the run
    steps = np.r_[burst[::200], burst[-1], step_2802]
    limits = dict(yconv_cri=0.05, yconv_min=0.5)  # as PROTEUS sets them
    runs = [_conv(times[: i + 1], sulfur[: i + 1], **limits) for i in steps]
    half = np.searchsorted(times, times / 2, side='right') - 1
    last_half = np.abs(sulfur / sulfur[half] - 1) * sulfur[half] / sulfur
    last_steps = np.abs(sulfur[99:] - sulfur[:-99]) / sulfur[99:]
    np.testing.assert_allclose([run.change for run in runs], last_half[steps], rtol=1e-6)
    assert min(run.change for run in runs) > 0.8
    assert not any(run.steady for run in runs)
    assert np.mean(last_steps[burst - 99] < 0.05) > 0.6
    assert last_steps[step_2802 - 99] < 0.05

    def figure():
        import matplotlib.pyplot as plt

        fig, (top, low) = plt.subplots(2, 1, figsize=(8.4, 4.8), sharex=True)
        line = np.r_[np.setdiff1d(np.arange(times.size), burst)[::12], burst[::150]]
        late = np.flatnonzero((times > 6.5e7) & (times < 1.3e8))
        line = np.union1d(line[times[line] < 6.5e7], late)
        top.plot(times[line] / 1e7, 1e6 * sulfur[line], '-', label='sulfur')
        line = line[half[line] >= 0]
        low.semilogy(times[line] / 1e7, 100 * last_half[line], '-', label='last half')
        line = line[last_steps[line - 99] > 0]
        low.semilogy(times[line] / 1e7, 100 * last_steps[line - 99], '.', label='100 steps')
        low.axhline(5.0, color='0.55', ls='--', label='limit')
        top.set_ylabel('S [ppm]')
        low.set(xlabel='Model time [$10^7$ s]', ylabel='Change of S [%]', ylim=(1e-2, 1e5))
        for ax, label in ((top, 'step 2802'), (low, None)):
            ax.axvline(times[step_2802] / 1e7, color='0.55', ls=':', label=label)
            legend = ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize='small')
        fig.tight_layout()
        assert not legend.get_window_extent().overlaps(low.get_window_extent())
        return fig

    validation_plot(figure, 'steady_state_cold_column')


@pytest.mark.parametrize(
    'end, options, steady',
    [
        (1e5, {}, True),
        (1e5, dict(yconv_cri=0.005), False),
        (1e2, {}, False),
        (1e5, dict(slope_cri=1e-7), False),
        (1e5, dict(light=0.0999), True),
        (1e5, dict(light=0.1), False),
        (1e9, dict(yconv_cri=0.005), True),
        (1e9, dict(yconv_cri=0.005, yconv_min=0.005), False),
        (1e9, dict(yconv_cri=0.005, light=0.1), False),
        (1e6, dict(yconv_cri=0.005), False),
        (1e7, dict(yconv_cri=0.005), True),
        (1e7, dict(yconv_cri=0.005, slow_mixing=10.0), False),
        (1e8, dict(yconv_cri=0.005, slow_mixing=10.0), True),
        (1e8, dict(yconv_cri=0.005, slow_mixing=0.1), False),
        (2e8, dict(yconv_cri=0.005, slow_mixing=0.1), True),
    ],
)
def test_each_limit_alone_keeps_the_run_going(end, options, steady):
    """A change of 0.7 % and its slope must pass 1 pair of limits, and the light its own.

    The slope is 0.014/end; its relaxed limit is 1e-8 s-1, 1e-9 with a slow mixing of 10 and at
    least 1e-10 s-1.
    """
    run = _conv(EVEN * end, 0.1 * np.exp(-EVEN * 0.014), **options)
    change = np.expm1(0.007)
    assert run.change == pytest.approx(change, rel=1e-12)
    assert run.slope == pytest.approx(change / (0.5 * end), rel=1e-12)
    assert run.steady == steady


@settings(deadline=None, max_examples=300)
@given(
    first=st.floats(1e-3, 1e12),
    gaps=st.lists(st.one_of(st.just(0.0), st.floats(1e-6, 1e12)), max_size=30),
    factor=st.floats(1e-3, 0.999),
    update=st.integers(0, 31),
    seed=st.integers(0, 2**32 - 1),
)
@example(first=1.0, gaps=[1.0] * 9, factor=0.5, update=0, seed=0)  # a step at half of the time
@example(first=1.0, gaps=[1.0] * 9, factor=0.25, update=0, seed=0)  # another fraction
@example(first=4.0, gaps=[1.5, 4.5], factor=0.5, update=0, seed=0)  # the nearest is after it
@example(first=5.2, gaps=[1.0, 1.0], factor=0.5, update=0, seed=0)  # no step before it
@example(first=1.0, gaps=[1.0, 9.0], factor=0.5, update=0, seed=0)  # last step over half
@example(first=1.0, gaps=[1.0] * 9, factor=0.5, update=4, seed=0)  # window starts at an update
@example(first=1.0, gaps=[1.0] * 9, factor=0.5, update=5, seed=0)  # an update just after that
def test_the_window_starts_at_the_last_step_before_a_fraction_of_the_time(
    first, gaps, factor, update, seed
):
    """The window needs a step that is not later than the fraction and not before an update.

    `update` counts the steps before the climate changed, so it is the index of the first one
    after it. Without a step for the start of the window the run goes on and keeps its measures.
    """
    times = np.cumsum([first, *gaps])
    ratio = np.random.default_rng(seed).uniform(0.01, 0.1, times.size)
    run = _conv(times, ratio, climate_count=update, st_factor=factor)
    allowed = [i for i, t in enumerate(times) if i >= update and t <= factor * times[-1]]
    if not allowed:
        assert not run.steady
        assert (run.change, run.slope) == (0.3, 0.2)
        return
    start = allowed[-1]
    change = abs(ratio[-1] - ratio[start]) / ratio[-1]
    slope = change / (times[-1] - times[start])
    assert run.change == pytest.approx(change, rel=1e-9)
    assert run.slope == pytest.approx(slope, rel=1e-9)
    assert run.steady == ((change < 0.01 and slope < 1e-4) or (change < 0.1 and slope < 1e-8))
