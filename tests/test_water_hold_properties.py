"""Properties of the held water over the full range of its settings and of the gas."""

from __future__ import annotations

import contextlib
from itertools import combinations
from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip('hypothesis')
from hypothesis import assume, example, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

from vulcan import Config  # noqa: E402
from vulcan.water_hold import (  # noqa: E402
    WaterHold,
    check_hold_config,
    cloud_layers,
    layer_heights,
)

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

NZ, SPECIES = 12, ['H2O', 'H2', 'O2', 'OH', 'He']
ATOMS = np.array([[2, 1], [2, 0], [0, 2], [1, 1], [0, 0]], float)  # H and O in each species
PRESSURES = np.geomspace(1e6, 1e2, NZ)  # layer centres [dyn cm-2]

anything = st.one_of(
    st.none(),
    st.booleans(),
    st.integers(-3, 10**7),
    st.floats(),
    st.text(max_size=3),
    st.sampled_from([np.float64(1e4), np.nan, np.inf, -np.inf, 1j, 10**400]),
)
clouds = st.lists(st.one_of(anything, st.lists(anything, max_size=3)), max_size=3)


def _is_pressure(value):
    number = type(value) in (int, float, np.float64)
    return number and 0 < value < 1e30


@settings(deadline=None, max_examples=300)
@given(value=st.one_of(anything, clouds))
@example(value=[[True, 1e3]])
@example(value=[[1e4, True]])
@example(value=[[1e4, 1e4]])
@example(value=[(1e5, 1e4), [1e3, 1e2]])
@example(value=[[1e3, 1e4]])
@example(value=[[1e4, 0.0]])
@example(value=[[np.inf, 1e4]])
@example(value=[[np.nan, 1e4]])
@example(value=[[1e4, np.nan]])
@example(value=[[10**400, 1e4]])
@example(value=[[np.float64(1e4), 10**400]])
def test_the_clouds_are_pairs_of_pressures_or_refused(value):
    """Every value either is a list of (base, trap) with base >= trap > 0, or gives a ValueError."""
    valid = isinstance(value, list) and all(
        isinstance(cloud, (list, tuple))
        and len(cloud) == 2
        and all(map(_is_pressure, cloud))
        and cloud[0] >= cloud[1]
        for cloud in value
    )
    cfg = Config()
    cfg.hold_water_clouds = value
    if valid:
        assert check_hold_config(cfg) is None
        with contextlib.suppress(ValueError):  # a cloud between 2 layers, or 2 that touch
            assert len(cloud_layers(value, PRESSURES, np.zeros(NZ))) <= len(value)
    else:
        with pytest.raises(ValueError, match='hold_water_clouds'):
            check_hold_config(cfg)


pressure = st.floats(1e1, 1e7)
fraction = st.floats(1e-12, 1.0)


def _gas(water, seed):
    """State and structure of a column with uneven dry gas and the given water."""
    rng = np.random.default_rng(seed)
    dry = rng.uniform(0.01, 1.0, (NZ, 4))
    ymix = np.column_stack([water, dry * ((1 - water) / dry.sum(axis=1))[:, None]])
    n_0 = PRESSURES / 1.4e-14
    atm = SimpleNamespace(
        pco=PRESSURES,
        n_0=n_0,
        dzi=rng.uniform(1e5, 1e6, NZ - 1),
        Kzz=10 ** rng.uniform(3, 9, NZ - 1),
        Dzz=10 ** rng.uniform(1, 7, (NZ - 1, 5)),
        gas_indx=np.arange(5),
    )
    return SimpleNamespace(ymix=ymix, y=n_0[:, None] * ymix), atm


def _expected_layers(pairs, water):
    """The held layers of each cloud from the rules of the page, or None for a refusal."""
    inside = sorted(
        [k for k, p in enumerate(PRESSURES) if trap * (1 - 1e-9) <= p <= base * (1 + 1e-9)]
        for base, trap in pairs
    )
    if not all(inside) or any(up[0] - low[-1] < 2 for low, up in combinations(inside, 2)):
        return None
    held = [layers for layers in inside if layers[0] > 0]  # the lowest layer has none below it
    wet = any(water[k] > 0.9 for layers in held for k in [layers[0] - 1, *layers])
    return None if wet else held


@pytest.mark.physics_invariant
@settings(deadline=None, max_examples=200)
@given(
    pairs=st.lists(st.tuples(pressure, pressure), min_size=1, max_size=3),
    water=st.lists(fraction, min_size=NZ, max_size=NZ),
    seed=st.integers(0, 10**6),
    moldiff=st.booleans(),
)
@example(pairs=[(1e6, 1e4)], water=[0.1] * NZ, seed=0, moldiff=True)
@example(pairs=[(1e6, 1e5), (8e4, 1e4)], water=[0.1] * NZ, seed=0, moldiff=True)
@example(pairs=[(1e6, 1e5), (3e4, 1e4)], water=[0.1] * NZ, seed=0, moldiff=True)
@example(pairs=[(1e5, 1e4)], water=[0.9] * NZ, seed=0, moldiff=True)
def test_every_accepted_cloud_keeps_its_water_and_the_columns(pairs, water, seed, moldiff):
    """A start is refused only for its reason, and an accepted one closes the budget."""
    pairs = [(max(pair), min(pair)) for pair in pairs]
    var, atm = _gas(np.array(water), seed)
    expected = _expected_layers(pairs, water)
    if expected is None:
        with pytest.raises(ValueError, match='of hold_water_clouds'):
            cloud_layers(pairs, atm.pco, var.ymix[:, 0])
        return
    layers = cloud_layers(pairs, atm.pco, var.ymix[:, 0])
    assert [list(held) for held in layers] == expected
    if not layers:
        return
    hold = WaterHold(layers, var, atm, 0, ATOMS, moldiff)
    held = np.concatenate(hold.clouds)
    assert np.all(np.diff(held) > 0)
    assert not set(hold.below) & set(held)
    assert min(hold.below) >= 0
    heights = layer_heights(atm)
    df = np.random.default_rng(seed).normal(size=var.y.shape) * var.y
    dn = hold.tendency(var.y, atm, df.ravel()).reshape(df.shape)
    assert np.all(np.isfinite(dn))
    np.testing.assert_array_equal(dn[held, 0], 0.0)
    moved = heights @ (np.abs(dn) + np.abs(df))
    assert np.all(np.abs(heights @ (dn - df)) <= 1e-13 * moved)
    # the end of a step
    sol = var.y + 0.1 * df
    new = sol.copy()
    hold.restore(new, var.y, atm, np.zeros(len(SPECIES)), 1.0)
    ratio = new[held, 0] / new[held].sum(axis=1)
    np.testing.assert_allclose(ratio, var.ymix[held, 0], rtol=1e-12)
    np.testing.assert_array_equal(new[:, 1:], sol[:, 1:])
    column = heights @ np.abs(sol[:, 0]) + heights @ var.y[:, 0]
    assert abs(heights @ (new - sol)[:, 0]) <= 1e-13 * column


@pytest.mark.physics_invariant
@settings(deadline=None, max_examples=300)
@given(
    x=st.lists(st.floats(0.0, 0.9), min_size=2, max_size=2),
    size=st.floats(-16.0, -1.0),
    inflow=st.floats(-1.0, 1.0),
    seed=st.integers(0, 10**6),
)
@example(x=[0.1, 0.1], size=-3.0, inflow=0.0, seed=0)
@example(x=[0.0, 0.0], size=-3.0, inflow=0.0, seed=0)
@example(x=[0.0, 0.890625], size=-1.0, inflow=0.0, seed=1055)
def test_an_empty_layer_stops_the_run_when_the_water_of_a_step_is_missing(
    x, size, inflow, seed
):
    """The check at the start of a step and the end of the step agree on the water that is needed.

    An explicit step y + first, brought back to the held ratios, gives the water of the layer
    below each cloud. He is a particle here, so it needs no water.
    """
    pairs, held = [(5e5, 5e4), (3e3, 6e2)], np.zeros(NZ)
    inside = [np.flatnonzero((PRESSURES <= b) & (PRESSURES >= t)) for b, t in pairs]
    for layers, ratio in zip(inside, x):
        held[layers] = ratio
    var, atm = _gas(held, seed)
    atm.gas_indx = np.arange(4)
    hold = WaterHold(inside, var, atm, 0, ATOMS, False)
    heights, rng = layer_heights(atm), np.random.default_rng(seed)
    first = 10**size * rng.uniform(-1.0, 1.0, var.y.shape) * var.y.sum(axis=1)[:, None]
    first[np.concatenate(inside), 0] = 0.0  # `tendency` leaves the held water alone
    first[hold.below, 0] = inflow * 10**size * atm.n_0[hold.below]
    needed = [
        sum(heights[k] * r / (1 - r) * first[k, 1:4].sum() for k, r in zip(layers, ratio))
        for layers, ratio in zip(inside, hold.ratio)
    ]
    end = first[hold.below, 0] - needed / heights[hold.below]
    sol = var.y + first
    hold.restore(sol, var.y, atm, np.zeros(len(SPECIES)), 1.0)
    empty = hold._empty(sol, atm)
    paid = np.abs(first[hold.below, 0]) + np.abs(needed) / heights[hold.below]
    margin = 0.05 * empty + 1e-13 * paid  # more than the round-off
    assume(np.all(np.abs(np.abs(end) - empty) > margin))  # away from the limit
    np.testing.assert_array_less(
        np.abs(sol[hold.below, 0] - np.where(np.abs(end) < empty, 0.0, end)), margin
    )
    if np.any(end < -empty):
        with pytest.raises(RuntimeError, match='no water left'):
            hold.check_payment(sol, var.y, var.y + first, first, atm, delta=0.0, rtol=0.25)
    else:
        hold.check_payment(sol, var.y, var.y + first, first, atm, delta=0.0, rtol=0.25)
        assert not hold.short
