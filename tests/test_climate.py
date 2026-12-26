"""Unit tests for vulcan.climate: the climate update, its regridding and the composition map."""

from __future__ import annotations

import numpy as np
import pytest

from vulcan.climate import (
    ClimateUpdate,
    interp_logp,
    map_composition,
    max_relative_change,
    regrid_kzz,
    regrid_temperature,
)

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

# A climate grid from 1e8 to 1e2 dyn cm-2 (100 bar to 0.1 mbar), ordered top down as AGNI is
P_CLIM = np.logspace(2, 8, 25)
# A coarse grid, two decades between points, on which the wrong interpolation errs clearly
P_COARSE = np.logspace(2, 8, 4)


def _update(tmp=None, kzz=None, p_kzz=None):
    tmp = np.linspace(300.0, 1500.0, P_CLIM.size) if tmp is None else tmp
    return ClimateUpdate(p=P_CLIM, tmp=tmp, p_kzz=p_kzz, kzz=kzz)


def test_regrid_temperature_is_exact_for_a_profile_linear_in_log_pressure():
    """T = a + b ln p is reproduced exactly between the grid points of the climate model.

    On a grid two decades apart, a linear interpolation in p instead of ln p misses this
    profile by about 75 K midway (in ln p) between two points.
    """
    a, b = 2000.0, -40.0
    update = ClimateUpdate(p=P_COARSE, tmp=a + b * np.log(P_COARSE))
    pco = np.logspace(2.5, 7.5, 11)  # VULCAN layers between the climate grid points
    exact = a + b * np.log(pco)
    np.testing.assert_allclose(regrid_temperature(update, pco), exact, rtol=1e-12)

    linear_in_p = np.interp(pco, P_COARSE, a + b * np.log(P_COARSE))
    assert np.max(np.abs(linear_in_p - exact)) > 50.0


def test_regrid_temperature_holds_end_values_outside_the_climate_grid():
    """Above and below the climate grid the temperature of its top and bottom layer holds."""
    tmp = np.linspace(200.0, 2000.0, P_CLIM.size)  # rises with pressure
    update = _update(tmp=tmp)
    out = regrid_temperature(update, np.array([1.0, 1e10]))
    assert out[0] == pytest.approx(200.0, rel=1e-12)  # above the top: top value
    assert out[1] == pytest.approx(2000.0, rel=1e-12)  # below the bottom: bottom value


def test_regrid_kzz_is_exact_for_a_power_law():
    """Kzz = K0 (p / p0)^-0.5, as above a convective zone, is reproduced exactly.

    On a grid two decades apart, interpolating Kzz itself instead of its logarithm gives
    0.55 K1 instead of 0.32 K1 midway between two points, about 70% too high.
    """
    kzz = 1e5 * (P_COARSE / 1e6) ** -0.5
    update = _update(kzz=kzz, p_kzz=P_COARSE)
    pico_inner = np.logspace(2.5, 7.5, 11)
    exact = 1e5 * (pico_inner / 1e6) ** -0.5
    np.testing.assert_allclose(regrid_kzz(update, pico_inner), exact, rtol=1e-10)

    linear = interp_logp(P_COARSE, kzz, pico_inner)
    assert np.max(np.abs(linear / exact - 1.0)) > 0.5


def test_regrid_kzz_with_zeros_interpolates_linearly_and_keeps_zeros():
    """A Kzz profile with zeros (no mixing) is interpolated linearly and stays at zero there."""
    kzz = np.where(P_CLIM > 1e5, 0.0, 1e6)
    update = _update(kzz=kzz, p_kzz=P_CLIM)
    out = regrid_kzz(update, np.array([1e3, 1e7]))
    assert out[0] == pytest.approx(1e6, rel=1e-12)
    assert out[1] == 0.0
    assert np.all(np.isfinite(out))


def test_regrid_kzz_refuses_an_update_without_kzz():
    """`Kzz_prof = 'climate'` needs the hook to return kzz; a missing profile is an error."""
    with pytest.raises(ValueError, match='no kzz'):
        regrid_kzz(_update(), np.array([1e3, 1e4]))


@pytest.mark.parametrize(
    'kwargs, match',
    [
        (dict(tmp=np.full(P_CLIM.size, -10.0)), 'positive'),
        (dict(tmp=np.full(P_CLIM.size - 1, 300.0)), 'at least 2 values'),
        (dict(kzz=np.ones(P_CLIM.size)), 'together'),
        (dict(kzz=-np.ones(P_CLIM.size), p_kzz=P_CLIM), 'negative'),
        (dict(kzz=np.full(P_CLIM.size, np.nan), p_kzz=P_CLIM), 'finite'),
    ],
    ids=[
        'negative-temperature',
        'length-mismatch',
        'kzz-without-pressure',
        'negative-kzz',
        'nan-kzz',
    ],
)
def test_climate_update_rejects_unphysical_profiles(kwargs, match):
    """A temperature <= 0 K, a negative or non-finite Kzz, or mismatched arrays are refused."""
    with pytest.raises(ValueError, match=match):
        _update(**kwargs)
    assert _update().tmp.min() == pytest.approx(300.0)  # the valid default is accepted


@pytest.mark.physics_invariant
def test_a_gas_that_vulcan_lacks_keeps_its_share():
    """The gases of VULCAN share what the others leave, and each level sums to 1.

    VULCAN has H2O, H2 and the radical OH (absent from the climate model); the climate model has
    H2O, H2 and Ar (absent from VULCAN), with 0.05 and 0.4. H2O and H2 share the rest in the
    ratio of VULCAN, without OH. The level at 1e3 dyn cm-2 is halfway between 2 levels of VULCAN
    in log pressure, with H2O at 0.2 and H2 at 0.6.
    """
    p_src, p_tgt = np.array([1e6, 1e4, 1e2]), np.array([1e6, 1e3])
    ymix = np.array([[0.6, 0.39, 0.01], [0.3, 0.6, 0.1], [0.1, 0.6, 0.3]])
    argon = np.array([0.05, 0.4])
    current = {'H2O': np.array([0.5, 0.3]), 'H2': np.array([0.45, 0.3]), 'Ar': argon}

    out = map_composition(p_src, ['H2O', 'H2', 'OH'], ymix, p_tgt, current)

    assert set(out) == {'H2O', 'H2', 'Ar'}
    np.testing.assert_allclose(sum(out.values()), 1.0, rtol=1e-14)
    np.testing.assert_allclose(out['Ar'], argon, rtol=1e-14)
    np.testing.assert_allclose(out['H2O'], [0.95 * 0.6 / 0.99, 0.6 * 0.2 / 0.8], rtol=1e-14)
    divided = argon / (np.array([0.99, 0.8]) + argon)  # all 3 gases divided by their sum
    assert np.all(np.abs(divided / argon - 1) > 0.03)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('share', [0.1, 0.5, 0.9])
def test_climate_updates_do_not_use_up_a_gas_that_vulcan_lacks(share):
    """Argon keeps its share over 10 updates; each takes the result of the one before.

    A division of all gases by their sum would leave share / (1 + 10 share): 0.05, 0.083, 0.09.
    """
    p = np.array([1e6, 1e4, 1e2])
    ymix = np.array([[0.7, 0.3], [0.5, 0.5], [0.2, 0.8]])
    out = {
        'H2O': (1 - share) * ymix[:, 0],
        'H2': (1 - share) * ymix[:, 1],
        'Ar': np.full(3, share),
    }
    for _ in range(10):
        out = map_composition(p, ['H2O', 'H2'], ymix, p, out)
    np.testing.assert_allclose(out['Ar'], share, rtol=1e-12)
    np.testing.assert_allclose(out['H2O'], (1 - share) * ymix[:, 0], rtol=1e-12)
    assert share / (1 + 10 * share) < 0.51 * share


@pytest.mark.parametrize(
    ('ymix', 'argon', 'match'),
    [
        *((trace, 0.2, 'no gas') for trace in (0.0, 5e-324, 1e-310)),
        (0.0, 1 - 1.1e-6, 'no gas'),
        (0.5, 1.1, 'sum to 1.1 at'),
        (0.5, 1 + 1.1e-6, 'sum to 1.0000011 at'),
        *((0.5, bad, 'Ar .* climate model') for bad in (np.nan, -1e-300, np.inf, -np.inf)),
        *(
            (bad, ar, 'H2O .* VULCAN')
            for bad in (np.nan, -1e-300, np.inf, -np.inf)
            for ar in (0.2, 1)
        ),
    ],
)
def test_map_composition_refuses_a_level_without_a_composition(ymix, argon, match):
    """An empty level, a sum above 1 or a share that is no finite number >= 0 stops the run."""
    current = {'H2O': np.array([0.5, 0.5]), 'Ar': np.array([0.2, argon])}
    p = np.array([1e6, 1e2])
    with pytest.raises(ValueError, match=match) as error:
        map_composition(p, ['H2O'], np.array([[0.8], [ymix]]), p, current)
    assert '0.0001 bar' in str(error.value)


@pytest.mark.parametrize('argon', [0.2, [0.2], [[0.2, 0.2]]])
def test_map_composition_refuses_a_profile_of_another_grid(argon):
    """1 number or a table in place of a share per level does not fill the levels by itself."""
    p, ymix = np.array([1e6, 1e2]), np.array([[0.8], [0.8]])
    with pytest.raises(ValueError, match='Ar .* 2 levels') as error:
        map_composition(p, ['H2O'], ymix, p, {'H2O': np.full(2, 0.5), 'Ar': np.array(argon)})
    assert str(np.shape(argon)) in str(error.value)


@pytest.mark.parametrize(
    ('p_tgt', 'water', 'hydrogen'),
    [(np.nan, 0.8, 0.2), (-1e2, 0.8, 0.2), (1e2, 1e308, 1e308)],
)
def test_map_composition_refuses_shares_without_a_finite_sum(p_tgt, water, hydrogen):
    """A pressure without a logarithm, or shares that overflow, give no composition."""
    current = {gas: np.array([0.5]) for gas in ('H2O', 'H2')}
    ymix = np.array([[0.8, 0.2], [water, hydrogen]])
    with pytest.raises(ValueError, match='no finite sum'), np.errstate(all='ignore'):
        map_composition(np.array([1e6, 1e2]), ['H2O', 'H2'], ymix, np.array([p_tgt]), current)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('water', [0.0, 0.7])
@pytest.mark.parametrize(
    'lacking', [(1.0,), (0.7, 0.2, 0.1), (0.6, 0.4 + 9e-7), (0.6, 0.4 - 9e-7)]
)
def test_gases_that_vulcan_lacks_can_fill_a_level(lacking, water):
    """H2O fills what is left below 1. Without H2O, or above 1, the others are scaled to 1."""
    p = np.array([1e6])
    current = {f'lacking{i}': np.array([x]) for i, x in enumerate(lacking)}
    out = map_composition(
        p, ['H2O'], np.array([[water]]), p, current | {'H2O': np.array([0.5])}
    )
    assert sum(out.values())[0] == pytest.approx(1.0, abs=1e-15)
    left = max(1 - sum(lacking), 0.0) if water else 0.0
    assert out['H2O'][0] == pytest.approx(left, abs=1e-15)
    for i, x in enumerate(lacking):
        assert out[f'lacking{i}'][0] == pytest.approx(x * (1 - left) / sum(lacking), rel=1e-15)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('tiny', [1e-10, 1e-300])
def test_the_smallest_shares_of_vulcan_fill_the_rest(tiny):
    """A level with 0.2 argon and only a trace of H2O in VULCAN has 0.8 H2O and no H2."""
    p = np.array([1e6])
    current = {gas: np.array([0.2]) for gas in ('H2O', 'H2', 'Ar')}
    out = map_composition(p, ['H2O', 'H2'], np.array([[tiny, 0.0]]), p, current)
    assert out['H2O'][0] == pytest.approx(0.8, rel=1e-15)
    assert (out['H2'][0], out['Ar'][0]) == pytest.approx((0.0, 0.2), abs=1e-15)


def test_max_relative_change_is_the_largest_layer_change():
    """max |dT| / T over the layers; a 30 K change at 300 K (10%) beats 50 K at 1000 K (5%)."""
    t_old = np.array([300.0, 1000.0])
    t_new = np.array([330.0, 1050.0])
    assert max_relative_change(t_old, t_new) == pytest.approx(0.1, rel=1e-12)
    assert max_relative_change(t_old, t_old) == 0.0


def test_climate_update_copies_the_hook_arrays():
    """Changing the hook's arrays after it returned does not change the update.

    AGNI's arrays are Julia memory that its next solve overwrites; a view would follow it.
    """
    p, tmp = P_CLIM.copy(), np.full(P_CLIM.size, 500.0)
    update = ClimateUpdate(p=p, tmp=tmp)
    tmp[:] = 100.0
    p[:] = 1.0
    np.testing.assert_array_equal(update.tmp, 500.0)
    np.testing.assert_array_equal(update.p, P_CLIM)
