"""Tests for vulcan.agni: unit conversion and composition hand-off.

A stand-in for the AGNI atmosphere has the fields the functions read, so the tests run without
Julia. `test_agni_run.py` sets up a real AGNI atmosphere.
"""

from __future__ import annotations

from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest

from vulcan import Config, agni

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]


def _fake_atmos():
    """AGNI-like atmosphere: 4 layers from 1e4 to 1e1 Pa, Kzz on the 5 level edges (SI)."""
    p = np.array([1e1, 1e2, 1e3, 1e4])  # Pa, top down as in AGNI
    pl = np.array([3e0, 3e1, 3e2, 3e3, 3e4])
    return SimpleNamespace(
        p=p,
        pl=pl,
        tmp=np.array([200.0, 300.0, 400.0, 500.0]),
        Kzz=np.array([1.0, 2.0, 3.0, 4.0, 5.0]),  # m2 s-1
        gas_names=['H2O', 'H2'],
        gas_vmr={'H2O': np.full(4, 0.5), 'H2': np.full(4, 0.5)},
        gas_ovmr={'H2O': np.full(4, 0.5), 'H2': np.full(4, 0.5)},
    )


def test_climate_update_converts_agni_si_units_to_cgs():
    """Pressures go from Pa to dyn cm-2 (x10) and Kzz from m2 s-1 to cm2 s-1 (x1e4).

    The inverse factors (x0.1, x1e-4) would put the profiles 2 and 8 orders of magnitude off.
    """
    atmos = _fake_atmos()
    update = agni.climate_update(atmos)
    np.testing.assert_allclose(update.p, atmos.p * 10.0, rtol=1e-15)
    np.testing.assert_allclose(update.p_kzz, atmos.pl * 10.0, rtol=1e-15)
    np.testing.assert_allclose(update.kzz, atmos.Kzz * 1e4, rtol=1e-15)
    np.testing.assert_array_equal(update.tmp, atmos.tmp)
    assert update.kzz[0] / (atmos.Kzz[0] * 1e-4) == pytest.approx(1e8)


def test_set_composition_maps_vulcan_profiles_onto_agni_layers():
    """AGNI layers at 1e3 and 1e1 Pa take VULCAN's mixing ratios at 1e4 and 1e2 dyn cm-2.

    VULCAN's pressures are in dyn cm-2 (10 per Pa); reading them as Pa would take the
    composition from a level ten times deeper, where H2O is 0.8 instead of 0.2.
    """
    atmos = _fake_atmos()
    pco = np.array([1e5, 1e4, 1e3, 1e2])  # dyn cm-2, bottom up as in VULCAN
    species = ['H2O', 'H2']
    ymix = np.array([[0.8, 0.2], [0.6, 0.4], [0.4, 0.6], [0.2, 0.8]])

    agni.set_composition(atmos, pco, species, ymix)

    # AGNI layer at 1e1 Pa = 1e2 dyn cm-2 is VULCAN's top layer; at 1e3 Pa = 1e4 dyn cm-2
    assert atmos.gas_vmr['H2O'][0] == pytest.approx(0.2, rel=1e-12)
    assert atmos.gas_vmr['H2O'][2] == pytest.approx(0.6, rel=1e-12)
    np.testing.assert_allclose(atmos.gas_vmr['H2O'] + atmos.gas_vmr['H2'], 1.0, rtol=1e-14)
    np.testing.assert_array_equal(atmos.gas_ovmr['H2O'], atmos.gas_vmr['H2O'])


@pytest.mark.physics_invariant
def test_set_composition_keeps_the_full_inventory_of_a_gas_vulcan_lacks():
    """NH3, which VULCAN lacks here, keeps its 0.1 from before condensation (gas_ovmr).

    In the last layer it is all of the gas, and its sum of 1 + 5e-7 is set to 1.

    AGNI rains NH3 out of the gas (gas_vmr) after each of 3 updates. H2O and H2 share the 0.9
    that is left in the ratio of VULCAN; a division of all 3 by their sum would lower NH3 to
    0.091, 0.083 and 0.077.
    """
    atmos = _fake_atmos()
    atmos.gas_names = ['H2O', 'H2', 'NH3']
    atmos.gas_ovmr['NH3'] = np.array([0.1, 0.1, 0.1, 1 + 5e-7])
    pco, ymix = np.array([1e5, 1e4, 1e3, 1e2]), np.tile([0.6, 0.4], (4, 1))

    for _ in range(3):
        atmos.gas_vmr['NH3'] = np.zeros(4)
        agni.set_composition(atmos, pco, ['H2O', 'H2'], ymix)

    for inventory in (atmos.gas_vmr, atmos.gas_ovmr):
        np.testing.assert_allclose(inventory['NH3'], [0.1, 0.1, 0.1, 1.0], rtol=1e-12)
        np.testing.assert_allclose(inventory['H2O'], [0.54, 0.54, 0.54, 0.0], rtol=1e-12)


def test_prescribed_climate_returns_vulcan_temperature_on_vulcan_grid():
    """With solve_rce = False the update is VULCAN's own temperature on its own pressures,
    unchanged, with only Kzz from AGNI; a round trip through AGNI's grid would smooth a
    curved profile at every update. AGNI's own temperature (200 to 500 K) is not used."""
    climate = agni.AgniClimate.__new__(agni.AgniClimate)
    climate.cfg = Config()
    climate.cfg.solve_rce = False
    climate.atmos = _fake_atmos()
    pco = np.array([1e5, 1e4, 1e3, 1e2])
    tco = np.array([1500.0, 900.0, 700.0, 650.0])  # curved in ln p

    with patch.object(agni, 'set_temperature') as mock_set, patch.object(agni, '_julia'):
        update = climate(pco, tco, ['H2O', 'H2'], np.full((4, 2), 0.5))

    mock_set.assert_called_once()
    np.testing.assert_array_equal(update.p, pco)
    np.testing.assert_array_equal(update.tmp, tco)
    np.testing.assert_allclose(update.kzz, climate.atmos.Kzz * 1e4, rtol=1e-15)


def test_agni_dir_defaults_to_the_vulcan_folder():
    """An empty `agni_dir` means VULCAN/AGNI; a set one is used as given."""
    cfg = Config()
    assert agni.agni_dir(cfg) == agni.paths.AGNI_DIR
    cfg.agni_dir = '/somewhere/AGNI'
    assert agni.agni_dir(cfg) == '/somewhere/AGNI'


def test_init_refuses_rayleigh_with_greygas():
    """AGNI cannot combine grey-gas radiation with Rayleigh scattering; refuse it up front."""
    cfg = Config()
    cfg.spectral_file, cfg.use_rayleigh = 'greygas', True
    with pytest.raises(ValueError, match='Rayleigh'):
        agni.init_agni_atmos(cfg, None, None)
    assert cfg.use_rayleigh  # the config is left as it was
