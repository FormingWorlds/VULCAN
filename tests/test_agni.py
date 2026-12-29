"""Tests for vulcan.agni: unit conversion and composition hand-off.

A stand-in for the AGNI atmosphere has the fields the functions read, so the tests run without
Julia. `test_agni_run.py` sets up a real AGNI atmosphere.
"""

from __future__ import annotations

import os
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import numpy as np
import pytest

from vulcan import Config, agni, paths
from vulcan.chem_funs import spec_list

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]


def _fake_atmos():
    """AGNI-like atmosphere: 4 layers from 1e4 to 1e1 Pa, Kzz on the 5 level edges (SI)."""
    p = np.array([1e1, 1e2, 1e3, 1e4])  # Pa, top down as in AGNI
    pl = np.array([3e0, 3e1, 3e2, 3e3, 3e4])
    return SimpleNamespace(
        p=p,
        pl=pl,
        tmp=np.array([200.0, 300.0, 400.0, 500.0]),
        tmpl=np.full(5, 300.0),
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


def test_set_composition_keeps_the_full_inventory_of_a_gas_vulcan_lacks():
    """NH3, which VULCAN lacks here, keeps its profile from before condensation (gas_ovmr,
    0.1), not the rained-out gas_vmr (0), so condensation does not remove it for good."""
    atmos = _fake_atmos()
    atmos.gas_names = ['H2O', 'H2', 'NH3']
    atmos.gas_vmr['NH3'] = np.zeros(4)
    atmos.gas_ovmr['NH3'] = np.full(4, 0.1)
    pco = np.array([1e5, 1e4, 1e3, 1e2])
    ymix = np.array([[0.5, 0.4], [0.5, 0.4], [0.5, 0.4], [0.5, 0.4]])

    agni.set_composition(atmos, pco, ['H2O', 'H2'], ymix)

    # each level: (0.5, 0.4, 0.1) over their sum of 1
    np.testing.assert_allclose(atmos.gas_vmr['NH3'], 0.1, rtol=1e-12)
    np.testing.assert_allclose(atmos.gas_ovmr['H2O'], 0.5, rtol=1e-12)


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


def _julia_double(loaded=True, set_up=True, allocated=True, solved=(True,)):
    """Stand-in for Julia's `Main` that records each call to AGNI and answers as given."""
    julia = MagicMock()
    julia.seval.return_value = loaded
    julia.AGNI.atmosphere.Atmos_t.side_effect = _fake_atmos
    julia.AGNI.atmosphere.setup_b.return_value = set_up
    julia.AGNI.atmosphere.allocate_b.return_value = allocated
    julia.AGNI.solver.solve_energy_b.side_effect = list(solved)
    return julia


@pytest.fixture
def column(tmp_path):
    """Config, atmosphere and variables of a column of 4 layers, 1e5 to 1e2 dyn cm-2."""
    cfg = Config()
    cfg.nz, cfg.output_dir, cfg.agni_dir = 4, str(tmp_path), str(tmp_path / 'AGNI')
    cfg.solve_rce = True
    atm = SimpleNamespace(
        pco=np.array([1e5, 1e4, 1e3, 1e2]),  # bottom up
        pico=np.array([3e5, 3e4, 3e3, 3e2, 3e1]),
        Tco=np.array([800.0, 700.0, 600.0, 500.0]),  # 100 K per decade of pressure
    )
    var = SimpleNamespace(ymix=np.full((4, len(spec_list)), 1.0 / len(spec_list)))
    return cfg, atm, var


def test_the_measured_solar_spectrum_gives_the_solar_constant():
    """At 1 au from a star of 1 solar radius the solar spectrum gives 1361 W m-2, and a quarter
    at 2 au.

    Reference: Kopp and Lean (2011), https://doi.org/10.1029/2010GL045777, 1360.8 W m-2. The
    spectrum was scaled to an older solar constant and gives 0.4 % more, so the limit is 1 %.
    """
    cfg = Config()
    cfg.sflux_file = os.path.join(paths.VULCAN_DIR, 'atm/stellar_flux/Gueymard_solar.txt')
    cfg.r_star, cfg.orbit_radius = 1.0, 1.0
    near = agni._instellation(cfg)
    assert near == pytest.approx(1360.8, rel=0.01)
    cfg.orbit_radius = 2.0
    assert agni._instellation(cfg) == pytest.approx(near / 4, rel=1e-12)


def test_agni_that_proteus_has_loaded_is_used_as_it_is(column):
    """With AGNI in Julia already, neither its environment nor its log is set again."""
    julia = _julia_double(loaded=True)
    with patch.object(agni, '_julia', return_value=julia):
        assert agni.activate_julia(column[0]) is julia
    julia.Pkg.activate.assert_not_called()
    julia.AGNI.setup_logging.assert_not_called()


def test_agni_is_loaded_from_its_folder_only_when_it_is_there(column):
    """Without `agni.jl` the start stops and names the file; with it, that folder is activated."""
    cfg = column[0]
    julia = _julia_double(loaded=False)
    with patch.object(agni, '_julia', return_value=julia):
        with pytest.raises(FileNotFoundError, match='agni.jl'):
            agni.activate_julia(cfg)
        julia.Pkg.activate.assert_not_called()

        os.makedirs(cfg.agni_dir)
        Path(cfg.agni_dir, 'agni.jl').touch()
        agni.activate_julia(cfg)
    julia.Pkg.activate.assert_called_once_with(cfg.agni_dir)
    assert julia.seval.call_args_list[-1].args == ('import AGNI',)
    logfile = julia.AGNI.setup_logging.call_args.args[0]
    assert os.path.dirname(logfile) == cfg.output_dir


def test_a_new_agni_atmosphere_has_the_column_in_the_units_of_agni(column):
    """AGNI gets pressures in bar, gravity and radius in SI and the zenith angle in degrees.

    1 bar is 1e6 dyn cm-2. The two ends must span the VULCAN column, and the start temperature
    must be the VULCAN temperature at the same pressure: 500 K at 1e1 Pa, 700 K at 1e3 Pa.
    """
    cfg, atm, var = column
    cfg.gs, cfg.Rp, cfg.sl_angle = 981.0, 6.371e8, np.pi / 3
    julia = _julia_double()
    with patch.object(agni, '_julia', return_value=julia):
        climate = agni.AgniClimate(cfg, atm, var)
    arguments = julia.AGNI.atmosphere.setup_b.call_args.args
    assert arguments[7] == pytest.approx(60.0, rel=1e-12)  # degrees
    assert arguments[9] == pytest.approx(9.81, rel=1e-12)  # m s-2
    assert arguments[10] == pytest.approx(6.371e6, rel=1e-12)  # m
    np.testing.assert_allclose(arguments[12:14], [0.3, 3e-5], rtol=1e-12)  # bar
    np.testing.assert_allclose(climate.atmos.tmp[[0, 2]], [500.0, 700.0], rtol=1e-12)
    assert climate.atmos.tmp_surf == climate.atmos.tmpl[-1]
    gases = arguments[14]
    assert gases and not any('_' in gas for gas in gases)  # no condensate, no excited state

    with patch.object(agni, '_julia', return_value=julia):
        climate.close()
    julia.AGNI.atmosphere.deallocate_b.assert_called_once_with(climate.atmos)


@pytest.mark.parametrize('source', ['greygas', 'folder', 'runtime'])
def test_agni_takes_the_spectral_file_that_fits_the_run(column, source):
    """A `runtime.sf` of an earlier start wins and needs no star; others get the star spectrum."""
    cfg, atm, var = column
    cfg.use_rayleigh = False
    cfg.spectral_file = 'greygas' if source == 'greygas' else 'res/file.sf'
    expected, star = cfg.spectral_file, cfg.sflux_file
    if source == 'folder':
        expected = os.path.join(cfg.agni_dir, 'res/file.sf')
    elif source == 'runtime':
        expected, star = os.path.join(cfg.output_dir, 'runtime.sf'), ''
        Path(expected).touch()
    julia = _julia_double()
    with patch.object(agni, '_julia', return_value=julia):
        agni.init_agni_atmos(cfg, atm, var)
    assert julia.AGNI.atmosphere.setup_b.call_args.args[3] == expected
    assert julia.AGNI.atmosphere.allocate_b.call_args.args[1] == star


@pytest.mark.parametrize(
    'failure, match', [('set_up', 'initialise AGNI'), ('allocated', 'allocate AGNI')]
)
def test_an_agni_atmosphere_that_fails_to_start_stops_the_run(column, failure, match):
    """AGNI returns false when a file or a gas is missing; the temperature is not set then."""
    julia = _julia_double(**{failure: False})
    with patch.object(agni, '_julia', return_value=julia):
        with pytest.raises(RuntimeError, match=match):
            agni.init_agni_atmos(*column)
    julia.AGNI.atmosphere.calc_layer_props_b.assert_not_called()


def test_an_agni_atmosphere_is_freed_when_its_temperature_cannot_be_set(column):
    """The memory belongs to Julia, so an error after the allocation frees it and goes on."""
    julia = _julia_double()
    julia.AGNI.atmosphere.calc_layer_props_b.side_effect = RuntimeError('no table')
    with patch.object(agni, '_julia', return_value=julia):
        with pytest.raises(RuntimeError, match='no table'):
            agni.AgniClimate(*column)
    atmos = julia.AGNI.atmosphere.allocate_b.call_args.args[0]
    julia.AGNI.atmosphere.deallocate_b.assert_called_once_with(atmos)


def test_a_failed_climate_solution_is_tried_again_with_larger_steps(column):
    """The second attempt allows steps of 600 K in place of 300 K; its result is in cgs units."""
    cfg, atm, _ = column
    julia = _julia_double(solved=[False, True])
    climate = agni.AgniClimate.__new__(agni.AgniClimate)
    climate.cfg, climate.atmos = cfg, _fake_atmos()
    climate.atmos.is_solved = False
    with patch.object(agni, '_julia', return_value=julia):
        update = climate(atm.pco, atm.Tco, ['H2O', 'H2'], np.full((4, 2), 0.5))
    first, second = (c.kwargs for c in julia.AGNI.solver.solve_energy_b.call_args_list)
    assert second['dx_max'] == 2 * first['dx_max'] == pytest.approx(600.0)  # [K]
    assert first['conv_rtol'] == second['conv_rtol'] == cfg.agni_rtol  # not a looser solution
    np.testing.assert_allclose(update.p, climate.atmos.p * 10.0, rtol=1e-15)
    np.testing.assert_array_equal(update.tmp, climate.atmos.tmp)  # from AGNI, not from VULCAN


def test_a_climate_without_solution_stops_the_run(column):
    """After 2 failed attempts there is no profile that conserves energy, so none is returned."""
    cfg, atm, _ = column
    julia = _julia_double(solved=[False, False])
    climate = agni.AgniClimate.__new__(agni.AgniClimate)
    climate.cfg, climate.atmos = cfg, _fake_atmos()
    climate.atmos.is_solved = True
    with patch.object(agni, '_julia', return_value=julia):
        with pytest.raises(RuntimeError, match='did not converge'):
            climate(atm.pco, atm.Tco, ['H2O', 'H2'], np.full((4, 2), 0.5))
    assert julia.AGNI.solver.solve_energy_b.call_count == 2
