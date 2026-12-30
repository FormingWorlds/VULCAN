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

from vulcan import Config, agni, paths, phy_const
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


def _julia_double(monkeypatch, loaded=True, set_up=True, allocated=True):
    """Put a stand-in for Julia's `Main` in place: it records each call and answers as given."""
    julia = MagicMock()
    julia.seval.return_value = loaded
    julia.AGNI.atmosphere.Atmos_t.side_effect = _fake_atmos
    julia.AGNI.atmosphere.setup_b.return_value = set_up
    julia.AGNI.atmosphere.allocate_b.return_value = allocated
    monkeypatch.setattr(agni, '_julia', lambda: julia)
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
    # layers at 1, 4, 40 and 2 units of a species: median 3, mean 11.75
    var = SimpleNamespace(
        ymix=np.outer([1.0, 4.0, 40.0, 2.0], np.arange(1, len(spec_list) + 1))
    )
    return cfg, atm, var


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_solar_spectrum_gives_the_solar_constant(validation_plot):
    """1 au from a star of 1 solar radius the solar spectrum gives the solar constant.

    Reference: Kopp and Lean (2011), https://doi.org/10.1029/2010GL045777, 1360.8 W m-2 from
    satellites. The spectrum is a composite scaled to an older solar constant and gives 0.4 % more,
    so the limit is 1 %. The flux goes with (R_star / a)^2.
    """
    cfg = Config()
    cfg.sflux_file = os.path.join(paths.VULCAN_DIR, 'atm/stellar_flux/Gueymard_solar.txt')
    cfg.r_star, cfg.orbit_radius = 1.0, 1.0
    solar = agni._instellation(cfg)
    satellite, tolerance = 1360.8, 0.01
    assert solar == pytest.approx(satellite, rel=tolerance)
    cfg.orbit_radius = 2.0
    distant = agni._instellation(cfg)
    assert distant == pytest.approx(solar / 4, rel=1e-12)
    cfg.r_star = 3.0
    assert agni._instellation(cfg) == pytest.approx(solar * 9 / 4, rel=1e-12)

    def figure():
        """Compare the diluted solar spectrum with the measurement at 1 au."""
        import matplotlib.pyplot as plt

        fig, (orbit, earth) = plt.subplots(
            1, 2, figsize=(7.4, 3.8), width_ratios=[1.6, 1], layout='constrained'
        )
        distance = np.linspace(0.5, 3, 101)
        orbit.plot(distance, solar / distance**2)
        orbit.plot([1, 2], [solar, distant], 'o', color='C1')
        orbit.set(xlabel='Distance [au]', ylabel=r'Energy flux [W m$^{-2}$]')
        earth.axhspan(satellite * (1 - tolerance), satellite * (1 + tolerance), alpha=0.2)
        earth.plot(0, satellite, 's', color='C0')
        earth.plot(1, solar, 'o', color='C1')
        earth.set(
            xticks=[0, 1],
            xticklabels=['Satellite', 'VULCAN'],
            xlim=(-0.5, 1.5),
            ylim=(1340, 1380),
            xlabel='At 1 au',
            ylabel=r'Energy flux [W m$^{-2}$]',
        )
        fig.canvas.draw()
        for ax in fig.axes:
            for label in (ax.xaxis.label, ax.yaxis.label):
                assert not label.get_window_extent().overlaps(ax.get_window_extent())
        assert orbit.get_window_extent().x1 < earth.yaxis.label.get_window_extent().x0
        return fig

    validation_plot(figure, 'solar_constant')


def _linear_spectrum(cfg, tmp_path):
    """Set a linear spectrum with unit dilution and an integral of 40 W/m2."""
    cfg.sflux_file = str(tmp_path / 'spectrum.txt')
    cfg.r_star, cfg.orbit_radius = 1.0, phy_const.r_sun / phy_const.au
    nm = np.array([100.0, 120.0, 200.0, 300.0])
    np.savetxt(cfg.sflux_file, np.column_stack([nm, nm]))
    return nm


@pytest.mark.physics_invariant
def test_the_energy_flux_is_the_integral_of_the_spectrum(tmp_path):
    """A spectrum that rises as the wavelength has the integral (b^2 - a^2) / 2 on uneven steps.

    1 erg cm-2 s-1 is 1e-3 W m-2. The sums over the left or the right ends give 0.79 or 1.21.
    """
    cfg = Config()
    nm = _linear_spectrum(cfg, tmp_path)
    integral = (300.0**2 - 100.0**2) / 2  # 4e4 erg cm-2 s-1 at the surface of the star
    flux = agni._instellation(cfg)
    assert flux == pytest.approx(1e-3 * integral, rel=1e-12)
    for ends in (nm[:-1], nm[1:]):
        assert abs(1e-3 * np.sum(ends * np.diff(nm)) / flux - 1) > 0.2


def test_agni_that_proteus_has_loaded_is_used_as_it_is(column, monkeypatch):
    """With AGNI in Julia already, neither its environment nor its log is set again."""
    julia = _julia_double(monkeypatch, loaded=True)
    assert agni.activate_julia(column[0]) is julia
    julia.Pkg.activate.assert_not_called()
    julia.AGNI.setup_logging.assert_not_called()


def test_agni_is_loaded_from_its_folder_only_when_it_is_there(column, monkeypatch):
    """Without `agni.jl` the start stops and names the file; with it, that folder is activated."""
    cfg = column[0]
    julia = _julia_double(monkeypatch, loaded=False)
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


def test_a_new_agni_atmosphere_has_the_column_in_the_units_of_agni(
    column, monkeypatch, tmp_path
):
    """AGNI gets pressures in bar, gravity and radius in SI, W m-2 and the zenith angle in degrees.

    1 bar is 1e6 dyn cm-2. The two ends must span the VULCAN column, and the start temperature
    must be the VULCAN temperature at the same pressure: 500 K at 1e1 Pa, 700 K at 1e3 Pa, and
    100 K more for each decade between. Each gas starts with the median of its column.
    """
    cfg, atm, var = column
    _linear_spectrum(cfg, tmp_path)
    cfg.gs, cfg.Rp, cfg.sl_angle, cfg.f_diurnal = 981.0, 6.371e8, np.pi / 3, 0.4
    julia = _julia_double(monkeypatch)
    climate = agni.AgniClimate(cfg, atm, var)
    arguments = julia.AGNI.atmosphere.setup_b.call_args.args
    instellation, f_diurnal, _, zenith, _, gravity, radius, _, p_bottom, p_top, gases = (
        arguments[4:15]
    )
    assert instellation == pytest.approx(40.0, rel=1e-12)  # W m-2
    np.testing.assert_allclose([f_diurnal, zenith], [0.4, 60.0], rtol=1e-12)  # -, degrees
    assert gravity == pytest.approx(9.81, rel=1e-12)  # m s-2
    assert radius == pytest.approx(6.371e6, rel=1e-12)  # m
    np.testing.assert_allclose([p_bottom, p_top], [0.3, 3e-5], rtol=1e-12)  # bar
    assert gases == {g: 3.0 * i for i, g in enumerate(spec_list, 1) if '_' not in g}
    assert 0 < len(gases) < len(spec_list)  # no condensate, no excited state
    np.testing.assert_allclose(climate.atmos.tmp, [500.0, 600.0, 700.0, 800.0], rtol=1e-12)
    # levels at 3, 30, ... Pa; the two outer ones keep the end value
    offset = 100.0 * np.log10(3.0)  # [K] above the layer at 1, 10, ... Pa
    levels = [500.0, 500.0 + offset, 600.0 + offset, 700.0 + offset, 800.0]
    np.testing.assert_allclose(climate.atmos.tmpl, levels, rtol=1e-12)
    assert climate.atmos.tmp_surf == climate.atmos.tmpl[-1]

    climate.close()
    julia.AGNI.atmosphere.deallocate_b.assert_called_once_with(climate.atmos)


@pytest.mark.parametrize('source', ['greygas', 'folder', 'runtime'])
def test_agni_takes_the_spectral_file_that_fits_the_run(column, source, monkeypatch):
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
    julia = _julia_double(monkeypatch)
    agni.init_agni_atmos(cfg, atm, var)
    assert julia.AGNI.atmosphere.setup_b.call_args.args[3] == expected
    assert julia.AGNI.atmosphere.allocate_b.call_args.args[1] == star


@pytest.mark.parametrize(
    'failure, match', [('set_up', 'initialise AGNI'), ('allocated', 'allocate AGNI')]
)
def test_an_agni_atmosphere_that_fails_to_start_stops_the_run(
    column, failure, match, monkeypatch
):
    """AGNI returns false when a file or a gas is missing; the temperature is not set then."""
    julia = _julia_double(monkeypatch, **{failure: False})
    with pytest.raises(RuntimeError, match=match):
        agni.init_agni_atmos(*column)
    julia.AGNI.atmosphere.calc_layer_props_b.assert_not_called()


@pytest.mark.parametrize('error', [RuntimeError('no table'), KeyboardInterrupt('no table')])
def test_an_agni_atmosphere_is_freed_when_its_start_ends_early(column, error, monkeypatch):
    """The memory belongs to Julia, so an error after the allocation frees it and goes on."""
    julia = _julia_double(monkeypatch)
    julia.AGNI.atmosphere.calc_layer_props_b.side_effect = error
    with pytest.raises(type(error), match='no table'):
        agni.AgniClimate(*column)
    atmos = julia.AGNI.atmosphere.allocate_b.call_args.args[0]
    julia.AGNI.atmosphere.deallocate_b.assert_called_once_with(atmos)


def _hook(cfg, solved):
    """Climate hook on a stand-in for a started AGNI atmosphere."""
    climate = agni.AgniClimate.__new__(agni.AgniClimate)
    climate.cfg, climate.atmos = cfg, _fake_atmos()
    climate.atmos.is_solved = solved
    return climate


# H2O and H2 in 4 layers, bottom up
COMPOSITION = np.array([[0.1, 0.9], [0.2, 0.8], [0.4, 0.6], [0.7, 0.3]])


def test_a_failed_climate_solution_is_tried_again_with_larger_steps(column, monkeypatch):
    """The second attempt allows steps of 600 K in place of 300 K; its result is in cgs units.

    AGNI must have the present composition of each layer, top down, when it solves.
    """
    cfg, atm, _ = column
    cfg.agni_rtol, cfg.agni_atol = 2e-3, 5e-3
    julia, climate = _julia_double(monkeypatch), _hook(cfg, solved=False)
    water = []
    solution = [350.0, 450.0, 550.0, 650.0]  # [K]

    def solve(atmos, **_):
        water.append(atmos.gas_vmr['H2O'].copy())
        if len(water) == 1:
            return False
        atmos.tmp, atmos.Kzz = np.array(solution), atmos.Kzz * 7
        return True

    julia.AGNI.solver.solve_energy_b.side_effect = solve
    update = climate(atm.pco, atm.Tco, ['H2O', 'H2'], COMPOSITION)
    first, second = (c.kwargs for c in julia.AGNI.solver.solve_energy_b.call_args_list)
    assert second['dx_max'] == 2 * first['dx_max'] == pytest.approx(600.0)  # [K]
    for attempt in (first, second):  # the second one is not a looser solution
        assert (attempt['conv_rtol'], attempt['conv_atol']) == (2e-3, 5e-3)
    np.testing.assert_allclose(water, [[0.7, 0.4, 0.2, 0.1]] * 2, rtol=1e-12)
    np.testing.assert_allclose(update.p, climate.atmos.p * 10.0, rtol=1e-15)
    np.testing.assert_array_equal(update.tmp, solution)  # from AGNI, not from VULCAN
    np.testing.assert_allclose(update.kzz, 7e4 * _fake_atmos().Kzz, rtol=1e-12)


def test_without_a_climate_solution_agni_still_gets_gas_and_temperature(column, monkeypatch):
    """`solve_rce = False` keeps the temperature of VULCAN; AGNI computes Kzz from both profiles."""
    cfg, atm, _ = column
    cfg.solve_rce = False
    julia, climate = _julia_double(monkeypatch), _hook(cfg, solved=False)

    def fluxes(atmos, **_):
        # stands for the mixing at this temperature and composition
        atmos.Kzz = np.append(atmos.tmp * atmos.gas_vmr['H2'], 0.0)

    julia.AGNI.energy.calc_fluxes_b.side_effect = fluxes
    update = climate(atm.pco, atm.Tco, ['H2O', 'H2'], COMPOSITION)
    np.testing.assert_array_equal(update.tmp, atm.Tco)
    expected = 1e4 * np.append(atm.Tco * COMPOSITION[:, 1], 0.0)[[3, 2, 1, 0, 4]]  # top down
    np.testing.assert_allclose(update.kzz, expected, rtol=1e-12)
    julia.AGNI.solver.solve_energy_b.assert_not_called()
    julia.AGNI.energy.calc_fluxes_b.assert_called_once_with(climate.atmos, convective=True)


def test_a_climate_without_solution_stops_the_run(column, monkeypatch):
    """After 2 failed attempts there is no profile that conserves energy, so none is returned."""
    cfg, atm, _ = column
    julia, climate = _julia_double(monkeypatch), _hook(cfg, solved=True)
    julia.AGNI.solver.solve_energy_b.side_effect = [False, False]
    with pytest.raises(RuntimeError, match='did not converge'):
        climate(atm.pco, atm.Tco, ['H2O', 'H2'], COMPOSITION)
    assert julia.AGNI.solver.solve_energy_b.call_count == 2
