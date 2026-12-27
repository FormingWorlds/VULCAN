"""Unit tests for vulcan.build_atm: saturation, viscosity and boundary files against their sources."""

from __future__ import annotations

import logging
import pickle

import numpy as np
import pytest
import scipy.constants

from vulcan import Config, build_atm, store
from vulcan.chem_funs import spec_list
from vulcan.paths import VULCAN_DIR
from vulcan.phy_const import kb

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]


def _layers(temperature, **settings):
    """Set-up object and atmosphere with one layer for each temperature [K]."""
    cfg = Config()
    cfg.nz = len(temperature)
    for key, value in settings.items():
        setattr(cfg, key, value)
    atm = store.AtmData(cfg)
    atm.Tco = np.array(temperature, dtype=float)
    return build_atm.Atm(cfg), atm


def _h2s_pressure(temperature):
    """Saturation pressure [bar] of H2S at each temperature [K]."""
    make_atm, atm = _layers(temperature, condense_sp=['H2S'])
    make_atm.sp_sat(atm)
    return atm.sat_p['H2S'] / 1e6


def _steam_viscosity_from_fall(temperature):
    """Viscosity [g cm-1 s-1] of steam in which a 10 um, 1 g cm-3 particle falls at 1000 cm s-2."""
    # the velocity at an interface takes the temperature of the layer above it
    make_atm, atm = _layers([2000.0, *temperature], atm_base='H2O', non_gas_sp=['H2O'])
    atm.rho_p, atm.r_p = {'H2O': 1.0}, {'H2O': 1e-3}
    atm.g[:] = 1000.0
    make_atm.settling_velocity(atm)
    return -2.0 / 9.0 * 1e-6 * 1000.0 / atm.vs[:, spec_list.index('H2O')]


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_h2s_saturates_at_its_triple_and_boiling_points(validation_plot):
    """H2S has 0.232 bar at 187.66 K (triple point) and 1 atm at 212.87 K (boiling point).

    Reference: Goodwin (1983) and, for 190 to 210 K, the equation of state of the NIST Chemistry
    WebBook, https://doi.org/10.18434/T4D303. The law in VULCAN is the fit of Giauque and Blue
    (1936), https://doi.org/10.1021/ja01296a045, whose pressures are in cm Hg. The ice follows
    Wu et al. (2026), https://doi.org/10.1063/5.0352650, within their uncertainty of 3.2 %.
    """
    temperature = np.array([187.66, 190.0, 195.0, 200.0, 205.0, 210.0, 212.87])
    known = np.array([0.232, 0.27105, 0.37274, 0.50340, 0.66867, 0.87473, 1.01325])  # [bar]
    np.testing.assert_allclose(_h2s_pressure(temperature), known, rtol=0.01)
    # ice: Eq. (31) of Wu et al. (2026); the law of the liquid lies 7 to 24 % above it
    cold = np.array([165.0, 170.0, 175.0, 180.0])
    ice = np.array([0.03226, 0.05231, 0.08235, 0.12622])  # [bar]
    np.testing.assert_allclose(_h2s_pressure(cold), ice, rtol=0.032)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        fine = np.linspace(165.0, 213.0, 200)
        law = _h2s_pressure(fine)
        ax.semilogy(fine, law, '-', label='VULCAN')
        ax.semilogy(fine, law / 10.0, ':', label='same law read in mm Hg')
        ax.semilogy(temperature[1:-1], known[1:-1], 'o', mfc='none', label='NIST WebBook')
        ax.semilogy(cold, ice, '^', mfc='none', label='ice, Wu et al. (2026)')
        ax.semilogy(
            temperature[[0, -1]],
            known[[0, -1]],
            's',
            mfc='none',
            label='triple and boiling point',
        )
        ax.set_xlabel('Temperature [K]')
        ax.set_ylabel('Saturation pressure [bar]')
        ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.0), ncol=2)
        return fig

    validation_plot(figure, 'saturation_h2s')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_h2s_melts_where_the_law_changes_from_ice_to_liquid():
    """At 187.6 K the pressure is continuous and the heat from its slope drops by the heat of fusion.

    R T^2 dln(p)/dT is the heat of sublimation below the triple point and the heat of
    vaporisation above it, so their difference is the heat of fusion, 2381.4 J mol-1 in Wu et al.
    (2026), https://doi.org/10.1063/5.0352650. It is below 4 J mol-1 if both sides use the same
    law, which happens when the change of the law moves by more than 0.1 K.
    """
    below, above = np.array([187.5, 187.6]), np.array([187.601, 187.701])
    heat = [
        scipy.constants.R
        * np.mean(t) ** 2
        * np.diff(np.log(_h2s_pressure(t)))[0]
        / np.diff(t)[0]
        for t in (below, above)
    ]
    assert heat[0] - heat[1] == pytest.approx(2381.4, rel=0.1)  # [J mol-1]
    ice, liquid = _h2s_pressure([187.6, 187.601])
    assert ice == pytest.approx(liquid, rel=0.005)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_steam_has_the_viscosity_of_the_iapws_release(validation_plot):
    """Particles fall through steam at the speed that the IAPWS release R12-08 demands.

    Reference: Table 4 of the release, https://iapws.org/relguide/viscosity.html, at a density of
    1 kg m-3. This density changes the viscosity by up to 0.74 %, which sets the tolerance. The
    square-root law of Cloutman (2000), https://doi.org/10.2172/793685, is far outside it.
    """
    temperature = np.array([433.15, 873.15, 1173.15])
    known = 1e-5 * np.array([14.538324, 32.619287, 44.217245])  # [g cm-1 s-1]
    np.testing.assert_allclose(_steam_viscosity_from_fall(temperature), known, rtol=0.01)
    assert np.all(1.6e-5 * temperature**0.5 > 1.2 * known)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        fine = np.linspace(273.16, 1200.0, 200)
        ax.plot(fine, 1e4 * _steam_viscosity_from_fall(fine), '-', label='VULCAN')
        ax.plot(fine, 1e4 * 1.6e-5 * fine**0.5, ':', label=r'$1.6\times10^{-5}\,T^{1/2}$')
        ax.plot(temperature, 1e4 * known, 'o', mfc='none', label='IAPWS R12-08, Table 4')
        ax.set_xlabel('Temperature [K]')
        ax.set_ylabel(r'Viscosity [$10^{-4}$ g cm$^{-1}$ s$^{-1}$]')
        ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.0), ncol=2)
        return fig

    validation_plot(figure, 'viscosity_steam')


@pytest.mark.parametrize('temperature', [100.0, 134.1, 249.9, -300.0, np.nan])
def test_steam_colder_than_the_range_of_the_law_is_refused(temperature):
    """The law turns negative below 134 K, so a layer below 250 K stops the set-up."""
    with pytest.raises(ValueError, match='250 K'):
        _steam_viscosity_from_fall([300.0, temperature])
    assert _steam_viscosity_from_fall([250.0])[0] == pytest.approx(8.33e-5, rel=1e-3)


def test_cold_steam_without_particles_is_accepted():
    """With no particle there is nothing to fall, so no viscosity is needed at 240 K."""
    make_atm, atm = _layers([240.0, 240.0], atm_base='H2O', non_gas_sp=[])
    make_atm.settling_velocity(atm)
    assert not np.any(atm.vs)
    make_atm.cfg.non_gas_sp = ['H2O']
    atm.rho_p, atm.r_p, atm.g[:] = {'H2O': 1.0}, {'H2O': 1e-3}, 1000.0
    with pytest.raises(ValueError, match='250 K'):  # the same steam with a particle
        make_atm.settling_velocity(atm)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_sulfuric_acid_saturates_with_the_heat_and_entropy_of_ayers_et_al():
    """ln(p / atm) = dS / R - dH / (R T), with dH and dS of vaporization from the paper.

    Ayers et al. (1980, doi:10.1029/GL007i006p00433) give 84.4 kJ/mol and 135.2 J/K/mol from 338
    to 445 K. Their last digits move the pressure by up to 2.5 %.
    """
    temperature = np.array([338.0, 445.0])
    make_atm, atm = _layers(temperature, condense_sp=['H2SO4'])
    make_atm.sp_sat(atm)
    ln_p = np.log(atm.sat_p['H2SO4'] / 1.01325e6)  # p from [dyn cm-2] to [atm]
    gas_constant = scipy.constants.R
    expected = 135.2 / gas_constant - 84.4e3 / (gas_constant * temperature)
    np.testing.assert_allclose(ln_p, expected, atol=0.025)
    heat = gas_constant * np.diff(ln_p) / np.diff(-1.0 / temperature)
    np.testing.assert_allclose(heat, 84.4e3, rtol=1e-3)


@pytest.mark.physics_invariant
def test_water_has_a_saturation_pressure_at_every_temperature_around_melting():
    """The laws of ice and liquid meet at 273.0 K, where the pressure is 6.11 mbar."""
    make_atm, atm = _layers([272.9, 273.0, 273.1], condense_sp=['H2O'])
    make_atm.sp_sat(atm)
    pressure = atm.sat_p['H2O']
    assert pressure[1] == pytest.approx(6112.1, rel=1e-3)  # [dyn cm-2]
    assert np.all(np.diff(pressure) > 0)
    atm.Tco = np.array([273, 280, 290])  # a temperature given without a decimal point
    make_atm.sp_sat(atm)
    assert atm.sat_p['H2O'][0] == pressure[1]


def _started(**settings):
    """Mixing ratios of H2O at the start of a run with 3 layers, and their saturation values."""
    make_atm, atm = _layers(
        [1000.0, 190.0, 1000.0],
        use_condense=True,
        condense_sp=['H2O'],
        atom_list=['H', 'O', 'C', 'He'],
        **settings,
    )
    cfg = make_atm.cfg
    atm.M = atm.n_0 = atm.pco / (kb * atm.Tco)
    make_atm.sp_sat(atm)
    var = build_atm.InitialAbun(cfg).ini_y(store.Variables(cfg), atm)
    return var.ymix[:, spec_list.index('H2O')], atm


def test_the_cold_trap_at_the_start_is_off_by_default():
    """Switched on, it dries the layer of the trap and the layers above it."""
    mix = {'const_mix': {'H2': 0.999, 'H2O': 0.001}, 'ini_mix': 'const_mix'}
    x, _ = _started(**mix)
    np.testing.assert_allclose(x, 0.001, rtol=1e-12)
    x, atm = _started(use_ini_cold_trap=True, **mix)
    assert atm.sat_mix['H2O'][1] < 1e-3 / 2
    np.testing.assert_allclose(x[1:], atm.sat_mix['H2O'][1], rtol=1e-3)
    assert x[0] == pytest.approx(0.001, rel=1e-12)
    assert atm.conden_min_lev == {'H2O': 1}


@pytest.mark.parametrize('ini_mix', ['vulcan_ini', 'table'])
def test_a_start_from_a_file_keeps_its_composition(tmp_path, ini_mix):
    """The cold trap leaves the composition of an earlier run and of a table as it is."""
    path = tmp_path / 'start'
    if ini_mix == 'table':
        path.write_text('# mixing ratios\nPressure H2 H2O\n' + '1e6 0.999 0.001\n' * 3)
    else:
        n = Config().P_b / (kb * 190.0)  # [cm-3], so that H2O is far above saturation
        y = np.zeros((3, len(spec_list)))
        y[:, spec_list.index('H2')], y[:, spec_list.index('H2O')] = 0.999 * n, 0.001 * n
        path.write_bytes(pickle.dumps({'variable': {'species': spec_list, 'y': y}}))
    x, atm = _started(use_ini_cold_trap=True, ini_mix=ini_mix, vul_ini=str(path))
    assert atm.sat_mix['H2O'][1] < 1e-3 / 2  # a cold trap would act in the middle layer
    np.testing.assert_allclose(x, 0.001, rtol=1e-12)


def test_fastchem_columns_at_equilibrium(tmp_path, monkeypatch, caplog):
    """Propyne and allene have distinct FastChem names. H2CS has no column and starts at zero."""
    gases = ['H2', 'CH3CCH', 'CH2CCH2', 'H2CS']
    monkeypatch.setattr(build_atm, 'species', gases)
    monkeypatch.setattr(build_atm, 'FASTCHEM_DIR', tmp_path)
    output = tmp_path / 'output'
    output.mkdir()
    (output / 'vulcan_EQ.dat').write_text(
        'C3H4 H2 CH3C2H\n0.002 0.997 0.001\n0.003 0.993 0.004\n'
    )
    make_atm, atm = _layers([1200.0, 900.0], ini_mix='eq')
    atm.M = atm.pco / (kb * atm.Tco)
    initial = build_atm.InitialAbun(make_atm.cfg)
    monkeypatch.setattr(initial, 'ini_fc', lambda var, atm: None)
    var = initial.ini_y(store.Variables(make_atm.cfg), atm)

    missing = gases.index('H2CS')
    np.testing.assert_array_equal(var.y_ini[:, missing], 0.0)
    np.testing.assert_array_equal(var.ymix[:, missing], 0.0)
    for gas, expected in (
        ('CH3CCH', [0.001, 0.004]),
        ('CH2CCH2', [0.002, 0.003]),
        ('H2', [0.997, 0.993]),
    ):
        np.testing.assert_allclose(var.ymix[:, gases.index(gas)], expected, rtol=1e-14)
    assert (
        build_atm.log.name,
        logging.WARNING,
        'H2CS not included in fastchem.',
    ) in caplog.record_tuples


def test_a_fourth_column_of_the_boundary_file_is_ignored(tmp_path):
    """PROTEUS writes the fixed mixing ratio as a fourth column; the configuration holds it."""
    path = tmp_path / 'BC_bot.txt'
    path.write_text('H2O 2e9 0.3 5e-4\n')
    make_atm, atm = _layers([288.0], use_botflux=True, bot_BC_flux_file=str(path))
    make_atm.BC_flux(atm)
    assert atm.bot_flux[spec_list.index('H2O')] == pytest.approx(2e9, rel=1e-12)
    assert atm.bot_vdep[spec_list.index('H2O')] == pytest.approx(0.3, rel=1e-12)


def test_a_boundary_row_without_deposition_velocity_is_refused(tmp_path):
    """A row with 2 of the 3 columns stops the set-up and leaves the flux of its species at zero."""
    path = tmp_path / 'BC_bot.txt'
    path.write_text('H2O 2e9\n')
    make_atm, atm = _layers([288.0], use_botflux=True, bot_BC_flux_file=str(path))
    with pytest.raises(ValueError, match='expected 3, got 2'):
        make_atm.BC_flux(atm)
    assert not np.any(atm.bot_flux)


def test_the_boundary_file_of_the_earth_works_with_fixed_mixing_ratios(monkeypatch):
    """The shipped file has 3 columns; the fixed mixing ratios stand in the configuration."""
    path = VULCAN_DIR + 'atm/BC_bot_Earth.txt'
    with open(path) as f:
        names = [line.split()[0] for line in f if line.strip() and line[0] != '#']
    monkeypatch.setattr(build_atm, 'species', names)  # a network with every gas of the file
    fixed = {'use_fix_sp_bot': {'CO': 1e-7}}
    make_atm, atm = _layers([288.0], use_botflux=True, bot_BC_flux_file=path, **fixed)
    make_atm.BC_flux(atm)
    for sp, flux, velocity in (('CO', 3.7e11, 0.03), ('CH4', 1.6e11, 0.0), ('HNO3', 0.0, 4.0)):
        assert atm.bot_flux[names.index(sp)] == pytest.approx(flux, rel=1e-12)  # [cm-2 s-1]
        assert atm.bot_vdep[names.index(sp)] == pytest.approx(velocity, rel=1e-12)  # [cm s-1]

    # without `use_botflux` no file is read
    make_atm, atm = _layers([288.0], bot_BC_flux_file='no such file', **fixed)
    make_atm.BC_flux(atm)
    assert not np.any(atm.bot_flux) and not np.any(atm.bot_vdep)


@pytest.mark.physics_invariant
def test_helium_keeps_its_own_thermal_diffusion_factor_in_hydrogen():
    """In H2, helium has a factor of 0.145 and every heavier gas has 0.25.

    Reference: Tsai et al. (2021), ApJ 923, 264, Appendix A. A positive factor drives a gas
    towards the colder side. He has 4.003 g/mol, just above the limit of the general rule.
    """
    make_atm, atm = _layers([1000.0, 900.0], atm_base='H2', use_moldiff=True)
    atm.n_0[:] = 1e15
    make_atm.mol_diff(atm)
    factors = dict(zip(spec_list, atm.alpha))
    own = [factors.pop(name) for name in ('He', 'H', 'H2')]
    np.testing.assert_allclose(own, [0.145, -0.1, 0.0], rtol=1e-12)
    assert set(factors.values()) == {0.25}
