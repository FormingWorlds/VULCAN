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
def test_sulfuric_acid_saturates_with_the_heat_and_entropy_of_ayers_et_al(validation_plot):
    """ln(p / atm) = dS / R - dH / (R T), with dH and dS of vaporization from the paper.

    Ayers et al. (1980, doi:10.1029/GL007i006p00433) give 84.4 kJ/mol and 135.2 J/K/mol from 338
    to 445 K. Their last digits move the pressure by up to 2.5 %.
    """
    temperature = np.linspace(338.0, 445.0, 8)
    pressure = _saturation('H2SO4', temperature)  # [bar]
    gas_constant = scipy.constants.R
    expected = 135.2 / gas_constant - 84.4e3 / (gas_constant * temperature)  # ln(p / atm)
    published = 1.01325 * np.exp(expected)  # [bar]
    np.testing.assert_allclose(np.log(pressure), np.log(published), rtol=0, atol=0.025)
    heat = gas_constant * np.diff(np.log(pressure)) / np.diff(-1.0 / temperature)
    np.testing.assert_allclose(heat, 84.4e3, rtol=1e-3)

    def figure():
        import matplotlib.pyplot as plt

        fig, (top, bottom) = plt.subplots(
            2, 1, sharex=True, figsize=(6.4, 5.2), height_ratios=(3, 2), layout='constrained'
        )
        top.semilogy(temperature, published, '-', label='Ayers et al. (1980)')
        top.semilogy(temperature, pressure, 'o', mfc='none', label='VULCAN')
        top.set_ylabel('Pressure [bar]')
        fig.legend(loc='outside upper center', ncol=2)
        bottom.plot(temperature, 100 * (pressure / published - 1), 'o', color='C1', mfc='none')
        for limit in (-0.025, 0.025):
            bottom.axhline(
                100 * np.expm1(limit), ls='--', color=plt.rcParams['text.color'], lw=1
            )
        bottom.set(xlabel='Temperature [K]', ylabel='Diff. [%]', ylim=(-4, 4))
        return fig

    validation_plot(figure, 'saturation_sulfuric_acid')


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


def _started(bottom=1000.0, **settings):
    """Mixing ratios of H2O at the start of a run with 3 layers, and their saturation values.

    The layers have the temperature `bottom`, 190 and 1000 K.
    """
    make_atm, atm = _layers(
        [bottom, 190.0, 1000.0],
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


@pytest.mark.parametrize(
    'bottom, trap, humidity', [(1000.0, 1, 1.0), (310.0, 1, 0.4), (250.0, 0, 0.4)]
)
def test_the_cold_trap_at_the_start_is_off_by_default(bottom, trap, humidity):
    """Switched on, it dries the layer of the trap and the layers above it.

    The trap is the saturated layer with the smallest ratio of saturation pressure to pressure:
    a bottom layer at 250 K traps more water than the colder layer above it, one at 310 K less.
    """
    mix = {'const_mix': {'H2': 0.999, 'H2O': 0.001}, 'ini_mix': 'const_mix'}
    x, _ = _started(bottom, **mix)
    np.testing.assert_allclose(x, 0.001, rtol=1e-12)
    x, atm = _started(bottom, use_ini_cold_trap=True, humidity=humidity, **mix)
    ratio = humidity * np.minimum(1.0, atm.sat_p['H2O'] / atm.pco)
    np.testing.assert_allclose(atm.sat_mix['H2O'], ratio, rtol=1e-12)
    assert (ratio[0] < 1e-3) == (bottom < 1000)
    assert ratio[trap] < min(1e-3, ratio[1 - trap]) / 1.5
    np.testing.assert_allclose(x[trap:], ratio[trap], rtol=1e-3)
    assert x[0] == pytest.approx(min(0.001, ratio[0]), rel=1e-3)
    assert atm.conden_min_lev == {'H2O': trap}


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


# reference pair of each background gas: A [atm cm2 s-1 K-s], s, S [K] and the range of the fit [K]
MEASURED_PAIRS = {
    ('H2', 'CH4'): (3.13e-5, 1.765, 0.0, 293.0, 3000.0),
    ('N2', 'CH4'): (1.00e-5, 1.750, 0.0, 298.0, 3000.0),
    ('O2', 'CH4'): (1.68e-5, 1.695, 44.2, 294.0, 1100.0),
    ('CO2', 'H2'): (3.14e-5, 1.750, 11.7, 200.0, 550.0),
}


def _diffusion_in(base, gas, temperature):
    """Diffusion coefficient times pressure [atm cm2 s-1] of `gas` in `base`, at each T [K]."""
    values = []
    for t in np.atleast_1d(temperature):
        make_atm, atm = _layers([t, t], atm_base=base, use_moldiff=True)
        atm.n_0[:] = scipy.constants.atm * 10.0 / (kb * t)  # 1 atm in dyn cm-2
        make_atm.mol_diff(atm)
        values.append(atm.Dzz[0, spec_list.index(gas)])
    return np.array(values)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_gases_diffuse_at_the_measured_rate_in_each_background_gas(validation_plot):
    """CH4 in H2, N2 and O2, and H2 in CO2, diffuse as fast as measured.

    Reference: Marrero and Mason (1972), https://doi.org/10.1063/1.3253094, Eq. (4.3-2) with the
    parameters of Table 13: p D = A T^s exp(-S / T). The tolerance is 3 % for CH4 and 5 % for H2 in
    CO2. The laws for N2 and O2, the closest ones, differ by more than 6 % above 400 K.
    """

    def measured(pair, temperature):
        a, s, sutherland, _, _ = MEASURED_PAIRS[pair]
        return a * temperature**s * np.exp(-sutherland / temperature)

    for pair, (_, _, _, low, high) in MEASURED_PAIRS.items():
        grid = np.geomspace(low, high, 6)
        np.testing.assert_allclose(
            _diffusion_in(*pair, grid),
            measured(pair, grid),
            rtol=0.05 if pair == ('CO2', 'H2') else 0.03,
            err_msg=str(pair),
        )
    grid = np.geomspace(400.0, 1100.0, 6)
    assert np.all(measured(('O2', 'CH4'), grid) > 1.06 * measured(('N2', 'CH4'), grid))
    at_500 = [_diffusion_in(base, 'CH4', 500.0)[0] for base in ('H2', 'N2', 'O2', 'CO2')]
    assert at_500[0] > 2.8 * max(at_500[1:])  # the lightest background gas

    def figure():
        import matplotlib.pyplot as plt

        fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(6.4, 5.6))
        for i, (pair, (_, _, _, low, high)) in enumerate(MEASURED_PAIRS.items()):
            base, gas = (name.replace('2', '$_2$').replace('4', '$_4$') for name in pair)
            line, points = np.linspace(low, high, 20), np.geomspace(low, high, 6)
            top.semilogy(
                line, measured(pair, line), '-', color=f'C{i}', label=f'{gas} in {base}'
            )
            top.semilogy(points, _diffusion_in(*pair, points), 'o', mfc='none', color=f'C{i}')
            ratio = _diffusion_in(*pair, line) / measured(pair, line)
            bottom.plot(line, 100 * (ratio - 1), '-', color=f'C{i}')
        top.set_ylabel('$p\\,D$ [atm cm$^2$ s$^{-1}$]')
        top.legend(loc='lower left', bbox_to_anchor=(0.0, 1.0), ncol=2)
        bottom.set(xlabel='Temperature [K]', ylabel='Difference [%]', ylim=(-8, 8))
        bottom.set_yticks([-5, 0, 5])
        for limit in (-5, -3, 3, 5):
            bottom.axhline(limit, color=plt.rcParams['text.color'], ls='--', lw=0.8)
        return fig

    validation_plot(figure, 'diffusion_background_gases')


def test_the_diffusion_between_two_layers_takes_their_mean_temperature_and_density():
    """D goes with T^s / n: each interface takes the mean T and the mean n of its 2 layers.

    The layers have 300, 500 and 900 K and 1, 3 and 3 times the density of 1 atm at 400 K. So the
    interfaces have 400 and 700 K, at 2 and 5.25 times the pressure of 1 atm.
    """
    make_atm, atm = _layers([300.0, 500.0, 900.0], atm_base='H2', use_moldiff=True)
    atm.n_0[:] = np.array([1, 3, 3]) * scipy.constants.atm * 10.0 / (kb * 400.0)  # [cm-3]
    make_atm.mol_diff(atm)
    expected = _diffusion_in('H2', 'CH4', [400.0, 700.0]) / [2, 5.25]
    diffusion = atm.Dzz[:, spec_list.index('CH4')]
    np.testing.assert_allclose(diffusion, expected, rtol=1e-12)
    # Marrero and Mason (1972), Table 13, with the interface pressures in atm.
    a, exponent, *_ = MEASURED_PAIRS['H2', 'CH4']
    measured = a * np.array([400.0, 700.0]) ** exponent / [2.0, 5.25]
    np.testing.assert_allclose(diffusion, measured, rtol=0.03)
    of_the_layer_below = _diffusion_in('H2', 'CH4', [300.0, 500.0]) / [3 / 4, 15 / 4]
    assert np.all(np.abs(diffusion / of_the_layer_below - 1) > 0.2)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('base, mass', [('N2', 28.014), ('O2', 32.0), ('CO2', 44.0)])
def test_light_gases_diffuse_faster_and_towards_the_warm_side(base, mass):
    """D scales with (1/m + 1/m_base)^0.5, and only H, H2 and He have a negative thermal factor.

    Reference: the kinetic theory of a trace gas, D ~ (reduced mass)^-0.5 at equal cross
    section; Banks and Kockarts (1973), Eq. (15.27). Without the mass of the background gas the
    ratio of H2 to CO2 in N2 is 4.67 and not 3.02.
    """
    make_atm, atm = _layers([400.0, 400.0], atm_base=base, use_moldiff=True)
    atm.n_0[:] = 1e15
    make_atm.mol_diff(atm)
    light, heavy = spec_list.index('H2'), spec_list.index('CO2')
    masses = 2.016, 44.01
    expected = np.sqrt((1 / masses[0] + 1 / mass) / (1 / masses[1] + 1 / mass))
    assert atm.Dzz[0, light] / atm.Dzz[0, heavy] == pytest.approx(expected, rel=2e-3)
    warm = {sp for sp, factor in zip(spec_list, atm.alpha) if factor < 0}
    assert warm == {'H', 'H2', 'He'}


def test_an_unknown_background_gas_is_refused():
    """Neither diffusion nor settling has data for a background of CH4."""
    make_atm, atm = _layers(
        [400.0, 400.0], atm_base='CH4', use_moldiff=True, non_gas_sp=['H2O']
    )
    atm.n_0[:] = 1e15
    atm.rho_p, atm.r_p = {'H2O': 1.0}, {'H2O': 1e-3}
    with pytest.raises(OSError, match='atm_base'):
        make_atm.mol_diff(atm)
    with pytest.raises(OSError, match="viscosity.*atm_base.*'CH4'"):
        make_atm.settling_velocity(atm)
    assert not np.any(atm.Dzz) and not np.any(atm.vs)


def _viscosity_from_fall(base, temperature):
    """Viscosity [uPa s] of `base` from the fall speed of a particle in it."""
    rho, radius, gravity = 3.0, 2e-3, 1000.0  # [g cm-3], [cm], [cm s-2]
    make_atm, atm = _layers([2000.0, *temperature], atm_base=base, non_gas_sp=['H2O'])
    atm.rho_p, atm.r_p = {'H2O': rho}, {'H2O': radius}
    atm.g[:] = gravity
    make_atm.settling_velocity(atm)
    # law of Stokes, v = -2 rho r^2 g / (9 mu); 1 g cm-1 s-1 is 1e5 uPa s
    return -2.0 / 9.0 * rho * radius**2 * gravity / atm.vs[:, spec_list.index('H2O')] * 1e5


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_particles_fall_through_each_gas_at_the_speed_of_its_viscosity(validation_plot, caplog):
    """The fall gives the viscosity [uPa s] at 300, 500, 700 and 1000 K and 1 bar.

    Reference: Lemmon et al., Thermophysical Properties of Fluid Systems, NIST Chemistry WebBook,
    https://doi.org/10.18434/T4D303. CO2 takes the law of N2, which is 19 % too viscous at 300 K
    and 4 % too thin at 1000 K. The viscosity of O2 is 15 to 18 % above that of N2.
    """
    temperature = np.array([300.0, 500.0, 700.0, 1000.0])
    known = {
        'N2': [17.890, 26.063, 32.833, 41.543],
        'O2': [20.652, 30.486, 38.653, 49.116],
        'CO2': [15.003, 23.923, 31.533, 41.182],
    }
    for base, values in known.items():
        caplog.clear()
        viscosity = _viscosity_from_fall(base, temperature)
        rtol = 0.20 if base == 'CO2' else 0.05
        np.testing.assert_allclose(viscosity, values, rtol=rtol, err_msg=base)
        assert np.all(np.diff(viscosity) > 0)  # a gas gets more viscous when it gets warmer
        assert ('NO CO2 viscosity' in caplog.text) == (base == 'CO2')
    fine = np.linspace(300.0, 1000.0, 60)
    np.testing.assert_array_equal(
        _viscosity_from_fall('CO2', fine), _viscosity_from_fall('N2', fine)
    )

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        laws = (('N2', '-', 'N$_2$ and CO$_2$'), ('O2', '--', 'O$_2$'))
        for i, (base, style, name) in enumerate(laws):
            law = _viscosity_from_fall(base, fine)
            ax.plot(fine, law, style, color=f'C{i}', label=f'VULCAN, {name}')
        for (base, values), marker, i in zip(known.items(), 'os^', (0, 1, 2)):
            name = base.replace('2', '$_2$')
            ax.plot(
                temperature, values, marker, mfc='none', color=f'C{i}', label=f'NIST, {name}'
            )
        ax.set(xlabel='Temperature [K]', ylabel=r'Viscosity [$\mu$Pa s]')
        ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.0), ncol=2)
        return fig

    validation_plot(figure, 'viscosity_background_gases')


def test_fall_speed_scales_with_gravity_at_each_interface():
    """Stokes speed varies with the mean gravity of the two adjacent layers."""
    make_atm, atm = _layers([400.0] * 4, atm_base='N2', non_gas_sp=['H2O'])
    atm.rho_p, atm.r_p = {'H2O': 3.0}, {'H2O': 2e-3}
    solid = spec_list.index('H2O')
    atm.g[:] = 1000.0  # cm/s2
    make_atm.settling_velocity(atm)
    reference = atm.vs[:, solid].copy()
    assert np.all(reference < 0)
    atm.g[:] = np.linspace(1000.0, 700.0, 4)
    make_atm.settling_velocity(atm)
    ratio = (atm.g[:-1] + atm.g[1:]) / 2000.0
    np.testing.assert_allclose(atm.vs[:, solid] / reference, ratio, rtol=1e-12)


def test_a_particle_without_size_is_refused():
    """A condensate that has a density but no radius stops the set-up, and nothing falls."""
    make_atm, atm = _layers([400.0, 400.0], atm_base='N2', non_gas_sp=['H2O'])
    atm.rho_p, atm.r_p = {'H2O': 1.0}, {}
    with pytest.raises(ValueError, match='H2O has not been prescribed size'):
        make_atm.settling_velocity(atm)
    assert not np.any(atm.vs)


def _saturation(gas, temperature):
    """Saturation pressure [bar] of `gas` at each temperature [K]."""
    make_atm, atm = _layers(temperature, condense_sp=[gas])
    make_atm.sp_sat(atm)
    return atm.sat_p[gas] / 1e6


def _sulfur_over_liquid(temperature):
    """Pressures [bar] of S2 to S8 over liquid sulfur, Lyons (2008), Eq. (2) and Table 1."""
    fits = {
        'S2': (7.0240, 6091.2),
        'S3': (6.3428, 6202.2),
        'S4': (6.0028, 6047.5),
        'S5': (5.1609, 4714.8),
        'S6': (4.8039, 3814.1),
        'S7': (5.2127, 4113.6),
        'S8': (4.1879, 3269.1),
    }
    return {sp: 1.01325 * 10 ** (a - b / temperature) for sp, (a, b) in fits.items()}


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_sulfur_vapour_has_the_pressures_over_liquid_and_solid_sulfur(validation_plot):
    """S2 and S8 over liquid sulfur at 420 to 700 K, and over solid sulfur at 250 to 360 K.

    Reference: Lyons (2008), J. Sulfur Chem. 29, 269, https://doi.org/10.1080/17415990802195615.
    Liquid: Eq. (2) with Table 1. Solid: Eq. (4), the share of the gas over the liquid times the
    measured total over orthorhombic sulfur, the stable solid below 368 K. The law for the liquid
    lies more than a factor of 2 above the solid at 300 K, so the 2 branches cannot be exchanged.
    """
    warm, cold = np.linspace(420.0, 700.0, 8), np.linspace(250.0, 360.0, 8)

    def over_solid(gas):
        parts = _sulfur_over_liquid(cold)
        total = 1.01325 * 10 ** (8.7832 - 5166.0 / cold)  # orthorhombic sulfur
        return total * parts[gas] / sum(parts.values())

    for gas, rtol in (('S8', 0.05), ('S2', 0.10)):
        liquid = _sulfur_over_liquid(warm)[gas]
        np.testing.assert_allclose(_saturation(gas, warm), liquid, rtol=rtol, err_msg=gas)
        np.testing.assert_allclose(_saturation(gas, cold), over_solid(gas), rtol=0.25)
        assert _sulfur_over_liquid(300.0)[gas] > 2 * _saturation(gas, [300.0])[0]
        near = np.array([412.9, 413.0, 413.1])  # the 2 laws meet
        np.testing.assert_allclose(
            _saturation(gas, near), _sulfur_over_liquid(near)[gas], rtol=0.03
        )

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        fine = np.linspace(250.0, 700.0, 120)
        for i, (gas, name) in enumerate((('S8', 'S$_8$'), ('S2', 'S$_2$'))):
            law, colour = _saturation(gas, fine), f'C{i}'
            ax.semilogy(fine, law, '-', color=colour, label=f'VULCAN, {name}')
            liquid = _sulfur_over_liquid(warm)[gas]
            ax.semilogy(warm, liquid, 'o', mfc='none', color=colour, label=f'liquid, {name}')
            ax.semilogy(
                cold, over_solid(gas), '^', mfc='none', color=colour, label=f'solid, {name}'
            )
        ax.set(xlabel='Temperature [K]', ylabel='Saturation pressure [bar]')
        ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.0), ncol=2)
        return fig

    validation_plot(figure, 'saturation_sulfur')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_ammonia_and_carbon_have_the_saturation_pressures_of_the_tables(validation_plot):
    """NH3 has 0.0605 bar at 195.49 K (near its triple point) and 1 atm at 239.83 K.

    Reference: the NIST Chemistry WebBook, https://doi.org/10.18434/T4D303, for NH3, and the
    NIST-JANAF tables, https://doi.org/10.18434/T42S31, for C(g): p = 1 bar times the formation
    constant. The slope of C is its heat of sublimation, 717 kJ mol-1 at 2000 K.
    """
    nh3_t, nh3_p = [195.49, 239.83], [0.060534, 1.01303]  # [K], [bar]
    np.testing.assert_allclose(_saturation('NH3', nh3_t), nh3_p, rtol=0.02)
    temperature = np.array([1500.0, 2000.0, 2500.0, 3000.0, 3500.0])
    c_p = 10 ** np.array([-16.765, -10.517, -6.780, -4.296, -2.528])  # [bar]
    np.testing.assert_allclose(_saturation('C', temperature), c_p, rtol=0.10)
    near = np.array([1990.0, 2010.0])
    slope = np.diff(np.log(_saturation('C', near)))[0] / np.diff(1.0 / near)[0]
    assert -slope * scipy.constants.R == pytest.approx(716.6e3, rel=0.01)  # [J mol-1]

    def figure():
        import matplotlib.pyplot as plt

        fig, (left, right) = plt.subplots(1, 2, figsize=(7.4, 4.2))
        known = (
            (left, 'NH3', nh3_t, nh3_p, 'NH$_3$'),
            (right, 'C', temperature, c_p, 'C'),
        )
        for ax, gas, points, values, name in known:
            fine = np.linspace(points[0], points[-1], 60)
            ax.semilogy(fine, _saturation(gas, fine), '-', label=f'VULCAN, {name}')
            ax.semilogy(points, values, 'o', mfc='none', label=f'tables, {name}')
            ax.set_xlabel('Temperature [K]')
            ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.0))
        left.set_ylabel('Saturation pressure [bar]')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'saturation_ammonia_carbon')


def test_a_gas_without_saturation_data_is_refused():
    """CO has no law, so a run that lets it condense stops before it takes a step."""
    make_atm, atm = _layers([60.0], condense_sp=['CO'])
    with pytest.raises(OSError, match='No saturation vapor data for CO'):
        make_atm.sp_sat(atm)
    assert 'CO' not in atm.sat_p


def _profiles(tmp_path, table, **settings):
    """Set-up object and atmosphere of 5 layers, 1e6 to 1e2 dyn cm-2, on the profiles of `table`."""
    path = tmp_path / 'profile.txt'
    path.write_text(table)
    cfg = Config()
    cfg.nz, cfg.P_b, cfg.P_t = 5, 1e6, 1e2
    cfg.atm_type, cfg.atm_file = 'file', str(path)
    for key, value in settings.items():
        assert hasattr(cfg, key) or key == 'K_deep', key  # `K_deep` has no default
        setattr(cfg, key, value)
    make_atm, atm = build_atm.Atm(cfg), store.AtmData(cfg)
    return make_atm, make_atm.f_pico(atm)


PROFILE = '# [dyn cm-2] [K] [cm2 s-1] [cm s-1]\nPressure Temp Kzz vz\n' + ''.join(
    f'{p:.3e} {t} {kzz} {vz}\n'
    for p, t, kzz, vz in [
        (1e6, 1500.0, 1e6, 4.0),
        (1e4, 1000.0, 1e8, 2.0),
        (1e2, 500.0, 1e9, 1.0),
    ]
)


@pytest.mark.parametrize('source', ['const', 'climate'])
def test_a_temperature_file_works_with_mixing_from_elsewhere(tmp_path, source):
    """T comes from the file; Kzz is the constant, or zero until the climate model gives it."""
    make_atm, atm = _profiles(tmp_path, PROFILE, Kzz_prof=source, const_Kzz=3e7)
    atm = make_atm.load_TPK(atm)
    # linear in pressure: 1e5 is 1 / 11 of the way from 1e4 to 1e6, 1e3 from 1e2 to 1e4
    step = 500.0 / 11
    expected = [1500.0, 1000.0 + step, 1000.0, 500.0 + step, 500.0]
    np.testing.assert_allclose(atm.Tco, expected, rtol=1e-12)
    np.testing.assert_allclose(atm.Kzz, 3e7 if source == 'const' else 0.0, rtol=1e-12)
    np.testing.assert_allclose(atm.n_0 * kb * atm.Tco, atm.pco, rtol=1e-12)
    make_atm.use_Kzz = False
    assert not np.any(make_atm.load_TPK(atm).Kzz)


def test_wind_and_mixing_come_from_the_file_and_can_be_switched_off(tmp_path):
    """Kzz and wind are read at the interfaces, linear in pressure; without the options they are 0.

    The interface between 1e6 and 1e5 dyn cm-2 lies at their geometric mean, 3.162e5 dyn cm-2.
    """
    both = dict(Kzz_prof='file', vz_prof='file')
    make_atm, atm = _profiles(tmp_path, PROFILE, use_Kzz=True, use_vz=True, **both)
    atm = make_atm.load_TPK(atm)
    share = (10**5.5 - 1e4) / (1e6 - 1e4)  # of the way from 1e4 to 1e6 dyn cm-2
    assert atm.Kzz[0] == pytest.approx(1e8 + share * (1e6 - 1e8), rel=1e-9)
    assert atm.vz[0] == pytest.approx(2.0 + share * 2.0, rel=1e-9)
    assert np.all(np.diff(atm.Kzz) > 0) and np.all(np.diff(atm.vz) < 0)

    for mixing, wind in ((False, False), (False, True), (True, False)):
        make_atm, off = _profiles(tmp_path, PROFILE, use_Kzz=mixing, use_vz=wind, **both)
        off = make_atm.load_TPK(off)
        np.testing.assert_array_equal(off.Kzz, atm.Kzz * mixing)
        np.testing.assert_array_equal(off.vz, atm.vz * wind)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_two_mixing_laws_have_their_published_values(tmp_path, validation_plot):
    """Kzz rises with p^-0.5 (JM16) and p^-0.4 (Pfunc) above a constant floor in the deep gas.

    JM16 is 1e5 cm2 s-1 at 300 mbar, the form of Moses et al. (2016),
    https://doi.org/10.3847/0004-637X/829/2/66. Pfunc is Eq. (28) of Tsai et al. (2021),
    https://doi.org/10.3847/1538-4357/ac29bc: `K_max` at the pressure `K_p_lev` [bar].
    """
    make_atm, atm = _profiles(tmp_path, PROFILE, Kzz_prof='JM16', use_Kzz=True, K_deep=2e5)
    atm = make_atm.load_TPK(atm)
    # interfaces at 10^-0.5, 10^-1.5, 10^-2.5 and 10^-3.5 bar; the floor acts at the first one
    np.testing.assert_allclose(atm.Kzz, [2e5, 3.0801e5, 9.7400e5, 3.0801e6], rtol=1e-4)
    p, jm16 = atm.pico[1:-1], atm.Kzz

    settings = dict(Kzz_prof='Pfunc', use_Kzz=True, K_max=1e6, K_p_lev=0.02)
    make_atm, atm = _profiles(tmp_path, PROFILE, **settings)
    atm = make_atm.load_TPK(atm)
    # 2 interfaces lie below the level of 0.02 bar
    np.testing.assert_allclose(atm.Kzz, [1e6, 1e6, 2.0913e6, 5.2531e6], rtol=1e-4)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2), layout='constrained')
        fine = np.logspace(0, -4, 60)  # [bar]
        laws = (
            ('JM16', np.maximum(1e5 * np.sqrt(0.3 / fine), 2e5), jm16),
            ('Pfunc', 1e6 * np.maximum(0.02 / fine, 1.0) ** 0.4, atm.Kzz),
        )
        for name, published, values in laws:
            (line,) = ax.loglog(published, fine, '-', label=f'law {name}')
            ax.plot(values, p / 1e6, 'o', color=line.get_color(), mfc='none')
        ax.plot([], [], 'o', color=plt.rcParams['text.color'], mfc='none', label='VULCAN')
        ax.set(xlabel='$K_{zz}$ [cm$^2$ s$^{-1}$]', ylabel='Pressure [bar]', ylim=(1, 1e-4))
        fig.legend(loc='outside upper center', ncol=3)
        return fig

    validation_plot(figure, 'eddy_mixing_laws')


@pytest.mark.parametrize(
    'setting, error, match',
    [
        ({'Kzz_prof': 'measured'}, OSError, 'Kzz_prof'),
        ({'vz_prof': 'measured'}, OSError, 'vz_prof'),
        ({'atm_type': 'measured'}, ValueError, 'atm_type'),
    ],
)
def test_an_unknown_profile_is_refused(tmp_path, setting, error, match):
    """The set-up stops before it derives a density from the profiles."""
    make_atm, atm = _profiles(tmp_path, PROFILE, **setting)
    before = atm.n_0.copy()
    with pytest.raises(error, match=match):
        make_atm.load_TPK(atm)
    np.testing.assert_array_equal(atm.n_0, before)


@pytest.mark.parametrize(
    'highest, lowest, deep, top',
    [
        (2e5, 5e2, 1800.0, 1700.0),
        (2e5, 1e2, 1800.0, 1700.0),
        (1e6, 5e2, 1800.0, 1700.0),
        (1e6, 1e2, 1800.0, 1700.0),
        (2e8, 2e7, 1700.0, 1700.0),
    ],
    ids=['both ends', 'bottom', 'top', 'whole column', 'too deep'],
)
def test_a_file_that_ends_inside_the_column_keeps_its_end_values(
    tmp_path, caplog, highest, lowest, deep, top
):
    """Beyond the lowest and the highest pressure of the file, T stays constant.

    The log says so for each column that reaches beyond the file at one end or at both.
    """
    table = '# units\nPressure Temp Kzz vz\n{:.0e} 1800. 1e6 0.\n{:.0e} 1700. 1e7 0.\n'
    make_atm, atm = _profiles(tmp_path, table.format(highest, lowest))
    atm = make_atm.load_TPK(atm)
    np.testing.assert_allclose(atm.Tco[[0, -1]], [deep, top], rtol=1e-12)
    inside = (atm.pco > lowest) & (atm.pco < highest)
    assert np.all((atm.Tco[inside] > 1700.0) & (atm.Tco[inside] < 1800.0))
    extended = (highest, lowest) != (1e6, 1e2)
    assert ('Constant extension is used' in caplog.text) == extended


def test_a_table_with_another_number_of_layers_is_refused(tmp_path):
    """A start table of 3 layers does not fit a column of 5, for T and for the composition."""
    table = '# start\nPressure Temp H2\n' + '1e6 1000. 1.\n' * 3
    make_atm, atm = _profiles(tmp_path, table, atm_type='table', ini_mix='table')
    make_atm.cfg.vul_ini = make_atm.cfg.atm_file
    with pytest.raises(ValueError, match='different layers'):
        make_atm.load_TPK(atm)
    atm.Tco, atm.M = np.full(5, 1000.0), atm.pco / (kb * 1000.0)
    var = store.Variables(make_atm.cfg)
    with pytest.raises(ValueError, match='different layers'):
        build_atm.InitialAbun(make_atm.cfg).ini_y(var, atm)
    assert not np.any(var.y)
