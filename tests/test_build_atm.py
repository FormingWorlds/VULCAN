"""Unit tests for vulcan.build_atm: saturation, viscosity and boundary files against their sources."""

from __future__ import annotations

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
    WebBook, https://doi.org/10.18434/T4D303. VULCAN has the curve of AGNI. The ice follows Wu et
    al. (2026), https://doi.org/10.1063/5.0352650, within their uncertainty of 3.2 %. The curve of
    the liquid, continued to the ice, lies 7 to 24 % above it.
    """
    temperature = np.array([187.66, 190.0, 195.0, 200.0, 205.0, 210.0, 212.87])
    known = np.array([0.232, 0.27105, 0.37274, 0.50340, 0.66867, 0.87473, 1.01325])  # [bar]
    np.testing.assert_allclose(_h2s_pressure(temperature), known, rtol=0.01)
    # ice: Eq. (31) of Wu et al. (2026)
    cold = np.array([165.0, 170.0, 175.0, 180.0])
    ice = np.array([0.03226, 0.05231, 0.08235, 0.12622])  # [bar]
    np.testing.assert_allclose(_h2s_pressure(cold), ice, rtol=0.032)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        fine = np.linspace(165.0, 213.0, 200)
        law = _h2s_pressure(fine)
        ax.semilogy(fine, law, '-', label='VULCAN')
        ax.semilogy(fine, law / 10.0, ':', label='without the factor of 10')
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
def test_h2s_melts_where_the_curve_changes_from_ice_to_liquid():
    """At 187.7 K the pressure is continuous and the heat from its slope drops by the heat of fusion.

    R T^2 dln(p)/dT is the heat of sublimation below the triple point and the heat of
    vaporisation above it, so their difference is the heat of fusion, 2381.4 J mol-1 in Wu et al.
    (2026), https://doi.org/10.1063/5.0352650. It is below 30 J mol-1 if both sides lie on the same
    curve, which happens when the melting point moves by more than 0.1 K.
    """
    below, above = np.array([187.6, 187.7]), np.array([187.701, 187.801])
    heat = [
        scipy.constants.R
        * np.mean(t) ** 2
        * np.diff(np.log(_h2s_pressure(t)))[0]
        / np.diff(t)[0]
        for t in (below, above)
    ]
    assert heat[0] - heat[1] == pytest.approx(2381.4, rel=0.1)  # [J mol-1]
    ice, liquid = _h2s_pressure([187.7, 187.701])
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
    """The curves of ice and liquid meet at the triple point, 273.16 K and 6.117 mbar."""
    make_atm, atm = _layers([273.1, 273.16, 273.2], condense_sp=['H2O'])
    make_atm.sp_sat(atm)
    pressure = atm.sat_p['H2O']
    assert pressure[1] == pytest.approx(6116.57, rel=1e-3)  # [dyn cm-2]
    assert np.all(np.diff(pressure) > 0)
    atm.Tco = np.array([273, 280, 290])  # a temperature given without a decimal point
    make_atm.sp_sat(atm)
    assert atm.sat_p['H2O'][0] == pytest.approx(6036.47, rel=1e-3)


def _started(temperature=(1000.0, 190.0, 1000.0), **settings):
    """Mixing ratios of H2O at the start of a run with 3 layers, the atmosphere and the state."""
    settings = dict(use_condense=True, condense_sp=['H2O']) | settings
    make_atm, atm = _layers(temperature, atom_list=['H', 'O', 'C', 'He'], **settings)
    cfg = make_atm.cfg
    atm.M = atm.n_0 = atm.pco / (kb * atm.Tco)
    make_atm.sp_sat(atm)
    var = build_atm.InitialAbun(cfg).ini_y(store.Variables(cfg), atm)
    return var.ymix[:, spec_list.index('H2O')], atm, var


def test_the_cold_trap_at_the_start_is_off_by_default():
    """Switched on, it dries the layer of the trap and the layers above it."""
    mix = {'const_mix': {'H2': 0.999, 'H2O': 0.001}, 'ini_mix': 'const_mix'}
    x, *_ = _started(**mix)
    np.testing.assert_allclose(x, 0.001, rtol=1e-12)
    x, atm, _ = _started(use_ini_cold_trap=True, **mix)
    assert atm.sat_mix['H2O'][1] < 1e-3 / 2
    np.testing.assert_allclose(x[1:], atm.sat_mix['H2O'][1], rtol=1e-12)
    assert x[0] == pytest.approx(0.001, rel=1e-12)
    assert atm.conden_min_lev == {'H2O': 1}


@pytest.mark.physics_invariant
@pytest.mark.parametrize('water', [1e-3, 0.5, 0.9])
def test_the_cold_trap_at_the_start_leaves_a_layer_at_its_pressure(water):
    """The gas has the density p / (k T), a main gas ends at saturation, and He / H2 stays 0.25."""
    mix = {'H2': 0.8 * (1 - water), 'He': 0.2 * (1 - water), 'H2O': water}
    x, atm, var = _started(use_ini_cold_trap=True, ini_mix='const_mix', const_mix=mix)
    np.testing.assert_allclose(var.y.sum(axis=1), atm.n_0, rtol=1e-12)
    np.testing.assert_allclose(var.y, var.ymix * atm.n_0[:, None], rtol=1e-12)
    np.testing.assert_allclose(x[1:], atm.sat_mix['H2O'][1], rtol=1e-12)
    ratio = var.y[:, spec_list.index('He')] / var.y[:, spec_list.index('H2')]
    np.testing.assert_allclose(ratio, 0.25, rtol=1e-12)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'gases, temperature',
    [(['H2S', 'H2O'], 170.0), (['H2O', 'H2S'], 170.0), (['NH3', 'H2S'], 200.0)],
)
def test_the_cold_trap_at_the_start_holds_for_several_gases(monkeypatch, gases, temperature):
    """No gas starts above its limit in either order, also when the other one leaves a layer.

    At 170 K and 1 bar H2S can hold 0.052 and H2O 1e-6. 1 pass over the gases leaves the first one
    at 4 to 5 times its limit, and no reaction of H2S would remove the excess. At 200 K the limits
    of NH3 and H2S add up to 0.6, and 3 passes are too few.
    """
    names = [{'CO2': 'H2S', 'CO': 'NH3'}.get(sp, sp) for sp in spec_list]
    monkeypatch.setattr(build_atm, 'species', names)
    monkeypatch.setattr(store, 'spec_list', names)
    mix = {'H2': 0.08, 'He': 0.02} | dict(zip(gases, (0.5, 0.4)))
    settings = dict(use_ini_cold_trap=True, ini_mix='const_mix', const_mix=mix)
    _, atm, var = _started(
        (1000.0, temperature, 1000.0), P_b=1.5e6, P_t=0.7e6, condense_sp=gases, **settings
    )
    for sp in gases:
        x = var.ymix[1:, names.index(sp)]
        np.testing.assert_allclose(x, atm.sat_mix[sp][1], rtol=1e-9)
    np.testing.assert_allclose(var.y.sum(axis=1), atm.n_0, rtol=1e-12)
    ratio = var.y[:, names.index('He')] / var.y[:, names.index('H2')]
    np.testing.assert_allclose(ratio, 0.25, rtol=1e-12)


@pytest.mark.physics_invariant
def test_pure_steam_starts_at_the_pressure_of_its_layer():
    """No other gas can fill the layer, so the steam above its limit keeps the density p / (k T)."""
    x, atm, var = _started(use_ini_cold_trap=True, ini_mix='const_mix', const_mix={'H2O': 1.0})
    np.testing.assert_allclose(x, 1.0, rtol=1e-12)
    np.testing.assert_allclose(var.y.sum(axis=1), atm.n_0, rtol=1e-12)
    assert atm.sat_mix['H2O'][1] < 0.1


@pytest.mark.physics_invariant
@pytest.mark.parametrize('condenses', [True, False])
def test_a_particle_takes_no_part_in_the_gas_at_the_start(monkeypatch, condenses):
    """The mixing ratios are divided by the sum of the gas, also when particles only fall."""
    names = ['H2O_l_s' if sp == 'He' else sp for sp in spec_list]
    monkeypatch.setattr(build_atm, 'species', names)
    monkeypatch.setattr(store, 'spec_list', names)
    x, atm, var = _started(
        use_condense=condenses,
        use_settling=not condenses,
        non_gas_sp=['H2O_l_s'],
        ini_mix='const_mix',
        const_mix={'H2': 0.999, 'H2O': 0.001, 'H2O_l_s': 0.25},
    )
    np.testing.assert_allclose(var.ymix[:, atm.gas_indx].sum(axis=1), 1.0, rtol=1e-12)
    np.testing.assert_allclose(x, 0.001, rtol=1e-12)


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
    x, atm, var = _started(use_ini_cold_trap=True, ini_mix=ini_mix, vul_ini=str(path))
    assert atm.sat_mix['H2O'][1] < 1e-3 / 2  # a cold trap would act in the middle layer
    np.testing.assert_allclose(x, 0.001, rtol=1e-12)
    # the earlier run had another pressure and temperature; the first step takes those of this run
    np.testing.assert_allclose(var.y.sum(axis=1), atm.n_0, rtol=1e-12)


def test_a_start_without_condensation_divides_by_the_plain_sum(tmp_path):
    """Without particles the mixing ratios are y / sum(y) in every bit, and y stays as it was read."""
    path = tmp_path / 'start'
    y = 10 ** np.random.default_rng(1).uniform(-20, 19, (3, len(spec_list)))
    path.write_bytes(pickle.dumps({'variable': {'species': spec_list, 'y': y}}))
    settings = dict(use_condense=False, condense_sp=[], ini_mix='vulcan_ini', vul_ini=str(path))
    _, _, var = _started(**settings)
    np.testing.assert_array_equal(var.ymix, y / np.sum(y, axis=1)[:, None])
    np.testing.assert_array_equal(var.y, y)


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
