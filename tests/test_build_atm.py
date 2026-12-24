"""Unit tests for vulcan.build_atm: saturation, viscosity and boundary files against their sources."""

from __future__ import annotations

import numpy as np
import pytest

from vulcan import Config, build_atm, store
from vulcan.chem_funs import spec_list
from vulcan.paths import VULCAN_DIR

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


def _saturation(species, temperature):
    """Saturation pressure [bar] of `species` at each temperature [K]."""
    make_atm, atm = _layers(temperature, condense_sp=[species])
    make_atm.sp_sat(atm)
    return atm.sat_p[species] / 1e6


def _viscosity(background, temperature):
    """Viscosity [g cm-1 s-1] from the fall of a drop with 10 um radius and 1 g cm-3 at 1000 cm s-2."""
    # the velocity at an interface takes the temperature of the layer above it
    make_atm, atm = _layers([100.0, *temperature], atm_base=background, non_gas_sp=['H2O'])
    atm.rho_p, atm.r_p = {'H2O': 1.0}, {'H2O': 1e-3}
    atm.g = np.full(len(atm.Tco), 1000.0)
    atm.vs = np.zeros((len(temperature), len(spec_list)))
    make_atm.settling_velocity(atm)
    return -2.0 / 9.0 * 1e-6 * 1000.0 / atm.vs[:, spec_list.index('H2O')]


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_h2s_saturates_at_its_triple_and_boiling_points(validation_plot):
    """H2S has 0.232 bar at 187.66 K (triple point) and 1 atm at 212.87 K (boiling point).

    Reference: Goodwin (1983) and, for 190 to 210 K, the equation of state of the NIST Chemistry
    WebBook, https://doi.org/10.18434/T4D303. The law in VULCAN is the fit of Giauque and Blue
    (1936), https://doi.org/10.1021/ja01296a045, whose pressures are in cm Hg.
    """
    temperature = np.array([187.66, 190.0, 195.0, 200.0, 205.0, 210.0, 212.87])
    known = np.array([0.232, 0.27105, 0.37274, 0.50340, 0.66867, 0.87473, 1.01325])  # [bar]
    np.testing.assert_allclose(_saturation('H2S', temperature), known, rtol=0.01)
    ice, liquid = _saturation('H2S', [187.6, 187.601])
    assert ice == pytest.approx(liquid, rel=0.005)  # both phases meet at the triple point

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        fine = np.linspace(165.0, 213.0, 200)
        law = _saturation('H2S', fine)
        ax.semilogy(fine, law, '-', label='VULCAN')
        ax.semilogy(fine, law / 10.0, ':', label='same law read in mm Hg')
        ax.semilogy(temperature[1:-1], known[1:-1], 'o', mfc='none', label='NIST WebBook')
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
def test_steam_has_the_viscosity_of_the_iapws_release(validation_plot):
    """Drops in steam fall as slowly as the viscosity of the IAPWS release R12-08 demands.

    Reference: Table 4 of the release, https://iapws.org/relguide/viscosity.html, at a density of
    1 kg m-3. This density changes the viscosity by up to 0.7 %, which sets the tolerance.
    """
    temperature = np.array([433.15, 873.15, 1173.15])
    known = 1e-5 * np.array([14.538324, 32.619287, 44.217245])  # [g cm-1 s-1]
    np.testing.assert_allclose(_viscosity('H2O', temperature), known, rtol=0.01)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        fine = np.linspace(273.16, 1200.0, 200)
        ax.plot(fine, 1e4 * _viscosity('H2O', fine), '-', label='VULCAN')
        ax.plot(fine, 1e4 * 1.6e-5 * fine**0.5, ':', label=r'$1.6\times10^{-5}\,T^{1/2}$')
        ax.plot(temperature, 1e4 * known, 'o', mfc='none', label='IAPWS R12-08, Table 4')
        ax.set_xlabel('Temperature [K]')
        ax.set_ylabel(r'Viscosity [$10^{-4}$ g cm$^{-1}$ s$^{-1}$]')
        ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.0), ncol=2)
        return fig

    validation_plot(figure, 'viscosity_steam')


def test_the_boundary_file_of_the_earth_works_with_fixed_mixing_ratios(tmp_path):
    """The shipped file has 3 columns; the fixed mixing ratios stand in the configuration."""
    with open(VULCAN_DIR + 'atm/BC_bot_Earth.txt') as f:
        lines = [line for line in f if line.split()[:1] and line.split()[0] in spec_list]
    assert [line.split()[0] for line in lines] == ['CO', 'CH4']  # those of the CHO network
    boundary = tmp_path / 'bottom.txt'
    boundary.write_text(''.join(lines))
    make_atm, atm = _layers(
        [288.0],
        use_botflux=True,
        use_fix_sp_bot={'H2O': 0.00894},
        bot_BC_flux_file=str(boundary),
    )
    make_atm.BC_flux(atm)
    flux, velocity = np.zeros((2, len(spec_list)))
    flux[spec_list.index('CO')], velocity[spec_list.index('CO')] = 3.7e11, 0.03
    flux[spec_list.index('CH4')] = 1.6e11
    np.testing.assert_allclose(atm.bot_flux, flux, rtol=1e-12)  # [cm-2 s-1]
    np.testing.assert_allclose(atm.bot_vdep, velocity, rtol=1e-12)  # [cm s-1]
