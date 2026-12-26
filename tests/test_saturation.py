"""Saturation pressures of the condensing gases, and gas too hot for a condensate."""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip('hypothesis')
from hypothesis import given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

from vulcan import Config, build_atm, op, store  # noqa: E402
from vulcan.chem_funs import spec_list  # noqa: E402
from vulcan.phy_const import kb  # noqa: E402

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

LAST = {'H2O': 647.096, 'NH3': 405.56, 'H2S': 373.1, 'S2': 1313.0, 'S8': 717.15}  # [K]
# `get_Psat` of AGNI, commit a0647c83, at temperatures [K] between those of the tables [Pa]
AGNI = {
    'H2O': {
        101.23: 3.108927e-14,
        163.37: 1.697006e-04,
        241.77: 3.290066e01,
        273.18: 6.124748e02,
    }
    | {331.41: 1.839514e04, 412.68: 3.567514e05, 547.29: 5.868255e06, 640.73: 2.044354e07}
    | {646.97: 2.203037e07},
    'NH3': {101.23: 8.950389e-05, 163.37: 1.372841e02, 195.53: 6.074430e03, 241.77: 1.115624e05}
    | {331.41: 2.505175e06, 400.12: 1.032363e07, 405.49: 1.135087e07},
    'H2S': {101.23: 8.758152e-02, 126.37: 1.792619e01, 163.37: 2.725234e03, 187.84: 2.348214e04}
    | {241.77: 3.614904e05, 331.41: 4.206435e06, 373.06: 8.993682e06},
    'S2': {
        241.77: 3.120096e-17,
        331.41: 3.038951e-08,
        412.68: 1.807161e-03,
        547.29: 7.631904e00,
    }
    | {717.33: 3.281641e03, 803.61: 2.382560e04, 1111.70: 1.864312e06, 1262.40: 6.679316e06}
    | {1288.30: 8.440287e07},
    'S8': {241.77: 3.086036e-08, 331.41: 1.669713e-02, 412.68: 1.852909e01, 547.29: 1.620949e03}
    | {640.73: 1.199110e04, 717.08: 4.176842e04},
}


def _saturation(gas, temperature):
    """Saturation pressure [Pa] of a gas at each temperature [K]."""
    cfg = Config()
    cfg.nz, cfg.condense_sp = np.size(temperature), [gas]
    atm = store.AtmData(cfg)
    atm.Tco = np.array(temperature, dtype=float)
    build_atm.Atm(cfg).sp_sat(atm)
    return atm.sat_p[gas] / 10  # [dyn cm-2] to [Pa]


def _wagner_pruss(temperature):
    """Saturation pressure of water [Pa], Wagner & Pruss (2002), Eq. 2.5 (liquid) and 2.21 (ice)."""
    t = np.asarray(temperature)
    a = -7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502
    s = 1 - t / 647.096
    powers = sum(n * s**k for n, k in zip(a, (1, 1.5, 3, 3.5, 4, 7.5)))
    q = t / 273.16
    ice = -13.928169 * (1 - q**-1.5) + 34.7078238 * (1 - q**-1.25)
    return np.where(q < 1, 611.657 * np.exp(ice), 22.064e6 * np.exp(powers * 647.096 / t))


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_water_has_the_saturation_pressure_of_the_standard(validation_plot):
    """The table of water keeps to the equations of the IAPWS-95 paper from ice to 640 K.

    Reference: Wagner & Pruss (2002), https://doi.org/10.1063/1.1461829, Eqs. 2.5 and 2.21. The
    fit of Ackerman & Marley (2001), https://doi.org/10.1086/321540, Eqs. A1 and A2, with its
    273.15 K, is 7 % too low at 500 K and 30 % at 640 K.
    """
    known = np.array([200.0, 250.0, 300.0, 400.0, 500.0, 600.0, 640.0])
    np.testing.assert_allclose(_saturation('H2O', known), _wagner_pruss(known), rtol=5e-3)
    fine = np.linspace(190.0, 647.0, 400)
    table = 100 * (_saturation('H2O', fine) / _wagner_pruss(fine) - 1)
    assert np.max(np.abs(table)) < 0.5

    def fit(t):
        c = t - 273.15
        ice = 611.15 * np.exp((23.036 * c - c**2 / 333.7) / (c + 279.82))
        return np.where(c < 0, ice, 611.21 * np.exp((18.729 * c - c**2 / 227.3) / (c + 257.87)))

    assert fit(500.0) < 0.94 * _wagner_pruss(500.0)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.0))
        ax.axhspan(-0.5, 0.5, color='0.55', alpha=0.35, lw=0, label='limit of 0.5 %')
        ax.plot(fine, table, '-', label='VULCAN')
        ax.plot(fine, 100 * (fit(fine) / _wagner_pruss(fine) - 1), ':', label='fit, A&M 2001')
        ax.set(xlabel='Temperature [K]', ylabel='Deviation of the pressure [%]', ylim=(-32, 4))
        legend = ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.0), ncol=3)
        fig.tight_layout()
        assert not legend.get_window_extent().overlaps(ax.get_window_extent())
        return fig

    validation_plot(figure, 'saturation_water')


@pytest.mark.reference_pinned
@pytest.mark.parametrize('gas', AGNI)
def test_the_tables_have_the_pressures_of_agni(gas):
    """Between the rows of the table the pressure is that of `get_Psat` within 0.1 %."""
    temperature, known = np.array(list(AGNI[gas].items())).T
    np.testing.assert_allclose(_saturation(gas, temperature), known, rtol=1e-3)
    assert _saturation(gas, [LAST[gas], LAST[gas] + 0.01])[0] < np.inf


@pytest.mark.physics_invariant
@settings(deadline=None, max_examples=100)
@given(
    gas=st.sampled_from(sorted(LAST)),
    temperature=st.lists(st.floats(20.0, 1e4), min_size=2, max_size=20),
)
def test_the_pressure_rises_until_no_condensate_is_left(gas, temperature):
    """It is above 0 and never falls with temperature; without a condensate it is infinite."""
    temperature = np.sort(temperature)
    pressure = _saturation(gas, temperature)
    np.testing.assert_array_equal(np.isinf(pressure), temperature > LAST[gas])
    finite = pressure[np.isfinite(pressure)]
    assert np.all(finite > 0) and np.all(np.diff(finite) >= 0)


@pytest.mark.parametrize('gas', LAST)
def test_a_table_names_its_source_and_is_intact(gas):
    """The header has the commit of AGNI, and the checksum of the rows that follow."""
    folder = Path(build_atm.__file__).parents[2] / 'thermo' / 'saturation'
    header, rows = (folder / f'{gas}.csv').read_text().split('T [K],log10(p [Pa]),L [J/kg]\n')
    assert 'commit a0647c8319b960175762ccb74e7b608fa03ed71d' in header
    assert hashlib.sha256(rows.encode()).hexdigest() in header
    assert float(rows.split(',')[0]) == 100
    assert float(rows.splitlines()[-1].split(',')[0]) == LAST[gas]


HOT = np.array([3000.0, 2000.0, 1048.0, 800.0, 640.0, 240.0])  # [K], at 1000 bar to 10 bar


@pytest.fixture
def steam(monkeypatch):
    """Function that starts a column of 90 % steam with its solver; helium stands for the ice."""

    def start(humidity, ice=0.0):
        names = [{'He': 'H2O_l_s'}.get(sp, sp) for sp in spec_list]
        for module in (op, build_atm):
            monkeypatch.setattr(module, 'species', names)
        cfg = Config()
        cfg.nz, cfg.P_b, cfg.P_t = HOT.size, 1e9, 1e7  # [dyn cm-2]
        cfg.use_condense, cfg.use_ini_cold_trap, cfg.humidity = True, True, humidity
        cfg.condense_sp, cfg.non_gas_sp = ['H2O'], ['H2O_l_s']
        cfg.ini_mix, cfg.const_mix = 'const_mix', {'H2': 0.1 - ice, 'H2O': 0.9, 'H2O_l_s': ice}
        cfg.atom_list = ['H', 'O', 'C']
        var, atm = store.Variables(cfg), store.AtmData(cfg)
        make_atm = build_atm.Atm(cfg)
        atm.Tco = HOT.copy()
        atm.M = atm.n_0 = atm.pco / (kb * atm.Tco)
        atm.Dzz[:] = 1.0  # [cm2 s-1]
        atm.gas_indx = [i for i, sp in enumerate(names) if sp != 'H2O_l_s']
        atm.r_p, atm.rho_p = {'H2O_l_s': 1e-3}, {'H2O_l_s': 1.0}
        make_atm.sp_sat(atm)
        var = build_atm.InitialAbun(cfg).ini_y(var, atm)
        integ = op.Integration(op.Ros2(cfg), None, cfg)
        return var, atm, integ, names.index('H2O'), names.index('H2O_l_s')

    return start


@pytest.mark.physics_invariant
@pytest.mark.parametrize('humidity', [1.0, 0.5])
def test_steam_without_a_liquid_loses_nothing(steam, humidity):
    """At the start, by growth and by relaxation, only the layer at 240 K loses water.

    Above 647.096 K no pressure makes a liquid. At 640 K and 25 bar the steam is far from
    saturation too, also when `humidity` halves the limit.
    """
    var, atm, integ, water, ice = steam(humidity)
    start = var.ymix.copy()
    np.testing.assert_allclose(start[:5, water], 0.9, rtol=1e-12)
    assert start[5, water] < 1e-3
    assert np.all(np.isinf(atm.sat_mix['H2O'][:4]))
    assert atm.conden_min_lev == {'H2O': 5}

    var.ymix[5, water], var.ymix[5, spec_list.index('H2')] = 0.9, 0.1  # wet again
    var.y = var.ymix * atm.n_0[:, None]
    var.conden_re_list, var.Rf[1] = [1], 'H2O -> H2O_l_s'
    integ.conden(var, atm)
    assert np.all(var.k[1][:5] == 0) and var.k[1][5] > 0
    assert np.all(var.k[2][:5] > 0) and var.k[2][5] == 0

    var.dt = 1e12
    integ.h2o_conden_evap_relax(var, atm)
    np.testing.assert_allclose(var.ymix[:5, water], 0.9, rtol=1e-12)
    assert np.all(var.ymix[:5, ice] == 0) and var.ymix[5, ice] > 0.89


@pytest.mark.physics_invariant
def test_a_condensate_evaporates_in_gas_that_is_too_hot_for_it(steam):
    """All of it becomes steam, and each layer keeps its water."""
    var, atm, integ, water, ice = steam(1.0, ice=1e-3)
    both, var.dt = var.ymix[:, [water, ice]].sum(axis=1), 1e12
    assert np.all(var.ymix[:, ice] > 9e-4)
    integ.h2o_conden_evap_relax(var, atm)
    np.testing.assert_allclose(var.ymix[:5, ice], 0, atol=1e-12)
    np.testing.assert_allclose(var.ymix[:, [water, ice]].sum(axis=1), both, rtol=1e-10)
