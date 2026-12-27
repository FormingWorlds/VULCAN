"""Saturation pressures of the condensing gases, and gas too hot for a condensate."""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

import numpy as np
import pytest

from vulcan import Config, build_atm, op, store
from vulcan.chem_funs import spec_list
from vulcan.phy_const import Navo, kb
from vulcan.saturation import supersaturation

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

LAST = {'H2O': 647.096, 'NH3': 405.56, 'H2S': 373.1, 'S2': 1313.0, 'S8': 717.15}  # [K]
BENDS = {  # temperatures at which the slope of a curve changes [K]
    'H2O': [273.16],
    'NH3': [195.495],
    'H2S': [126.2, 187.7],
    'S2': [218.7, 413.1, 717.2, 1263.0],
    'S8': [152.1, 413.1],
}
DATA = Path(__file__).parent / 'validation' / 'data'
TABLES = Path(build_atm.__file__).parents[2] / 'thermo' / 'saturation'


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


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_tables_have_the_pressures_of_agni(validation_plot):
    """Between the rows and near each bend the pressure is that of `get_Psat` within 0.1 %.

    `tools/saturation_tables.jl` writes the temperatures, 10 of them within 0.5 K of each bend [K].
    """
    lines = [x.split(',') for x in (DATA / 'agni_saturation.csv').read_text().splitlines()[2:]]
    difference = {}
    for gas, bends in BENDS.items():
        temperature, known = np.array([x[1:] for x in lines if x[0] == gas], dtype=float).T
        assert temperature.size == 200 + 10 * len(bends)
        assert all(np.sum(np.abs(temperature - bend) < 0.5) >= 10 for bend in bends)
        pressure = _saturation(gas, temperature)
        np.testing.assert_allclose(pressure, known, rtol=1e-3, err_msg=gas, equal_nan=False)
        assert np.isfinite(_saturation(gas, [LAST[gas]]))
        assert np.isposinf(_saturation(gas, [np.nextafter(LAST[gas], np.inf)]))
        difference[gas] = temperature, 100 * (pressure / known - 1)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.0), layout='constrained')
        ax.axhline(0.1, color='0.55', ls='--', label='limit')
        for (gas, (x, y)), marker in zip(difference.items(), 'osD^v'):
            bins = (x - 100) // 25  # of 25 K, each with its largest difference
            largest = [(112.5 + 25 * i, np.abs(y[bins == i]).max()) for i in np.unique(bins)]
            name = re.sub(r'(\d)', r'$_\1$', gas)
            ax.semilogy(*np.transpose(largest), f'{marker}-', ms=3, lw=1, label=name)
        ax.set(xlabel='Temperature [K]', ylabel='Difference [%]', ylim=(1e-6, 1))
        ax.set_yticks([1e-5, 1e-3, 1e-1])
        ax.minorticks_off()
        fig.legend(loc='outside right upper')
        return fig

    validation_plot(figure, 'saturation_agni')


@pytest.mark.physics_invariant
@pytest.mark.parametrize('gas', LAST)
def test_the_heat_of_evaporation_is_constant_between_two_rows(gas):
    """ln p is linear in 1/T, also in gas colder than the first row."""
    temperature, log10_p, _ = np.loadtxt(TABLES / f'{gas}.csv', delimiter=',', skiprows=6).T
    pressure = 10**log10_p  # [Pa], temperature in K
    middle = 2 / (1 / temperature[1:] + 1 / temperature[:-1])
    expected = np.sqrt(pressure[1:] * pressure[:-1])
    np.testing.assert_allclose(_saturation(gas, middle), expected, rtol=1e-9, equal_nan=False)
    slope = np.log(pressure[1] / pressure[0]) / (1 / temperature[0] - 1 / temperature[1])
    cold = pressure[0] * np.exp(slope * (1 / 100 - 1 / 80))
    np.testing.assert_allclose(_saturation(gas, [80.0]), cold, rtol=1e-9)
    if gas.startswith('S'):
        assert cold == pytest.approx(1e-20, rel=1e-6)  # the lowest pressure of AGNI [Pa]
    else:
        assert cold < 0.01 * pressure[0]


@pytest.mark.physics_invariant
def test_the_pressure_rises_until_no_condensate_is_left():
    """It is above 0 and never falls with temperature; without a condensate it is infinite.

    Only at 413 K, where the 2 curves of S8 do not meet, it falls, by 0.81 % in total.
    """
    hypothesis = pytest.importorskip('hypothesis')
    from hypothesis import strategies as st

    @hypothesis.settings(deadline=None, max_examples=100)
    @hypothesis.given(
        gas=st.sampled_from(sorted(LAST)),
        temperature=st.lists(st.floats(20.0, 1e4), min_size=2, max_size=20),
    )
    def check(gas, temperature):
        """Check a list of temperatures [K]."""
        temperature = np.sort(temperature)
        pressure = _saturation(gas, temperature)
        cold = temperature <= LAST[gas]
        assert np.all(np.isposinf(pressure[~cold])) and np.all(np.isfinite(pressure[cold]))
        assert np.all(pressure > 0)
        assert np.all(pressure[cold][1:] >= (0.99 if gas == 'S8' else 1) * pressure[cold][:-1])

    check()
    for gas in LAST:
        rows = np.loadtxt(TABLES / f'{gas}.csv', delimiter=',', skiprows=6)
        falls = rows[1:, 0][np.diff(rows[:, 1]) < 0]  # [K]
        assert len(falls) == (3 if gas == 'S8' else 0)
        assert np.all((falls > 413.0) & (falls < 413.11))
    solid, liquid = _saturation('S8', [413.0, 413.1])
    assert liquid / solid == pytest.approx(0.9919, abs=2e-4)


@pytest.mark.physics_invariant
def test_graphite_has_the_pressure_of_its_heat_data():
    """ln p = (G_graphite - G_C) / (R T) from the NASA polynomials, within 9 % up to 3500 K.

    At 5000 K, above the range of the fit, the 2 are 33 % apart: the test can see such an error.
    """

    def gibbs(species, t):
        """G / (R T), Eqs. 4 and 5 of McBride et al. (2002), NASA/TP-2002-211556."""
        a = np.loadtxt(TABLES.parent / 'NASA9' / f'{species}.txt').ravel()
        a, n = a[:10] if t < 1000 else a[10:20], np.arange(1, 5)
        h = (
            -a[0] / t**2
            + (a[1] * np.log(t) + a[8]) / t
            + a[2]
            + np.sum(a[3:7] * t**n / (n + 1))
        )
        s = -a[0] / t**2 / 2 - a[1] / t + a[2] * np.log(t) + np.sum(a[3:7] * t**n / n) + a[9]
        return h - s

    temperature = [500.0, 1000.0, 1500.0, 2000.0, 2500.0, 3000.0, 3500.0, 5000.0]
    known = [1e5 * np.exp(gibbs('C_graphite', t) - gibbs('C', t)) for t in temperature]  # [Pa]
    ratio = _saturation('C', temperature) / known
    np.testing.assert_allclose(ratio[:-1], 1.0, atol=0.09)
    assert ratio[-1] == pytest.approx(1.33, abs=0.01)


def test_a_gas_without_a_curve_is_refused():
    """The error names the gas, not a file."""
    with pytest.raises(OSError, match='No saturation data for S4'):
        _saturation('S4', [300.0])


@pytest.mark.physics_invariant
@pytest.mark.parametrize('humidity', [1.0, 0.25])
def test_evaporation_has_no_jump_where_the_curve_ends(humidity):
    """Into empty gas a particle evaporates as fast just below the last temperature as above it.

    The driving density is humidity * p / (k T), with 220.64 bar at 647.096 K for water.
    """
    temperature = np.array([647.096, 647.097, 1294.0])
    limit = 10 * _saturation('H2O', temperature)  # [dyn cm-2]
    rate = supersaturation('H2O', np.zeros(3), limit, temperature, humidity)
    expected = -humidity * 220.64e6 / (kb * temperature)
    np.testing.assert_allclose(rate, expected, rtol=1e-4)
    np.testing.assert_allclose(rate[1], rate[0], rtol=1e-4)


@pytest.mark.parametrize('gas', LAST)
def test_a_table_names_its_source_and_is_intact(gas):
    """The header has the commit of AGNI, and the checksum of the rows that follow."""
    header, rows = (TABLES / f'{gas}.csv').read_text().split('T [K],log10(p [Pa]),L [J/kg]\n')
    assert 'commit a0647c8319b960175762ccb74e7b608fa03ed71d' in header
    assert hashlib.sha256(rows.encode()).hexdigest() in header
    assert float(rows.split(',')[0]) == 100
    assert float(rows.splitlines()[-1].split(',')[0]) == LAST[gas]


HOT = np.array([3000.0, 2000.0, 1048.0, 800.0, 640.0, 240.0])  # [K], at 1000 bar to 10 bar


@pytest.fixture
def steam(monkeypatch):
    """Function that starts a column of 90 % steam with its solver; helium stands for the ice."""

    def start(humidity, ice=0.0):
        names = ['H2O_l_s' if sp == 'He' else sp for sp in spec_list]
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
        atm.r_p, atm.rho_p = {'H2O_l_s': 1e-3}, {'H2O_l_s': 0.8}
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
    np.testing.assert_allclose(var.ymix[:5, water], 0.9, rtol=1e-12)
    assert var.ymix[5, water] < 1e-3
    assert np.all(np.isinf(atm.sat_mix['H2O'][:4]))
    assert atm.conden_min_lev == {'H2O': 5}

    var.ymix[5, water], var.ymix[5, spec_list.index('H2')] = 0.9, 0.1  # wet again
    var.y = var.ymix * atm.n_0[:, None]
    var.conden_re_list, var.Rf[1] = [1], 'H2O -> H2O_l_s'
    integ.conden(var, atm)
    assert np.all(var.k[1][:5] == 0) and var.k[1][5] > 0
    assert np.all(var.k[2][:5] > 0) and var.k[2][5] == 0
    # D m / (rho r^2) times the density at the critical pressure, 220.64 bar
    growth = 1.0 * 18.016 / Navo / (0.8 * 1e-3**2)  # [cm3 s-1]
    critical = humidity * 220.64e6 / (kb * HOT[:4])  # [cm-3]
    np.testing.assert_allclose(var.k[2][:4], growth * critical, rtol=1e-4)

    var.dt = 1e12
    integ.h2o_conden_evap_relax(var, atm)
    np.testing.assert_allclose(var.ymix[:5, water], 0.9, rtol=1e-12)
    assert np.all(var.ymix[:5, ice] == 0) and var.ymix[5, ice] > 0.89


@pytest.mark.physics_invariant
def test_a_condensate_evaporates_in_gas_that_is_too_hot_for_it(steam):
    """All of it becomes steam, and each layer keeps its water."""
    var, atm, integ, water, ice = steam(1.0, ice=1e-3)
    both, var.dt = var.y[:, [water, ice]].sum(axis=1), 1e12
    assert np.all(var.ymix[:, ice] > 9e-4)
    integ.h2o_conden_evap_relax(var, atm)
    np.testing.assert_allclose(var.ymix[:5, ice], 0, atol=1e-12)
    np.testing.assert_allclose(var.y[:, [water, ice]].sum(axis=1), both, rtol=1e-10)


@pytest.mark.physics_invariant
def test_the_evaporation_by_relaxation_takes_its_time(steam):
    """A short step evaporates only the part e = a (s - X + x) of the ice, for x to X of steam.

    Here s = n_c / n_0 with n_c the density at the critical pressure, a = dt / tau, and
    1 / tau = D m / (rho r^2) n_c. The steam from the ice makes X = (x + e) / (1 + e).
    """
    var, atm, integ, water, ice = steam(1.0, ice=0.05)
    x, before = var.ymix[:4, [water, ice]].T
    critical = 220.64e6 / (kb * HOT[:4])  # [cm-3]
    tau = 0.8 * 1e-3**2 * Navo / 18.016 / critical  # [s]
    var.dt = 0.002 * tau[0]
    integ.h2o_conden_evap_relax(var, atm)
    left = var.ymix[:4, ice]
    e = before - left
    richer = (x + e) / (1 + e) - x
    expected = var.dt / tau * (critical / atm.n_0[:4] - richer)
    np.testing.assert_allclose(e, expected, rtol=2e-4)
    assert 0 < left[3] < 0.8 * before[3]
