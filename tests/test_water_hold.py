"""Water held in a cloud: budgets, transport against analytical profiles, and refused settings.

The columns are isothermal, with constant mixing, on a planet so large that gravity is constant.
Most have no chemistry, so that the exact result is known.
"""

from __future__ import annotations

import pickle
import re
from contextlib import nullcontext
from itertools import cycle

import numpy as np
import pytest

from vulcan import Config, build_atm, op, run_vulcan, store
from vulcan.build_atm import compo, compo_row
from vulcan.chem_funs import chemdf, ni, nr, re_dict, spec_list
from vulcan.phy_const import Navo, kb
from vulcan.water_hold import check_hold_config, cloud_layers, layer_heights

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

NZ = 40
P_BOTTOM, P_TOP = 1e6, 3e2  # [dyn cm-2]
P_LAYERS = P_BOTTOM * (P_TOP / P_BOTTOM) ** (np.arange(NZ) / (NZ - 1))  # layer centres
T_GAS = 250.0  # [K]
GRAVITY = 1000.0  # [cm s-2]
KZZ = 1e7  # [cm2 s-1]
H2O, CO, C2H4, CO2, H2 = (spec_list.index(sp) for sp in ('H2O', 'CO', 'C2H4', 'CO2', 'H2'))
# pressures of the cloud base and of the cold trap [dyn cm-2]: at 1/4 and 1/2 of the layers
CLOUD = tuple(P_BOTTOM * (P_TOP / P_BOTTOM) ** f for f in (0.25, 0.5))
TWO_CLOUDS = [
    tuple(P_BOTTOM * (P_TOP / P_BOTTOM) ** f for f in pair) for pair in ((0.2, 0.4), (0.6, 0.8))
]
X_DEEP, X_TRAP = 0.1, 2e-3  # water below the cloud and at the trap
X_TRAPS = 0.02, 2e-3  # water at the lower and at the upper trap of `TWO_CLOUDS`
ATOMS = np.array([[compo[compo_row.index(sp)][el] for el in 'HOC'] for sp in spec_list], float)
DRY = {'CO': 0.6, 'C2H4': 0.4}  # 2 gases of the same mass


def _water_profile(p, cloud=CLOUD, deep=X_DEEP, trap=X_TRAP):
    """Deep value below the cloud, a power law of the pressure in it, its last value above."""
    x = np.exp(np.interp(np.log(p), np.log(cloud[::-1]), np.log([trap, deep])))
    return np.where(p < cloud[1], x[p >= cloud[1]].min(), x)


def _two_cloud_water(p):
    """The same for `TWO_CLOUDS`, with constant water between them."""
    nodes = np.log([level for cloud in TWO_CLOUDS[::-1] for level in cloud[::-1]])
    return np.exp(np.interp(np.log(p), nodes, np.log([X_TRAPS[1], *[X_TRAPS[0]] * 2, X_DEEP])))


def _start(tmp_path, water=_water_profile, dry=DRY, chemistry=False, **settings):
    """Integration, solver and state of an isothermal column with a given water profile."""
    cfg = Config()
    cfg.nz, cfg.P_b, cfg.P_t = NZ, P_BOTTOM, P_TOP
    cfg.atm_type, cfg.Tiso = 'isothermal', T_GAS
    cfg.Kzz_prof, cfg.const_Kzz = 'const', KZZ
    cfg.rocky, cfg.gs, cfg.Rp = True, GRAVITY, 1e14
    cfg.ini_mix, cfg.const_mix = 'const_mix', dry
    cfg.output_dir, cfg.plot_dir = f'{tmp_path}/out/', f'{tmp_path}/out/plot/'
    cfg.plot_TP = cfg.use_photo = cfg.use_moldiff = cfg.use_print_prog = False
    cfg.use_live_plot = False
    cfg.diff_esc = []
    cfg.use_adapt_rtol = False
    cfg.trun_min = np.inf  # no steady-state check: a run ends at `runtime`
    cfg.dttry, cfg.count_max, cfg.update_frq = 1e2, 5000, 10**9
    cfg.hold_water_clouds = [CLOUD]
    for key, value in settings.items():
        assert hasattr(cfg, key), key
        setattr(cfg, key, value)
    var, atm, para = store.Variables(cfg), store.AtmData(cfg), store.Parameters(cfg)
    para.start_time = 0.0
    make_atm, output = build_atm.Atm(cfg), op.Output(cfg)
    atm = make_atm.load_TPK(make_atm.f_pico(atm))
    make_atm.mol_diff(atm)
    rate = op.ReadRate(cfg)
    var = rate.rev_rate(rate.read_rate(var, atm), atm)
    if not chemistry:
        var.k = {i: np.zeros(cfg.nz) for i in range(1, nr + 1)}
    ini = build_atm.InitialAbun(cfg)
    var = ini.ini_y(var, atm)
    x = water(atm.pco)
    var.ymix *= (1.0 - x)[:, None]
    var.ymix[:, H2O] = x
    var.y = atm.n_0[:, None] * var.ymix
    var = ini.ele_sum(var)
    atm = make_atm.f_mu_dz(var, atm, output)
    solver = op.Ros2(cfg)
    solver.naming_solver(para)
    solver.hold_water(op.held_clouds(cfg, var, atm), var, atm)
    return op.Integration(solver, output, cfg), solver, var, atm, para, make_atm


def _run(column, runtime):
    """Integrate a column for `runtime` [s] and return its mixing ratios."""
    integ, _, var, atm, para, make_atm = column
    integ.cfg.runtime = runtime
    integ(var, atm, para, make_atm)
    assert var.t > runtime and para.count < integ.cfg.count_max
    return var.ymix


def _columns(density, atm):
    """Molecules of each species above 1 cm2 [cm-2]."""
    return layer_heights(atm) @ density


def _uneven(column, seed=0):
    """Give every species an uneven profile, without a change of the held water."""
    _, solver, var, atm, _, _ = column
    rng = np.random.default_rng(seed)
    dry = rng.uniform(0.2, 1.0, var.y.shape) * (var.ymix + 1e-3)
    dry[:, H2O] = 0.0
    x = var.ymix[:, H2O]
    var.ymix = dry * ((1.0 - x) / dry.sum(axis=1))[:, None]
    var.ymix[:, H2O] = x
    var.y = atm.n_0[:, None] * var.ymix


TRANSPORT = {
    'diffdf': ('lhs_jac_tot', {'use_moldiff': True}),
    'diffdf_no_mol': ('lhs_jac_no_mol', {}),
    'diffdf_settling': ('lhs_jac_settling', {'use_moldiff': True, 'use_settling': True}),
}
each_transport_form = pytest.mark.parametrize('form', TRANSPORT)


def _held_state(tmp_path, form, **settings):
    """Uneven column with chemistry, 2 clouds and the transport `form`; CO2 falls if it settles."""
    column = _start(
        tmp_path,
        _two_cloud_water,
        chemistry=True,
        **TRANSPORT[form][1],
        **{'nz': 15, 'Tiso': 900.0, 'hold_water_clouds': TWO_CLOUDS} | settings,
    )
    _uneven(column)
    if form == 'diffdf_settling':
        column[3].vs[:, CO2] = -np.linspace(100.0, 500.0, 14)  # [cm s-1]
    return column


def _tendency(column, y, form, held=True):
    """Change of the densities [cm-3 s-1] by chemistry and transport."""
    _, solver, var, atm, _, _ = column
    df = (chemdf(y, atm.M, var.k) + getattr(solver, form)(y, atm)).ravel()
    return (solver.water_hold.tendency(y, atm, df) if held else df).reshape(y.shape)


# ---------------------------------------------------------------------------
# One step
# ---------------------------------------------------------------------------


@pytest.mark.physics_invariant
@each_transport_form
def test_held_water_moves_no_atom_out_of_the_column(tmp_path, form):
    """The rules move molecules between layers and keep the column of H, O and C.

    The held layers keep their water, and the layers away from a cloud keep their change.
    """
    column = _held_state(tmp_path, form)
    _, solver, var, atm, _, _ = column
    heights, hold = layer_heights(atm), solver.water_hold
    free, held = (_tendency(column, var.y, form, on) for on in (False, True))
    gross = heights @ np.abs(free) @ ATOMS
    assert np.all(np.abs(heights @ held @ ATOMS) < 1e-12 * gross)
    cloud = np.concatenate(hold.clouds)
    assert [list(c) for c in hold.clouds] == [[3, 4, 5], [9, 10, 11]]
    np.testing.assert_array_equal(held[cloud, H2O], 0.0)
    assert np.all(free[cloud, H2O] != 0.0)
    away = [0, 1, 6, 7, 12, 13, 14]
    np.testing.assert_array_equal(held[away], free[away])
    # the layer below each cloud takes what its held layers would have gained
    for layers in hold.clouds:
        low = layers[0] - 1
        gained = heights[layers] @ free[layers, H2O]
        paid = heights[low] * (held - free)[low, H2O]
        assert paid == pytest.approx(gained, rel=1e-9)


@pytest.mark.physics_invariant
@each_transport_form
def test_the_matrix_is_the_derivative_of_the_tendency(tmp_path, form):
    """The solver matrix c0 I - J, times a small change, is the change of the tendency.

    As everywhere in the solver, J leaves out the derivatives of the total and of the dry
    density, so the changes keep the total of each layer and the mixing coefficients of rule 2.
    """
    column = _held_state(tmp_path, form)
    _, solver, var, atm, _, _ = column
    hold, c0 = solver.water_hold, 1e-3
    var.dt = 1.0 / (c0 * (1.0 + 1.0 / np.sqrt(2.0)))
    lhs = getattr(solver, TRANSPORT[form][0])(var, atm)
    hold.matrix(var.y, atm, lhs, c0)
    solve = hold.bordered(lambda b: np.linalg.solve(lhs, b))
    full = lhs.copy()
    full[hold.pay] += hold.far
    assert np.abs(hold.far).max() > 0
    coefficients = hold._dry_mixing(var.y, atm)
    hold._dry_mixing = lambda y, atm: coefficients
    rng = np.random.default_rng(1)
    for _ in range(5):
        change = rng.uniform(-1.0, 1.0, var.y.shape) * var.y
        change[np.concatenate(hold.clouds), H2O] = 0.0
        change[:, CO] -= change.sum(axis=1)
        eps = 1e-3  # the rates are polynomials of second order: central differences are exact
        slope = (
            _tendency(column, var.y + eps * change, form)
            - _tendency(column, var.y - eps * change, form)
        ).ravel() / (2.0 * eps)
        product = c0 * change.ravel() - full @ change.ravel()
        gross = np.abs(full) @ np.abs(change.ravel())
        assert np.all(np.abs(product - slope) <= 1e-10 * gross)
        assert np.all(np.abs(slope[hold.pay]) > 1e-6 * gross[hold.pay])
    b = rng.uniform(-1.0, 1.0, var.y.size)
    x = solve(b)
    assert np.all(np.abs(full @ x - b) <= 1e-12 * (np.abs(full) @ np.abs(x) + np.abs(b)))


@pytest.mark.physics_invariant
def test_dry_gas_mixes_in_the_cloud_without_a_change_of_its_density(tmp_path):
    """Eddies in a cloud flatten the ratios of the dry gases and move no dry gas as a whole.

    With the mixing law of the free layers, dry gas flows down, to the layers with more water.
    """
    column = _held_state(tmp_path, 'diffdf_no_mol')
    _, solver, var, atm, _, _ = column
    var.k = {i: np.zeros(15) for i in var.k}
    heights, dry = layer_heights(atm), np.delete(np.arange(ni), H2O)
    free, held = (_tendency(column, var.y, 'diffdf_no_mol', on)[:, dry] for on in (False, True))
    inside = solver.water_hold.clouds[0][:-1]  # below the trap, where the water varies
    assert np.all(np.abs(held[inside].sum(axis=1)) < 1e-12 * np.abs(held[inside]).sum(axis=1))
    assert np.all(np.abs(free[inside].sum(axis=1)) > 0.01 * np.abs(free[inside]).sum(axis=1))
    assert free[inside[0]].sum() > 0.0 > free[inside[1]].sum()  # down, to the wetter layer
    added = held - free
    limit = 1e-12 * (heights @ np.abs(added)).max()
    np.testing.assert_allclose(heights @ added, 0.0, atol=limit)
    # equal ratios to the dry gas: no flux through the interfaces of the cloud
    ratio = np.linspace(1.0, 2.0, dry.size)
    var.y[:, dry] = (atm.n_0 - var.y[:, H2O])[:, None] * ratio / ratio.sum()
    mixed = _tendency(column, var.y, 'diffdf_no_mol')[:, dry]
    np.testing.assert_allclose(mixed[inside], 0.0, atol=1e-10 * np.abs(free).max())


@pytest.mark.physics_invariant
def test_each_dry_gas_follows_the_mixing_law_of_the_cloud(tmp_path):
    """The flux in a cloud is -(K + D_i) (n - n_w) d[n_i / (n - n_w)] / dz, with eddies and molecules.

    The scheme of the free layers has n in place of n - n_w. The hold adds the difference to each
    interface from the cloud base to the trap, and nothing to the others.
    """
    column = _held_state(tmp_path, 'diffdf')
    _, solver, var, atm, _, _ = column
    var.k = {i: np.zeros(15) for i in var.k}
    atm.Kzz *= 1e-4  # now molecules mix as fast as eddies
    dry = np.delete(np.arange(ni), H2O)
    free, held = (_tendency(column, var.y, 'diffdf', on)[:, dry] for on in (False, True))
    added = -np.cumsum(layer_heights(atm)[:, None] * (held - free), axis=0)[:-1]

    def flux(gas):
        slope = np.diff(var.y / gas[:, None], axis=0) / atm.dzi[:, None]
        return -((atm.Kzz[:, None] + atm.Dzz) * 0.5 * (gas[:-1] + gas[1:])[:, None] * slope)[
            :, dry
        ]

    law = flux(atm.n_0 - var.y[:, H2O]) - flux(atm.n_0)
    law[[k for k in range(14) if k + 1 not in np.concatenate(solver.water_hold.clouds)]] = 0.0
    assert atm.Dzz.min() < atm.Kzz.min() < atm.Dzz.max()
    np.testing.assert_allclose(added, law, atol=1e-9 * np.abs(law).max())


@pytest.mark.physics_invariant
def test_a_particle_in_the_cloud_mixes_like_a_dry_gas_and_falls(tmp_path):
    """Eddies keep the ratio of a particle to the dry gas; only its fall moves it.

    A parcel that rises loses water as rain and keeps its dry gas and its particles.
    """
    column = _start(tmp_path, nz=15, use_moldiff=True, non_gas_sp=['CO2'])
    _, solver, var, atm, _, _ = column
    assert CO2 not in atm.gas_indx
    assert np.all(atm.Dzz[:, CO2] == 0.0)
    atm.vs[:, CO2] = -np.linspace(1e-3, 1e-2, 14)  # [cm s-1]
    gas = var.y[:, atm.gas_indx].sum(axis=1)
    var.y[:, CO2] = 1e-5 * (gas - var.y[:, H2O])
    free, held = (
        _tendency(column, var.y, 'diffdf_settling', on)[:, CO2] for on in (False, True)
    )
    inside = solver.water_hold.interfaces
    flux, mixed = (-np.cumsum(layer_heights(atm) * dn)[inside] for dn in (held, free))
    fall = (atm.vs[:, CO2] * var.y[1:, CO2])[inside]
    np.testing.assert_allclose(flux, fall, rtol=1e-6)
    assert np.abs(mixed / fall - 1.0).max() > 10.0  # by the ratio to all gas
    # the end of a step counts the particles in no ratio
    var.y[:, CO2] = 0.1 * gas
    solver.water_hold.restore(var.y, var.y.copy(), atm, np.zeros(ni), 1.0)
    cloud = solver.water_hold.clouds[0]
    ratio = var.y[cloud, H2O] / var.y[cloud][:, atm.gas_indx].sum(axis=1)
    np.testing.assert_allclose(ratio, var.ymix[cloud, H2O], rtol=1e-12)


# ---------------------------------------------------------------------------
# Runs
# ---------------------------------------------------------------------------


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_water_above_the_trap_falls_by_the_flux_that_leaves_the_column(
    tmp_path, validation_plot
):
    """Above the trap a constant water flux F needs dx/dz = -F / (K n).

    Reference: the steady solution x(p) = x_trap - F H k_B T / K (1 / p - 1 / p_trap) of the
    diffusion equation in an isothermal column with scale height H. The run starts with 2 times
    too much water above the trap. A trap 1 layer too low or too high gives another x_trap, and
    a free cloud fills the column with the deep water.
    """
    flux = 1.5e14  # water that leaves through the top [cm-2 s-1]

    def water(p):
        return np.where(p < CLOUD[1], 2.0, 1.0) * _water_profile(p)

    def steady(clouds):
        steps = dict(dttry=1e5, dt_max=1e7)
        column = _start(tmp_path, water, use_topflux=True, hold_water_clouds=clouds, **steps)
        column[3].top_flux[H2O] = -flux
        return _run(column, 1e8)[:, H2O].copy(), column

    x, (_, solver, _, atm, _, _) = steady([CLOUD])
    cloud = solver.water_hold.clouds[0]
    p = atm.pco
    trap = np.flatnonzero(p >= CLOUD[1])[-1]  # from the setting, not from the solver
    height = kb * T_GAS * Navo / (28.03 * GRAVITY)  # of CO and C2H4 [cm]
    x_trap = _water_profile(p)[trap]
    law = x_trap - flux * height * kb * T_GAS / KZZ * (1 / p[trap:] - 1 / p[trap])
    assert law[-1] < 0.6 * law[0]
    np.testing.assert_allclose(x[trap:], law, rtol=0.01)
    np.testing.assert_allclose(x[cloud], _water_profile(p)[cloud], rtol=1e-6)
    others = {
        f'trap 1 layer too {name}': steady([(CLOUD[0], 0.99 * P_LAYERS[trap + shift])])[0]
        for name, shift in (('low', -1), ('high', 1))
    }
    others['no held water'] = steady([])[0]
    for wrong in others.values():
        assert np.all(wrong[trap + 1 :] > 1.1 * law[1:])

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8.4, 4.6))
        ax.loglog(law, p[trap:] / 1e6, color='0.55', lw=5, alpha=0.6, label='analytical')
        ax.loglog(x, p / 1e6, 'o-', ms=3.5, markevery=2, label='held cloud')
        for (name, val), style in zip(others.items(), ('--', ':', '-.')):
            ax.loglog(val, p / 1e6, style, label=name)
        ax.axhline(CLOUD[0] / 1e6, color='0.55', lw=0.8, label='cloud base and trap')
        ax.axhline(CLOUD[1] / 1e6, color='0.55', lw=0.8)
        ax.invert_yaxis()
        ax.set(xlabel='Mixing ratio of water', ylabel='Pressure [bar]')
        ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize='small')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'held_water_above_the_trap')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_a_held_cloud_keeps_the_columns_and_the_ratios_of_the_dry_gases(
    tmp_path, validation_plot
):
    """Without chemistry and without a flux at the ends, a cloud column stays as it starts.

    2 dry gases of the same mass with the same ratio in every layer have nothing to mix. With
    the mixing law of the free layers, dry gas flows down out of the cloud, and the step back to
    a fixed total density then takes deep water away.
    """
    dry = [CO, C2H4]

    def change(dt_max, rule_2=True):
        column = _start(tmp_path, dttry=1e5, dt_max=dt_max)
        _, solver, var, atm, _, _ = column
        if not rule_2:
            mixing = solver.water_hold._dry_mixing
            solver.water_hold._dry_mixing = lambda *a: tuple(0.0 * c for c in mixing(*a))
        before, x0 = _columns(var.y, atm), var.ymix.copy()
        x = _run(column, 1e8)
        spread = np.ptp(x[:, CO] / x[:, dry].sum(axis=1)) / DRY['CO']
        columns = _columns(var.y, atm)[[H2O, *dry]] / before[[H2O, *dry]] - 1.0
        return columns, spread, x[:, H2O] / x0[:, H2O], atm.pco

    runs = {dt: change(dt) for dt in (3e6, 3e7)}
    for columns, spread, water, _ in runs.values():
        assert np.all(np.abs(columns) < 1e-3)
        assert spread < 1e-3
        np.testing.assert_allclose(water, 1.0, atol=1e-3)
    columns, _, lost, p = change(3e6, rule_2=False)
    assert columns[0] < -0.05
    assert np.all(columns[1:] > 5e-3)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8.4, 4.6))
        for (dt, run), marker, first in zip(runs.items(), ('o-', 's--'), (0, 2)):
            label = f'held, steps to {dt:.0e} s'
            ax.semilogy(run[2], p / 1e6, marker, ms=3.5, markevery=(first, 4), label=label)
        ax.semilogy(lost, p / 1e6, '-.', label='without the dry mixing law')
        ax.axhline(CLOUD[0] / 1e6, color='0.55', lw=0.8, label='cloud base and trap')
        ax.axhline(CLOUD[1] / 1e6, color='0.55', lw=0.8)
        ax.invert_yaxis()
        ax.set(xlabel='Water after 1e8 s / water at the start', ylabel='Pressure [bar]')
        ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize='small')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'held_water_dry_columns')


@pytest.mark.physics_invariant
def test_water_climbs_past_two_clouds_and_the_deep_gas_pays(tmp_path):
    """Water between 2 clouds comes from the lower trap, and the layers below pay the loss.

    Above each trap the profile is that of 1 cloud, x(p) = x_trap - F H k_B T / K (1/p - 1/p_trap).
    The step to a fixed total density fills the gap with deep gas, so the column of water loses
    F t (1 - x_deep).
    """
    flux = 3e13
    steps = dict(dttry=1e5, dt_max=1e6, use_topflux=True)
    column = _start(tmp_path, _two_cloud_water, hold_water_clouds=TWO_CLOUDS, **steps)
    _, solver, var, atm, _, _ = column
    atm.top_flux[H2O] = -flux
    before = _columns(var.y, atm)[H2O]
    x = _run(column, 1e8)[:, H2O]
    lower, upper = solver.water_hold.clouds
    p = atm.pco
    height = kb * T_GAS * Navo / (28.03 * GRAVITY)  # [cm]
    for cloud, end in ((lower, upper[0]), (upper, NZ)):
        trap, free = cloud[-1], slice(cloud[-1], end)
        law = x[trap] - flux * height * kb * T_GAS / KZZ * (1 / p[free] - 1 / p[trap])
        np.testing.assert_allclose(x[free], law, rtol=0.01)
    assert _columns(var.y, atm)[H2O] - before == pytest.approx(
        -flux * var.t * (1.0 - X_DEEP), rel=0.02
    )
    held = [*lower, *upper]
    np.testing.assert_allclose(x[held], _two_cloud_water(p)[held], rtol=1e-4)


@pytest.mark.physics_invariant
def test_the_loss_of_the_deep_water_does_not_depend_on_the_layers(tmp_path):
    """The gas below the cloud loses what leaves the column, with 20, 40 or 80 layers.

    With mixing through the cloud base it would lose K n dx / dz instead, a flux that doubles
    when the layers are half as high.
    """
    flux, loss, mixed = 1.5e14, [], []
    for nz in (20, 40, 80):
        column = _start(tmp_path, nz=nz, dttry=1e5, dt_max=1e7, use_topflux=True)
        _, solver, var, atm, _, _ = column
        atm.top_flux[H2O] = -flux
        before = _columns(var.y, atm)[H2O]
        x = _run(column, 1e8)[:, H2O]
        low = solver.water_hold.below[0]
        assert x[low] == pytest.approx(x[0], rel=1e-3)  # no step in the gas below the cloud
        loss.append((before - _columns(var.y, atm)[H2O]) / var.t)
        mixed.append(KZZ * atm.n_0[low] * (x[low] - x[low + 1]) / atm.dzi[low])
    np.testing.assert_allclose(loss, flux * (1.0 - X_DEEP), rtol=0.02)
    assert min(mixed) > 5 * flux


@pytest.mark.physics_invariant
def test_the_columns_keep_every_element_with_chemistry(tmp_path):
    """Chemistry in a hot cloud destroys water, and H, O and C stay in the column.

    The held layers have their start ratios after every step, although chemistry changes the
    number of molecules.
    The solver steps close the budget to round-off. The larger limit is for the step to a fixed
    total density, which has no budget: rain changes the total of the layers that it leaves.
    """
    settings = dict(chemistry=True, nz=12, Tiso=1000.0, dttry=1e-3, rtol=0.3)
    column = _start(tmp_path, dry={'CO': 0.9, 'H2': 0.1}, **settings)
    _, solver, var, atm, _, _ = column
    before, hold, step, moved = _columns(var.y, atm), solver.water_hold, solver.one_step, []
    cloud, x0 = hold.clouds[0], var.ymix[hold.clouds[0], H2O].copy()

    def checked(*args):
        result = step(*args)
        moved.append(np.abs(var.ymix[cloud, H2O] / x0 - 1.0).max())
        return result

    solver.one_step = checked
    _run(column, 1e4)
    after = _columns(var.y, atm)
    assert max(moved) < 1e-12
    np.testing.assert_allclose(after @ ATOMS, before @ ATOMS, rtol=1e-4)
    assert after[H2O] < 0.9 * before[H2O]
    assert np.all(np.abs(hold.drift) < 1e-12 * hold.start_column)
    assert np.any(hold.drift != 0.0)


@pytest.mark.physics_invariant
def test_a_column_with_57_percent_of_water_keeps_its_budget(tmp_path):
    """In steam-rich gas the deep layers pay the loss at the top, and nothing else changes.

    The step to a fixed total density fills the gap with deep gas, so the column of water loses
    F t (1 - x_deep) and the dry gas gains as much.
    """
    flux, deep = 1.5e14, 0.57
    column = _start(
        tmp_path,
        lambda p: _water_profile(p, deep=deep),
        dttry=1e5,
        dt_max=1e7,
        use_topflux=True,
    )
    _, solver, var, atm, _, _ = column
    atm.top_flux[H2O] = -flux
    before = _columns(var.y, atm)
    x = _run(column, 1e8)
    change = _columns(var.y, atm) - before
    lost = flux * var.t * (1.0 - deep)
    assert change[H2O] == pytest.approx(-lost, rel=0.05)  # 4 %: the gas above the trap adjusts
    assert change[CO] + change[C2H4] == pytest.approx(lost, rel=0.05)
    np.testing.assert_allclose(x[:, CO] / x[:, C2H4], DRY['CO'] / DRY['C2H4'], rtol=1e-9)
    cloud = solver.water_hold.clouds[0]
    np.testing.assert_allclose(
        x[cloud, H2O], _water_profile(atm.pco, deep=deep)[cloud], rtol=1e-4
    )


# ---------------------------------------------------------------------------
# Bookkeeping
# ---------------------------------------------------------------------------


@pytest.mark.physics_invariant
def test_the_budget_counts_the_fluxes_at_both_ends(tmp_path):
    """Water that enters or leaves through the ends is no drift of the budget."""
    column = _start(tmp_path, use_topflux=True, use_botflux=True)
    _, solver, var, atm, para, _ = column
    atm.top_flux[H2O], atm.bot_flux[H2O], atm.bot_vdep[H2O] = -3e13, 5e14, 1e-2
    hold, var.dt = solver.water_hold, 1e7
    gained = []
    for deposition in (atm.bot_vdep[H2O], 0.0):
        atm.bot_vdep[H2O], start = deposition, _columns(var.y, atm)[H2O]
        solver.solver(var, atm, para)
        gained.append(_columns(var.y, atm)[H2O] - start)
        assert np.all(np.abs(hold._step_drift) < 1e-11 * hold.start_column)
    assert gained[0] < -0.05 * start  # the deposition is the largest term
    assert gained[1] == pytest.approx((5e14 - 3e13) * var.dt, rel=1e-7)


@pytest.mark.physics_invariant
def test_the_end_of_a_step_resets_the_cloud_and_keeps_the_column(tmp_path):
    """The held layers return to their ratios; the layer below takes the difference."""
    _, solver, var, atm, _, _ = _start(tmp_path)
    hold, heights = solver.water_hold, layer_heights(atm)
    y = var.y.copy()
    sol = y.copy()
    rng = np.random.default_rng(2)
    sol[:, H2O] *= rng.uniform(0.9, 1.1, NZ)
    sol[:, CO] *= rng.uniform(0.9, 1.1, NZ)
    new = sol.copy()
    hold.restore(new, y, atm, np.zeros(ni), 1.0)
    cloud = hold.clouds[0]
    ratio = new[cloud, H2O] / new[cloud].sum(axis=1)
    np.testing.assert_allclose(ratio, var.ymix[cloud, H2O], rtol=1e-12)
    assert _columns(new, atm)[H2O] == pytest.approx(_columns(sol, atm)[H2O], rel=1e-14)
    changed = np.zeros(NZ, bool)
    changed[[hold.below[0], *cloud]] = True
    np.testing.assert_array_equal(np.any(new != sol, axis=1), changed)
    water, dry = heights @ (sol - y)[:, [H2O, CO]]
    np.testing.assert_allclose(hold._step_drift, [2.0 * water, water + dry], rtol=1e-9)


@pytest.mark.physics_invariant
def test_both_stages_of_a_step_leave_the_held_water_alone(tmp_path):
    """The held layers keep their water before the end of the step sets it.

    Otherwise a stage or the matrix without the rules shows only as a wrong budget.
    """
    column = _held_state(tmp_path, 'diffdf_no_mol')
    _, solver, var, atm, para, _ = column
    hold, start, ends = solver.water_hold, var.y.copy(), []
    restore, cloud = hold.restore, np.concatenate(hold.clouds)

    def recorded(sol, *args):
        ends.append(sol.copy())
        restore(sol, *args)

    hold.restore, var.dt = recorded, 1.0
    free = _tendency(column, start, 'diffdf_no_mol', held=False)[cloud, H2O]
    assert np.all(np.abs(free) * var.dt > 1e-6 * start[cloud, H2O])
    solver.solver(var, atm, para)
    np.testing.assert_allclose(ends[0][cloud, H2O], start[cloud, H2O], rtol=1e-12)


def _one_step(column, dt):
    """Take 1 accepted step of the solver, which starts with the time step `dt` [s]."""
    integ, solver, var, atm, para, _ = column
    integ.backup(var)
    var.dt = dt
    return solver.one_step(var, atm, para)


def _with_drift(column, monkeypatch, drifts, answers, name='_step_drift'):
    """Give the steps these errors of the solver, or of the rule, relative to the H and O columns."""
    solver, solve, drifts, answers = column[1], column[1].solver, iter(drifts), iter(answers)
    hold = solver.water_hold

    def drifting(*args):
        result = solve(*args)
        setattr(hold, name, next(drifts) * hold.start_column)
        return result

    monkeypatch.setattr(solver, 'solver', drifting)
    monkeypatch.setattr(solver, 'step_ok', lambda *args, **kwargs: next(answers))


def test_only_an_accepted_step_enters_the_budget(tmp_path, monkeypatch):
    """A step that the solver repeats leaves no trace."""
    column = _start(tmp_path)
    _with_drift(column, monkeypatch, [1e-7, 2e-7, 3e-7], [False, False, True])
    _one_step(column, 1.0)
    hold = column[1].water_hold
    np.testing.assert_allclose(hold.drift, 3e-7 * hold.start_column, rtol=1e-12)
    assert column[2].dt == pytest.approx(0.25, rel=1e-12)  # 2 repeats


@pytest.mark.parametrize('atom', [0, 1], ids=['H', 'O'])
@pytest.mark.parametrize('drifts', [(6e-7, 4.1e-7), (np.nan,)])
def test_a_budget_error_above_the_limit_stops_the_run(tmp_path, monkeypatch, drifts, atom):
    """The errors of the rules in all steps add up."""
    column = _start(tmp_path)
    drifts = [error * np.eye(2)[atom] for error in drifts]
    _with_drift(column, monkeypatch, drifts, [True] * len(drifts), '_step_error')
    for _ in drifts[:-1]:
        _one_step(column, 1.0)
    with pytest.raises(RuntimeError, match='changed the columns of H and O .*limit 1e-06'):
        _one_step(column, 1.0)


def test_the_limit_of_the_budget_follows_the_largest_column_so_far(tmp_path):
    """A column that grows to twice its start and then shrinks to half keeps the limit of twice."""
    column = _start(tmp_path)
    hold, ymix = column[1].water_hold, column[2].ymix
    start = hold.start_column
    hold._step_column, hold._step_error = 2.0 * start, np.zeros(2)
    hold.accept(ymix)
    hold._step_column, hold._step_error = 0.5 * start, 1.9e-6 * start
    hold.accept(ymix)
    np.testing.assert_allclose(hold.column, 2.0 * start, rtol=1e-14)
    hold._step_error = 0.2e-6 * start
    with pytest.raises(RuntimeError, match='limit 1e-06'):
        hold.accept(ymix)


def _lossy(hold, lost):
    """A rule 1 in which the layers below the clouds pay too little, by the parts in `lost`."""
    give_back = hold._give_back

    def lossy(water, heights):
        before = water[hold.below].copy()
        give_back(water, heights)
        water[hold.below] -= next(lost) * (water[hold.below] - before)

    return lossy


def test_a_rule_that_loses_water_stops_the_run(tmp_path, monkeypatch):
    """The run stops when the layer below pays 1 % too little in one stage of a step and 1 %
    too much in the other one, and it goes on with the correct rule."""
    column = _start(tmp_path)
    hold = column[1].water_hold
    for _ in range(5):
        _one_step(column, 1e5)
    assert np.all(hold.error < 1e-14 * hold.start_column)

    lost = cycle([0.01, 0.0, -0.01])  # first stage, matrix, second stage
    monkeypatch.setattr(hold, '_give_back', _lossy(hold, lost))
    with pytest.raises(RuntimeError, match='changed the columns of H and O .*limit 1e-06'):
        for _ in range(5):
            _one_step(column, 1e5)


def test_the_error_of_the_rule_is_the_water_that_a_step_loses(tmp_path, monkeypatch):
    """Each of the 2 stages counts for half of the step.

    Rule 1 pays 1 % too little in both, so the column loses what the rule books as its error.
    """
    column = _start(tmp_path)
    hold = column[1].water_hold
    monkeypatch.setattr(hold, '_give_back', _lossy(hold, cycle([0.01])))
    before = _columns(column[2].y, column[3])[H2O]
    _one_step(column, 1.0)
    lost = np.array([2.0, 1.0]) * abs(_columns(column[2].y, column[3])[H2O] - before)
    assert np.all(lost > 1e-11 * hold.start_column)
    np.testing.assert_allclose(hold._step_error, lost, rtol=1e-6)


def test_an_error_of_the_rule_counts_once(tmp_path, monkeypatch):
    """The steps after a wrong one, with the correct rule, add nothing to the sum."""
    column = _start(tmp_path)
    hold = column[1].water_hold
    with monkeypatch.context() as patch:
        patch.setattr(hold, '_give_back', _lossy(hold, cycle([1e-6])))
        _one_step(column, 1e5)
    error = hold.error.copy()
    assert np.all(error > 1e-14 * hold.start_column)
    for _ in range(3):
        _one_step(column, 1e5)
    np.testing.assert_allclose(hold.error, error, rtol=1e-3)


@pytest.mark.parametrize('atom', [0, 1], ids=['H', 'O'])
@pytest.mark.parametrize('error, warns', [(0.49e-4, False), (0.51e-4, True)])
def test_an_error_of_the_solver_gives_a_warning_at_the_end(
    tmp_path, monkeypatch, caplog, error, warns, atom
):
    """The band solver has this error without a cloud too: no stop, a warning above 1e-4."""
    column = _start(tmp_path)
    drifts = [error * np.eye(2)[atom], -error * np.eye(2)[atom]]
    _with_drift(column, monkeypatch, drifts, [True] * 2)
    for _ in drifts:
        _one_step(column, 1.0)
    hold = column[1].water_hold
    hold.report(column[2], column[3])
    assert hold.drift[atom] == pytest.approx(2.0 * error * hold.start_column[atom], rel=1e-9)
    assert ('solver steps changed the columns of H and O' in caplog.text) is warns


def test_a_column_without_hydrogen_has_a_closed_budget(tmp_path):
    """No H at the start and none after a step is no error of the budget."""
    column = _start(tmp_path, np.zeros_like, dry={'CO': 1.0}, atom_list=['O', 'C'])
    _one_step(column, 1.0)
    hold = column[1].water_hold
    assert hold.start_column[0] == 0.0 < hold.start_column[1]
    assert hold.drift[0] == 0.0


TEN_LAYERS = np.geomspace(P_BOTTOM, P_TOP, 10)  # layer centres [dyn cm-2]


@pytest.mark.physics_invariant
@pytest.mark.parametrize('dt', [1e2, 1e3, 1e4])
def test_water_can_flow_into_a_column_that_starts_dry(tmp_path, monkeypatch, caplog, dt):
    """Water that enters at the bottom reaches the dry layer below the cloud, for any first step.

    After a first step of 100 or 1000 s, this layer gets a small negative density in some steps,
    although it only gains water: these are repeated. At 1e4 s only the truncation error repeats
    steps. The budget has no H at the start, so its limit counts the H that came in.
    """
    column = _start(
        tmp_path,
        np.zeros_like,
        dry={'CO': 1.0},
        atom_list=['O', 'C'],
        nz=10,
        hold_water_clouds=[(1.01 * TEN_LAYERS[3], 0.99 * TEN_LAYERS[6])],
        use_botflux=True,
    )
    _, solver, var, atm, para, _ = column
    hold, atm.bot_flux[H2O] = solver.water_hold, 1e17
    assert hold.start_column[0] == 0.0
    entered, overdrawn, solve = 0.0, [], solver.solver

    def watched(*args):
        result = solve(*args)
        overdrawn.append(hold.short)
        return result

    monkeypatch.setattr(solver, 'solver', watched)
    for _ in range(3):
        _one_step(column, dt)
        entered += atm.bot_flux[H2O] * var.dt
    assert para.delta_count > 0
    assert any(overdrawn) is (dt < 1e4)
    assert np.all(var.y[:, H2O] >= 0.0)
    assert np.all(var.y[hold.clouds[0], H2O] == 0.0)
    # the step to a fixed density replaces some gas of the lowest layer, which is part water
    assert 0.5 * entered < _columns(var.y, atm)[H2O] <= (1.0 + 1e-9) * entered
    assert 0.0 < hold.column[0] <= (2.0 + 1e-9) * entered
    assert np.all(hold.error <= 1e-9 * hold.column)
    assert 0.0 < hold.drift[0] <= 1e-9 * hold.column[0]
    hold.report(var, atm)
    assert 'solver steps changed' not in caplog.text


@pytest.mark.physics_invariant
@pytest.mark.parametrize('dt', [1.0, 100.0])
@pytest.mark.parametrize('flux', [1e10, 1e13])
def test_a_slow_flow_of_water_fills_a_column_that_starts_dry(tmp_path, flux, dt):
    """The first water below the cloud counts as none and is cleared; this must not stop the run.

    The loss is far below the water that enters in 1e6 s, which stays in the column.
    """
    column = _start(
        tmp_path,
        np.zeros_like,
        dry={'CO': 1.0},
        atom_list=['O', 'C'],
        nz=10,
        hold_water_clouds=[(1.01 * TEN_LAYERS[3], 0.99 * TEN_LAYERS[6])],
        use_botflux=True,
        dttry=dt,
    )
    _, solver, var, atm, _, _ = column
    atm.bot_flux[H2O] = flux
    _run(column, 1e6)
    assert var.y[solver.water_hold.below[0], H2O] > 0.0
    assert _columns(var.y, atm)[H2O] == pytest.approx(flux * var.t, rel=1e-3)


@pytest.mark.parametrize('atom', [0, 1], ids=['H', 'O'])
@pytest.mark.parametrize('clouds', [[CLOUD], TWO_CLOUDS], ids=['1 cloud', '2 clouds'])
def test_only_a_loss_of_almost_no_water_is_free(tmp_path, clouds, atom):
    """Without H and O, a run may lose 10 times the water that counts as none, and not more.

    The gas of all held clouds together sets this water.
    """
    _, solver, var, atm, _, _ = _start(tmp_path, hold_water_clouds=clouds)
    hold = solver.water_hold
    hold.restore(var.y.copy(), var.y, atm, np.zeros(ni), 1.0)
    hold.column = hold._step_column = np.zeros(2)
    assert len(hold.clouds) == len(clouds)
    held = np.concatenate(hold.clouds)
    gas = layer_heights(atm)[held] @ var.y[held].sum(axis=1)  # [cm-2]
    free = 10 * 1e-13 * gas * np.array([2.0, 1.0]) * np.eye(2)[atom]
    hold._step_error = 0.99 * free
    hold.accept(var.ymix)
    hold._step_error = 0.02 * free
    limits = f'at least {2e-12 * gas:.1e} and {1e-12 * gas:.1e} cm-2)'
    with pytest.raises(RuntimeError, match=re.escape(limits)):
        hold.accept(var.ymix)


@pytest.mark.physics_invariant
def test_a_fixed_bottom_ratio_can_bring_the_first_hydrogen(tmp_path):
    """The limit of the budget also counts H from a lowest layer with a fixed ratio."""
    column = _start(
        tmp_path,
        np.zeros_like,
        dry={'CO': 1.0},
        atom_list=['O', 'C'],
        use_fix_sp_bot={'H2O': 0.1},
        const_Kzz=1e9,
    )
    _, solver, var, atm, _, _ = column
    for _ in range(5):
        _one_step(column, 1e4)
    hold = solver.water_hold
    assert hold.start_column[0] == 0.0 < var.y[hold.below[0], H2O]
    assert hold.column[0] == pytest.approx(2.0 * _columns(var.y, atm)[H2O], rel=0.1)
    assert np.all(hold.error <= 1e-9 * hold.column)


DRY_CLOUD = dict(const_Kzz=0.0, use_topflux=True, hold_water_clouds=[(CLOUD[0], 0.9 * P_TOP)])


@pytest.mark.physics_invariant
def test_a_step_that_overdraws_the_layer_below_is_repeated(tmp_path):
    """The layer below a cloud pays no more water than it has, and the column loses F dt.

    Nothing mixes, and the cloud reaches the top, so the layer below pays all that leaves there.
    """
    column = _start(tmp_path, **DRY_CLOUD)
    _, solver, var, atm, para, _ = column
    low = solver.water_hold.below[0]
    supply = layer_heights(atm)[low] * var.y[low, H2O]  # [cm-2]
    atm.top_flux[H2O] = -supply / 1e6
    before = _columns(var.y, atm)[H2O]
    _one_step(column, 1.6e6)
    assert (var.dt, para.delta_count) == (0.8e6, 1)
    assert _columns(var.y, atm)[H2O] - before == pytest.approx(-0.8 * supply, rel=1e-9)
    assert var.y[low, H2O] * layer_heights(atm)[low] == pytest.approx(0.2 * supply, rel=1e-9)


def test_a_run_stops_when_the_layer_below_has_no_water_left(tmp_path):
    """No step is short enough once the supply is used up."""
    column = _start(tmp_path, **DRY_CLOUD, dt_min=1.0)
    column[3].top_flux[H2O] = -1e17
    with pytest.raises(RuntimeError, match='below a held cloud has no water left'):
        for _ in range(100):
            _one_step(column, 1e6)


@pytest.mark.parametrize('flux', [1e11, 1e13], ids=['1e11', '1e13'])
@pytest.mark.parametrize('deep', [0.0, 1e-12], ids=['dry', 'trace'])
def test_no_water_appears_when_the_layer_below_is_empty(tmp_path, deep, flux):
    """With the default `dt_min` and `nega_cut`, small overdrafts stop the run too."""
    column = _start(tmp_path, lambda p: _water_profile(p, deep=deep or 1e-30), **DRY_CLOUD)
    _, solver, var, atm, _, _ = column
    low = solver.water_hold.below[0]
    if deep == 0.0:
        var.y[low, H2O] = 0.0
    supply = layer_heights(atm)[low] * var.y[low, H2O]  # [cm-2]
    atm.top_flux[H2O] = -flux
    time, dt = 0.0, 1e-2
    with pytest.raises(RuntimeError, match='below a held cloud has no water left'):  # noqa: PT012
        for _ in range(200):
            _one_step(column, dt)
            time, dt = time + var.dt, 2.0 * var.dt
    assert flux * time <= supply + 1e-9 * layer_heights(atm)[low] * atm.n_0[low]


def _wet_cloud(p):
    """10 % of water from the cloud base up, and none below it."""
    return np.where(p <= CLOUD[0], X_DEEP, 0.0)


def _split(var, gas, products, rate):
    """Let light split `gas` into `products` with this rate in each layer [s-1]."""
    light = var.pho_rate_index.values()
    var.k[next(i for i in light if re_dict[i] == [[gas], products])] = rate


@pytest.mark.physics_invariant
@pytest.mark.parametrize('kzz', [0.0, KZZ], ids=['still', 'mixed'])
@pytest.mark.parametrize('source', ['top flux', 'chemistry'])
def test_an_empty_layer_cannot_pay_for_dry_gas_that_grows_in_the_cloud(tmp_path, source, kzz):
    """More dry gas in a held layer needs more water, so the first step already stops the run.

    CO enters the top layer, or light splits C2H4 into C2H2 and H2. Shorter steps would take less
    than counts as water, and the run would hardly move.
    """
    column = _start(tmp_path, _wet_cloud, **DRY_CLOUD | {'const_Kzz': kzz})
    _, _, var, atm, para, _ = column
    if source == 'top flux':
        atm.top_flux[CO] = 1e15
    else:
        _split(var, 'C2H4', ['C2H2', 'H2'], np.full(NZ, 1e-9))
    with pytest.raises(RuntimeError, match='below a held cloud has no water left'):
        _one_step(column, 100.0)
    assert (var.dt, para.delta_count) == (100.0, 0)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('supply, stops', [(1.01, False), (0.99, True)])
def test_a_dry_layer_pays_with_the_water_that_flows_into_it(tmp_path, supply, stops):
    """CO that enters a cloud with the water ratio x needs x / (1 - x) times as much water.

    The run goes on when more than this flows into the layer below the cloud, and that layer
    keeps the rest.
    """
    cloud = [(1.01 * P_LAYERS[1], 0.9 * P_TOP)]
    settings = DRY_CLOUD | {'hold_water_clouds': cloud, 'use_botflux': True}
    column = _start(tmp_path, lambda p: np.where(p <= cloud[0][0], X_DEEP, 0.0), **settings)
    _, _, var, atm, para, _ = column
    atm.top_flux[CO], needed = 1e15, 1e15 * X_DEEP / (1.0 - X_DEEP)
    atm.bot_flux[H2O] = supply * needed
    if stops:
        with pytest.raises(RuntimeError, match='below a held cloud has no water left'):
            _one_step(column, 100.0)
        return
    _one_step(column, 100.0)
    assert (var.dt, para.delta_count) == (100.0, 0)
    left = layer_heights(atm)[0] * var.y[0, H2O]
    assert left == pytest.approx((supply - 1.0) * needed * var.dt, rel=1e-6)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('rtol', [0.25, 0.02])
@pytest.mark.parametrize('lack', [1.5, 2.0, 10.0])
def test_a_dry_layer_stops_the_run_when_light_uses_its_water(tmp_path, lack, rtol):
    """The layer below the cloud lacks 1.5 to 10 times what counts as water, `empty`.

    An error of a step below `empty` has no meaning. If it counted, the run would clear this water
    and repeat the same steps for ever.
    """
    cloud = [(1.01 * P_LAYERS[1], 0.9 * P_TOP)]
    settings = DRY_CLOUD | {'hold_water_clouds': cloud, 'use_botflux': True, 'rtol': rtol}
    column = _start(tmp_path, lambda p: np.where(p <= cloud[0][0], X_DEEP, 0.0), **settings)
    _, solver, var, atm, _, _ = column
    _split(var, 'H2O', ['H', 'OH'], 1.0 * (np.arange(NZ) == 0))
    flux = lack * solver.water_hold._empty(var.y, atm)[0] * layer_heights(atm)[0]  # [cm-2 s-1]
    atm.top_flux[H2O], atm.bot_flux[H2O] = -1e13, 1e13 - flux
    with pytest.raises(RuntimeError, match='no water left'):
        _one_step(column, 100.0)


@pytest.mark.physics_invariant
def test_a_step_too_long_for_the_payment_is_repeated_above_a_dry_layer(tmp_path):
    """Its truncation error counts for the water below the cloud too, also when this is negative.

    C2H4 splits in a held layer and needs water. H + H in this layer frees 0.1 % less at first and
    more after 0.02 s, so with short steps the layer below never lacks what counts as water.
    """
    dry = {'CO': 0.89, 'CO2': 0.1, 'C2H4': 0.01}
    column = _start(tmp_path, _wet_cloud, dry, **DRY_CLOUD)
    _, solver, var, atm, para, _ = column
    hold, heights, spec = solver.water_hold, layer_heights(atm), spec_list.index
    k, low = hold.clouds[0][0], hold.below[0]
    empty = hold._empty(var.y, atm)[0]
    unit = empty * heights[low] / heights[k] * (1.0 - X_DEEP) / X_DEEP  # needs `empty` of water
    var.y[k, C2H4] = 4900.0 * unit
    var.y[k, spec('H')] = 1e-4 * atm.n_0[k]
    var.y[k, CO] += atm.n_0[k] - var.y[k].sum()
    for loss, gain, gas, rate in (
        (['C2H4'], ['C2H2', 'H2'], 'C2H4', 2.0429 * 4900.0 * unit),
        (['H', 'H'], ['H2'], 'H', 2.0 * 1e4 * unit),
        (['H', 'CO2'], ['OH', 'CO'], 'H', 1e-4 * atm.n_0[k]),
    ):
        only = {i: np.zeros(NZ) for i in var.k}
        number = next(i for i, reaction in re_dict.items() if reaction == [loss, gain])
        only[number][k] = 1.0
        var.k[number][k] = -rate / chemdf(var.y, atm.M, only)[k, spec(gas)]  # [cm-3 s-1]
    _one_step(column, 0.3)
    assert (var.dt, para.delta_count) == (0.15, 1)
    assert var.y[low, H2O] > empty


def test_a_run_stops_when_the_shortest_step_overdraws_the_layer_below(tmp_path):
    """Also when no step is accurate, so that `check_payment` never stops the run itself."""
    column = _start(tmp_path, **DRY_CLOUD, dt_min=1.0, rtol=-1.0)
    _, solver, var, atm, para, _ = column
    var.y[solver.water_hold.below[0], H2O] = 0.0
    atm.top_flux[H2O] = -1e17
    with pytest.raises(RuntimeError, match='below a held cloud has no water left'):
        _one_step(column, 100.0)
    assert (var.dt, para.delta_count) == (1.0, 7)  # 100, 50, ..., 1.5625 s


def test_a_step_that_is_too_long_does_not_stop_a_run_above_a_dry_layer(tmp_path):
    """An empty layer has to pay when an accurate step takes water from it at its start.

    Any other overdraft comes from the length of the step, which is repeated.
    """
    _, solver, var, atm, _, _ = _start(tmp_path)
    hold, low = solver.water_hold, solver.water_hold.below[0]
    var.y[low, H2O] = 0.0
    sol, first = var.y.copy(), np.zeros_like(var.y)
    first[low, H2O] = -1e-10 * atm.n_0[low]
    for left, short in ((-1e-10, True), (-1e-14, False), (0.0, False), (1e-10, False)):
        sol[low, H2O] = left * atm.n_0[low]
        hold.check_payment(sol, var.y, sol, first, atm, delta=0.3, rtol=0.25)
        assert hold.short is short
    sol[low, H2O] = -1e-10 * atm.n_0[low]
    for change in (0.0, 1e-10, -1e-14):  # at the start of the step, relative to the gas
        hold.check_payment(sol, var.y, sol, change / -1e-10 * first, atm, delta=0.2, rtol=0.25)
        assert hold.short
    coarse = sol.copy()
    for error, stops in ((0.3, False), (-0.3, False), (0.2, True), (-0.2, True)):
        coarse[low, H2O] = (1.0 + error) * sol[low, H2O]
        with pytest.raises(RuntimeError, match='no water left') if stops else nullcontext():
            hold.check_payment(sol, var.y, coarse, first, atm, delta=0.2, rtol=0.25)
        assert hold.short


@pytest.mark.parametrize('supply, stops', [(1.01, False), (0.99, True)])
def test_the_rates_at_the_start_decide_on_a_step_that_is_too_long(tmp_path, supply, stops):
    """A step that ends with too little water is repeated when more flows in at its start."""
    _, solver, var, atm, _, _ = _start(tmp_path, _wet_cloud)
    hold, heights = solver.water_hold, layer_heights(atm)
    low, held = hold.below[0], hold.clouds[0][0]
    var.y[low, H2O] = 0.0
    sol, first = var.y.copy(), np.zeros_like(var.y)
    sol[low, H2O], first[held, CO] = -1e-10 * atm.n_0[low], 1e-3 * atm.n_0[held]
    needed = heights[held] * first[held, CO] * X_DEEP / (1.0 - X_DEEP)  # [cm-2]
    first[low, H2O] = supply * needed / heights[low]
    with pytest.raises(RuntimeError, match='no water left') if stops else nullcontext():
        hold.check_payment(sol, var.y, sol, first, atm, delta=0.0, rtol=0.25)
    assert hold.short


def test_an_empty_layer_below_one_cloud_does_not_stop_the_step_of_another(tmp_path):
    """Only a layer that was empty and has to pay stops the run; a wet one repeats the step."""
    _, solver, var, atm, _, _ = _start(tmp_path, _two_cloud_water, hold_water_clouds=TWO_CLOUDS)
    hold = solver.water_hold
    for empty, wet in (hold.below, hold.below[::-1]):
        y = var.y.copy()
        y[empty, H2O] = 0.0
        sol, first = y.copy(), np.zeros_like(y)
        sol[wet, H2O], first[hold.below, H2O] = (
            -1e-5 * atm.n_0[wet],
            -1e-5 * atm.n_0[hold.below],
        )
        hold.check_payment(sol, y, sol, first, atm, delta=0.0, rtol=0.25)
        assert hold.short
        sol[empty, H2O] = -1e-5 * atm.n_0[empty]
        with pytest.raises(RuntimeError, match='no water left'):
            hold.check_payment(sol, y, sol, first, atm, delta=0.0, rtol=0.25)


@pytest.mark.parametrize(
    'before, after, end',
    [(0.0, -1e-14, 0.0), (0.0, 1e-14, 0.0), (1e-6, -1e-14, 0.0), (1e-6, 1e-14, 1e-14)],
)
def test_water_added_to_an_empty_layer_counts_as_an_error(tmp_path, before, after, end):
    """Round-off in a layer without water becomes 0; a trace that a wet layer keeps stays."""
    _, solver, var, atm, _, _ = _start(tmp_path)
    hold, low = solver.water_hold, solver.water_hold.below[0]
    y = var.y.copy()
    y[low, H2O] = before * atm.n_0[low]
    sol = y.copy()
    sol[low, H2O] = after * atm.n_0[low]
    # without a round-off of the held layers in the payment
    cloud = hold.clouds[0]
    dry = sol[cloud].sum(axis=1) - sol[cloud, H2O]
    sol[cloud, H2O] = hold.ratio[0] / (1.0 - hold.ratio[0]) * dry
    hold.restore(sol, y, atm, np.zeros(ni), 1.0)
    assert sol[low, H2O] == pytest.approx(end * atm.n_0[low], rel=0.02, abs=1e-300)
    added = layer_heights(atm)[low] * abs(end - after) * atm.n_0[low]
    np.testing.assert_allclose(hold._step_error, [2.0 * added, added], rtol=0.02, atol=1.0)


@pytest.mark.parametrize('bad', ['negative', 'nan'])
def test_an_invalid_column_is_not_a_water_shortage(tmp_path, monkeypatch, bad):
    """A failed solve cannot tell whether the layer below a cloud can supply water."""
    _, solver, var, atm, para, _ = _start(tmp_path)
    var.dt = solver.cfg.dt_min
    solver.water_hold.short = True  # a previous attempt ran out of water
    second = -4 * (1 + 1 / np.sqrt(2)) * var.y  # solution of -y
    if bad == 'nan':
        second[0, CO] = np.nan
    stages = iter([np.zeros(var.y.size), second.ravel()])
    monkeypatch.setattr(solver.water_hold, 'bordered', lambda solve: lambda rhs: next(stages))
    with pytest.raises(RuntimeError, match='Non-finite truncation error'):
        solver.one_step(var, atm, para)
    assert not solver.water_hold.short


def test_the_solver_tells_the_hold_whether_a_step_is_accurate(tmp_path):
    """The same overdraft of an empty layer stops an accurate step and repeats another one.

    Strong light in the lowest layer, far below the cloud, makes the step inaccurate.
    """
    column = _start(tmp_path, **DRY_CLOUD)
    _, solver, var, atm, para, _ = column
    var.y[solver.water_hold.below[0], H2O] = 0.0
    atm.top_flux[H2O], var.dt, start = -1e13, 1.0, var.y.copy()
    _split(var, 'C2H4', ['C2H2', 'H2'], 10.0 * (np.arange(NZ) == 0))
    solver.solver(var, atm, para)
    assert (solver.water_hold.short, para.delta) == (True, np.inf)
    var.y = start
    _split(var, 'C2H4', ['C2H2', 'H2'], np.zeros(NZ))
    with pytest.raises(RuntimeError, match='no water left'):
        solver.solver(var, atm, para)


def test_the_payment_check_gets_the_change_at_the_start_of_the_step(tmp_path, monkeypatch):
    """It is the time step times the tendency of the start state, in cm-3."""
    column = _start(tmp_path, use_topflux=True)
    _, solver, var, atm, para, _ = column
    atm.top_flux[H2O], var.dt, start, seen = -1e14, 1e3, var.y.copy(), []
    monkeypatch.setattr(
        solver.water_hold,
        'check_payment',
        lambda sol, y, yk2, first, *others: seen.append(first),
    )
    solver.solver(var, atm, para)
    expected = 1e3 * _tendency(column, start, 'diffdf_no_mol')
    assert np.abs(expected[:, H2O]).max() > 0.0
    np.testing.assert_allclose(seen[0], expected, rtol=1e-9, atol=1e-9 * np.abs(expected).max())


def test_each_cloud_sets_what_counts_as_no_water_below_it(tmp_path):
    """The threshold is 1e-13 of the gas in the cloud above that layer, for each cloud alone."""
    _, solver, var, atm, _, _ = _start(tmp_path, _two_cloud_water, hold_water_clouds=TWO_CLOUDS)
    hold, heights = solver.water_hold, layer_heights(atm)
    empty = hold._empty(var.y, atm)
    for cloud, low, value in zip(hold.clouds, hold.below, empty):
        gas = sum(heights[k] * var.y[k].sum() for k in cloud)
        assert value * heights[low] == pytest.approx(1e-13 * gas, rel=1e-12)
    assert empty[0] > 2.0 * empty[1]
    y = var.y.copy()
    y[hold.below, H2O] = 0.0
    sol = y.copy()
    sol[hold.below, H2O] = 0.5 * empty
    hold.restore(sol, y, atm, np.zeros(ni), 1.0)
    np.testing.assert_array_equal(sol[hold.below, H2O], 0.0)


@pytest.mark.parametrize('p_bottom', [1e6, 1e8])
@pytest.mark.parametrize('trap', [X_TRAP, 0.89])
def test_round_off_of_a_dense_cloud_is_no_overdraft(tmp_path, p_bottom, trap):
    """Above a dry layer, a step in which nothing changes is accepted at any pressure."""
    cloud = (p_bottom * 0.5, p_bottom * 0.01)
    column = _start(
        tmp_path,
        lambda p: np.where((p <= cloud[0]) & (p >= cloud[1]), trap, 0.0),
        const_Kzz=0.0,
        P_b=p_bottom,
        hold_water_clouds=[cloud],
    )
    _, solver, var, _, para, _ = column
    var.y *= np.random.default_rng(3).uniform(0.9, 1.1, NZ)[:, None]
    for _ in range(5):
        _one_step(column, 1.0)
    assert (var.dt, para.delta_count) == (1.0, 0)
    assert np.all(solver.water_hold.error < 1e-12 * solver.water_hold.start_column)


def test_a_step_accepted_at_the_shortest_time_step_is_checked(tmp_path, monkeypatch):
    """The solver goes on from a step that it rejects at `dt_min`, so the limits hold there."""
    column = _start(tmp_path, lambda p: _water_profile(p, deep=0.95), hold_water_clouds=[])
    var, atm = column[2], column[3]
    x = np.where(var.ymix[:, H2O] > 0.9, 0.5, var.ymix[:, H2O])
    solver, steam = column[1], var.ymix.copy()
    var.ymix[:, H2O] = x
    solver.hold_water([np.arange(10, 21)], var, atm)
    monkeypatch.setattr(solver, 'step_ok', lambda *args, **kwargs: False)
    var.ymix = steam
    with pytest.raises(RuntimeError, match='below a held cloud has more than 90% of water'):
        _one_step(column, solver.cfg.dt_min)


@pytest.mark.physics_invariant
def test_particles_at_the_start_do_not_change_the_held_ratio(tmp_path):
    """The held ratio counts the gas only, as the solver does, also without `use_condense`."""
    column = _start(tmp_path, dry={'CO': 0.7, 'CO2': 0.3}, const_Kzz=0.0, non_gas_sp=['CO2'])
    _, solver, var, atm, para, _ = column
    gas = var.y[:, atm.gas_indx].sum(axis=1)
    before = var.y.copy()
    _one_step(column, 1.0)
    cloud = solver.water_hold.clouds[0]
    np.testing.assert_allclose(
        solver.water_hold.ratio[0], (before[:, H2O] / gas)[cloud], rtol=1e-12
    )
    np.testing.assert_allclose(var.y, before, rtol=1e-12)
    assert para.delta_count == 0
    # 60 % of water in all species is 92 % of the gas
    cfg = column[0].cfg
    var.y = atm.n_0[:, None] * np.array(
        [{'H2O': 0.6, 'CO': 0.05, 'CO2': 0.35}.get(sp, 0.0) for sp in spec_list]
    )
    var.ymix = var.y / atm.n_0[:, None]
    with pytest.raises(ValueError, match='more than 90% of water'):
        op.held_clouds(cfg, var, atm)


@pytest.mark.physics_invariant
def test_a_fixed_bottom_ratio_supplies_the_water_of_the_cloud(tmp_path):
    """A lowest layer with a fixed ratio is a reservoir: it pays more than its own content."""
    cloud = (1.01 * P_LAYERS[1], 0.9 * P_TOP)
    settings = DRY_CLOUD | {'hold_water_clouds': [cloud], 'use_fix_sp_bot': {'H2O': 0.1}}
    column = _start(tmp_path, **settings)
    _, solver, var, atm, para, _ = column
    supply = layer_heights(atm)[0] * var.y[0, H2O]
    atm.top_flux[H2O] = -supply / 1e6
    _one_step(column, 5e6)
    assert (var.dt, para.delta_count) == (5e6, 0)
    assert var.y[0, H2O] == pytest.approx(0.1 * atm.n_0[0], rel=1e-12)
    assert np.all(solver.water_hold.drift < 1e-11 * solver.water_hold.start_column)


@pytest.mark.physics_invariant
def test_densities_of_another_temperature_move_no_water(tmp_path):
    """A start from an earlier run at another temperature keeps the ratios of every layer."""
    column = _start(tmp_path, const_Kzz=0.0)
    var = column[2]
    x = var.ymix.copy()
    var.y *= np.linspace(0.8, 1.3, NZ)[:, None]
    _one_step(column, 1.0)
    np.testing.assert_allclose(var.ymix, x, rtol=1e-12)
    hold = column[1].water_hold
    assert np.all(hold.drift < 1e-12 * hold.start_column)


def test_a_run_stops_when_the_gas_below_the_cloud_turns_to_steam(tmp_path):
    """The limit of 90 % of water holds during the run, not only at the start."""
    column = _start(tmp_path, lambda p: _water_profile(p, deep=0.895), use_botflux=True)
    _, solver, var, atm, _, _ = column
    _one_step(column, 1.0)
    atm.bot_flux[H2O] = 0.2 * _columns(var.y, atm)[H2O] / 1e8  # [cm-2 s-1]
    atm.Kzz[: solver.water_hold.below[0]] = 1e10
    with pytest.raises(RuntimeError, match='below a held cloud has more than 90% of water'):
        for _ in range(20):
            _one_step(column, 1e7)


@pytest.mark.parametrize('cloud', [0, 1], ids=['lower', 'upper'])
def test_steam_below_any_cloud_stops_the_run(tmp_path, cloud):
    """The limit of 90 % of water holds in the layer below each cloud, and only there."""
    column = _start(tmp_path, _two_cloud_water, hold_water_clouds=TWO_CLOUDS)
    hold, ymix = column[1].water_hold, column[2].ymix.copy()
    ymix[hold.below[cloud] - 1, H2O] = 0.95
    hold.accept(ymix)
    ymix[hold.below[cloud], H2O] = 0.899
    hold.accept(ymix)
    ymix[hold.below[cloud], H2O] = 0.901
    with pytest.raises(RuntimeError, match='below a held cloud has more than 90% of water'):
        hold.accept(ymix)


@pytest.mark.parametrize(
    'factor, level', [(0.899, 'WARNING'), (0.901, 'INFO'), (1.099, 'INFO'), (1.101, 'WARNING')]
)
def test_a_large_change_of_the_deep_water_gives_a_warning(tmp_path, caplog, factor, level):
    """The report compares the water below the cloud with its start, not that in the cloud."""
    _, solver, var, atm, _, _ = _start(tmp_path)
    low = slice(0, solver.water_hold.below[0] + 1)
    moved = (1.0 - factor) * var.y[low, H2O]
    var.y[low, H2O] -= moved
    var.y[low, CO] += moved
    var.y[solver.water_hold.clouds[0], H2O] *= 0.5
    caplog.set_level('INFO', logger='fwl')
    solver.water_hold.report(var, atm)
    last = caplog.records[-1]
    assert last.levelname == level
    assert f'went from 1.000e-01 to {0.1 * factor:.3e}' in last.message


@pytest.mark.parametrize('x, level', [(0.0, 'INFO'), (1e-9, 'WARNING')])
def test_water_in_a_deep_gas_that_was_dry_gives_a_warning(tmp_path, caplog, x, level):
    """Without water at the start there is no relative change; any water is reported."""
    _, solver, var, atm, _, _ = _start(tmp_path, np.zeros_like)
    var.y[:, H2O] = x * atm.n_0
    caplog.set_level('INFO', logger='fwl')
    solver.water_hold.report(var, atm)
    assert caplog.records[-1].levelname == level
    assert f'went from 0.000e+00 to {x:.3e}' in caplog.records[-1].message


def test_the_report_counts_the_molecules_below_the_cloud(tmp_path, caplog):
    """Water that leaves the lowest, densest layer counts more than the mean over the layers."""
    _, solver, var, atm, _, _ = _start(tmp_path)
    low = slice(0, solver.water_hold.below[0] + 1)
    column = layer_heights(atm)[low] * var.y[low, H2O]  # [cm-2]
    moved = 0.5 * var.y[0, H2O]
    var.y[0, H2O] -= moved
    var.y[0, CO] += moved
    lost = 0.5 * column[0] / column.sum()
    assert lost > 1.5 * 0.5 / column.size
    caplog.set_level('INFO', logger='fwl')
    solver.water_hold.report(var, atm)
    assert f'to {0.1 * (1.0 - lost):.3e}' in caplog.records[-1].message


def test_the_start_logs_the_place_of_each_cloud(tmp_path, caplog):
    """One line for each cloud, with the layers, pressures and temperatures of its 2 ends."""
    settings = {'water': _two_cloud_water, 'hold_water_clouds': TWO_CLOUDS}
    integ, _, var, atm, _, _ = _start(tmp_path, **settings)
    atm.Tco = 300.0 - np.arange(NZ)  # [K]
    caplog.set_level('INFO', logger='fwl')
    caplog.clear()
    ends = [(held[0], held[-1]) for held in op.held_clouds(integ.cfg, var, atm)]
    assert ends == [(8, 15), (24, 31)]
    assert [record.message for record in caplog.records] == [
        f'Water is held in layers {low} to {top} (0 is the lowest), '
        f'from {P_LAYERS[low] / 1e6:.2e} bar and {300 - low}.0 K '
        f'to {P_LAYERS[top] / 1e6:.2e} bar and {300 - top}.0 K'
        for low, top in ends
    ]
    assert {record.levelname for record in caplog.records} == {'INFO'}


def test_the_start_shows_a_cloud_that_was_given_in_bar(tmp_path, caplog):
    """A cloud from 13 to 1.4 mbar, typed in bar, holds only the thin gas near 1e-8 bar."""
    caplog.set_level('INFO', logger='fwl')
    solver = _start(tmp_path, P_t=1e-2, hold_water_clouds=[(13e-3, 1.4e-3)])[1]
    assert [list(held) for held in solver.water_hold.clouds] == [[NZ - 1]]
    assert 'layers 39 to 39 (0 is the lowest), from 1.00e-08 bar and 250.0 K' in caplog.text


# ---------------------------------------------------------------------------
# Refused settings
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    'clouds, water, match',
    [
        ([(1e8, 1e7)], X_DEEP, 'covers no layer'),
        ([(1.1 * P_LAYERS[5], 1.05 * P_LAYERS[5])], X_DEEP, 'covers no layer'),
        (
            [(P_LAYERS[5], P_LAYERS[9]), (0.99 * P_LAYERS[9], 1e3)],
            X_DEEP,
            'no free layer above',
        ),
        ([(P_LAYERS[5], 1e3), (P_LAYERS[7], 1e3)], X_DEEP, 'no free layer above'),
        ([(1e7, P_LAYERS[5]), (P_LAYERS[6], 1e3)], X_DEEP, 'no free layer above'),
        ([(1e7, P_LAYERS[5]), (P_LAYERS[3], 1e3)], X_DEEP, 'no free layer above'),
        ([(1e7, P_LAYERS[5]), (P_BOTTOM, P_LAYERS[3])], X_DEEP, 'no free layer above'),
        ([CLOUD], 0.95, 'more than 90% of water'),
    ],
    ids=[
        'below-the-column',
        'between-two-layers',
        'two-clouds-that-touch',
        'two-clouds-that-overlap',
        'next-to-a-cloud-in-the-lowest-layer',
        'over-a-cloud-in-the-lowest-layer',
        'two-clouds-in-the-lowest-layer',
        'steam',
    ],
)
def test_a_cloud_that_cannot_be_held_is_refused(tmp_path, clouds, water, match):
    """The message names the cloud by its pressures."""
    clouds = [(base * (1 + 1e-9), trap * (1 - 1e-9)) for base, trap in clouds]
    with pytest.raises(ValueError, match=match) as error:
        _start(tmp_path, lambda p: _water_profile(p, deep=water), hold_water_clouds=clouds)
    assert any(
        f'{base:.3g} to {trap:.3g} dyn cm-2' in str(error.value) for base, trap in clouds
    )


def test_a_bottom_without_water_cannot_pay_for_a_cloud(tmp_path):
    """A lowest layer with a fixed ratio of 0 would make the water that the cloud takes from it."""
    dry_bottom, base = {'H2O': 0.0}, 1.01 * P_LAYERS[1]
    with pytest.raises(ValueError, match='use_fix_sp_bot'):
        _start(
            tmp_path, hold_water_clouds=[CLOUD, (base, P_LAYERS[4])], use_fix_sp_bot=dry_bottom
        )
    for clouds, bottom in (
        ([(1.01 * P_LAYERS[2], P_LAYERS[4])], dry_bottom),
        ([(base, P_LAYERS[4])], {'H2O': 0.1}),
        ([(base, P_LAYERS[4])], {'CO2': 0.0}),
        ([], dry_bottom),
    ):
        solver = _start(tmp_path, hold_water_clouds=clouds, use_fix_sp_bot=bottom)[1]
        assert (solver.water_hold is None) == (not clouds)


def test_a_bottom_ratio_that_counts_as_no_water_cannot_pay_for_a_cloud(tmp_path):
    """A fixed ratio below 1e-13 counts as no supply, like 0."""
    cloud = [(1.01 * P_LAYERS[1], P_LAYERS[4])]
    with pytest.raises(ValueError, match='use_fix_sp_bot'):
        _start(tmp_path, hold_water_clouds=cloud, use_fix_sp_bot={'H2O': 1e-14})
    held = _start(tmp_path, hold_water_clouds=cloud, use_fix_sp_bot={'H2O': 1e-12})
    assert held[1].water_hold is not None


def test_a_stored_state_without_water_cannot_be_held(tmp_path):
    """The state of a network without H2O gives a cloud of 0 water, as a table does."""
    stored = tmp_path / 'state.vul'

    def start(names, clouds):
        state = {'variable': {'species': names, 'y': np.full((NZ, len(names)), 1e15)}}
        stored.write_bytes(pickle.dumps(state))
        return _start(
            tmp_path, ini_mix='vulcan_ini', vul_ini=str(stored), hold_water_clouds=clouds
        )

    with pytest.raises(ValueError, match='hold_water_clouds needs H2O in the state'):
        start(['CO'], [CLOUD])
    assert start(['CO'], [])[1].water_hold is None
    assert start(['CO', 'H2O'], [CLOUD])[1].water_hold is not None


def test_a_table_without_water_cannot_be_held(tmp_path):
    """A missing column counts as 0; a cloud without water needs a column of zeros."""

    def start(names, clouds):
        rows = np.column_stack([P_LAYERS, *[np.full(NZ, 0.5)] * (len(names) - 1)])
        table = tmp_path / 'table.txt'
        np.savetxt(table, rows, header='a table\n' + ' '.join(names), comments='')
        return _start(tmp_path, ini_mix='table', vul_ini=str(table), hold_water_clouds=clouds)

    with pytest.raises(ValueError, match='hold_water_clouds needs a column H2O in the table'):
        start(['Pressure', 'CO'], [CLOUD])
    assert start(['Pressure', 'CO'], [])[1].water_hold is None
    assert start(['Pressure', 'CO', 'H2O'], [CLOUD])[1].water_hold is not None


def test_clouds_in_any_order_and_a_cloud_of_one_layer_are_held(tmp_path):
    """1 free layer between 2 clouds is enough; no cloud leaves the solver as it is."""
    one, two = (P_LAYERS[k] for k in (9, 11))
    clouds = [(1.01 * two, 0.99 * two), (1.01 * one, 0.99 * one)]
    solver = _start(tmp_path, hold_water_clouds=clouds)[1]
    assert [list(held) for held in solver.water_hold.clouds] == [[9], [11]]
    assert _start(tmp_path, hold_water_clouds=[])[1].water_hold is None


def test_a_cloud_includes_the_layers_at_its_limits():
    """A layer whose centre has exactly the pressure of the base or of the trap is held."""
    pco, dry = np.array([1e6, 1e5, 1e4, 1e3, 1e2]), np.zeros(5)
    assert [list(held) for held in cloud_layers([(1e5, 1e3)], pco, dry)] == [[1, 2, 3]]
    assert [list(held) for held in cloud_layers([(1e4, 1e4)], pco, dry)] == [[2]]


@pytest.mark.parametrize(
    'nz, limits, cloud, held',
    [
        (40, (1e6, 300.0), (300.0, 300.0), [39]),
        (40, (1e6, 50.0), (50.0, 50.0), [39]),
        (46, (2.2e6, 100.0), (2.2e6, 1e6), None),
    ],
    ids=['top-layer-above-the-limit', 'top-layer-below-the-limit', 'the-lowest-layer'],
)
def test_the_ends_of_the_grid_can_limit_a_cloud(caplog, nz, limits, cloud, held):
    """The pressure grid of a run misses `P_b` and `P_t` by round-off, and a cloud does not."""
    cfg = Config()
    cfg.nz, (cfg.P_b, cfg.P_t) = nz, limits
    pco = store.AtmData(cfg).pco
    assert not set(cloud) & {pco[0], pco[-1]}
    layers = cloud_layers([cloud], pco, np.zeros(nz))
    assert [list(each) for each in layers] == ([held] if held else [])
    assert ('its water is not held' in caplog.text) == (held is None)


@pytest.mark.parametrize('layer', [1, 2, 3], ids=['below', 'base', 'trap'])
def test_90_percent_of_water_can_be_held_and_more_cannot(layer):
    """The limit counts for the layers of the cloud and for the layer below it."""
    pco, x = np.array([1e6, 1e5, 1e4, 1e3, 1e2]), np.full(5, 0.1)
    for water, valid in (
        (0.9, True),
        (0.0, True),
        (0.9001, False),
        (-1e-9, False),
        (np.nan, False),
    ):
        x[layer] = water
        if valid:
            assert [list(held) for held in cloud_layers([(1e4, 1e3)], pco, x)] == [[2, 3]]
        else:
            with pytest.raises(ValueError, match='more than 90% of water'):
                cloud_layers([(1e4, 1e3)], pco, x)


@pytest.mark.parametrize('base', [2 * P_BOTTOM, 1.01 * P_LAYERS[0]])
def test_a_cloud_in_the_lowest_layer_is_not_held(tmp_path, caplog, base):
    """No layer lies below it to take the rain: a warning, and the other clouds are held."""
    ground, high = (base, 0.99 * P_LAYERS[3]), (1.01 * P_LAYERS[9], 0.99 * P_LAYERS[11])
    assert _start(tmp_path, hold_water_clouds=[ground])[1].water_hold is None
    assert 'reaches the lowest layer: its water is not held' in caplog.text
    solver = _start(tmp_path, hold_water_clouds=[ground, high])[1]
    assert [list(held) for held in solver.water_hold.clouds] == [[9, 10, 11]]


def test_a_charged_species_precludes_held_water_even_with_use_ion_off(tmp_path, monkeypatch):
    """The composition table identifies a charged network independently of the setting."""
    integ, _, var, atm, _, _ = _start(tmp_path)
    assert not integ.cfg.use_ion
    monkeypatch.setattr(op, 'species', ['H2O_p' if sp == 'H2' else sp for sp in spec_list])
    with pytest.raises(ValueError, match='ion'):
        op.held_clouds(integ.cfg, var, atm)
    integ.cfg.hold_water_clouds = []
    assert op.held_clouds(integ.cfg, var, atm) == []


def test_a_network_without_water_is_refused(tmp_path, monkeypatch):
    """The rule needs H2O among the species."""
    integ, _, var, atm, _, _ = _start(tmp_path)
    monkeypatch.setattr(op, 'species', ['steam' if sp == 'H2O' else sp for sp in spec_list])
    with pytest.raises(ValueError, match='needs H2O in the network'):
        op.held_clouds(integ.cfg, var, atm)
    integ.cfg.hold_water_clouds = []
    assert op.held_clouds(integ.cfg, var, atm) == []


CONDENSING = {'use_condense': True, 'condense_sp': ['H2O']}


@pytest.mark.parametrize(
    'settings, match',
    [
        ({'hold_water_clouds': 'auto'}, 'must be a list of pairs'),
        ({'hold_water_clouds': CLOUD}, 'needs the pressures'),
        ({'hold_water_clouds': [CLOUD[::-1]]}, 'with base >= trap'),
        ({'use_vz': True, 'const_vz': 1.0}, 'vertical wind'),
        ({'use_vz': True, 'vz_prof': 'file'}, 'vertical wind'),
        ({'use_ion': True}, 'use_ion'),
        ({'use_vm_mol': True}, 'use_vm_mol'),
        ({'agni_call_frq': 5}, 'climate update'),
        (CONDENSING, 'H2O in condense_sp'),
        (CONDENSING | {'condense_sp': ['S8'], 'fix_species': ['S8']}, 'fix_species'),
        (CONDENSING | {'condense_sp': ['NH3'], 'use_relax': ['NH3']}, 'use_relax'),
        ({'non_gas_sp': ['H2O']}, 'H2O in non_gas_sp'),
    ],
)
def test_a_run_with_unusable_hold_settings_stops_before_the_network(
    tmp_path, monkeypatch, settings, match
):
    """The refusal names the setting, and the old results stay."""
    monkeypatch.setattr('vulcan.vulcan.make_all', lambda cfg: pytest.fail('network was made'))
    monkeypatch.setattr('vulcan.vulcan.check_climate_config', lambda *args: None)
    monkeypatch.setattr('vulcan.vulcan.check_condensation_config', lambda *args: None)
    cfg = Config()
    cfg.output_dir, cfg.plot_dir = f'{tmp_path}/', f'{tmp_path}/plot/'
    cfg.hold_water_clouds = [CLOUD]
    for key, value in settings.items():
        setattr(cfg, key, value)
    old = tmp_path / 'old.vul'
    old.write_text('result')
    with pytest.raises(ValueError, match=match):
        run_vulcan(cfg)
    assert old.read_text() == 'result'


@pytest.mark.parametrize(
    'settings',
    [
        {},
        {'hold_water_clouds': [], 'use_ion': True},
        {'hold_water_clouds': [], 'use_vm_mol': True, 'agni_call_frq': 5} | CONDENSING,
        {'use_vz': True, 'vz_prof': 'const', 'const_vz': 0},
        {'use_vz': False, 'const_vz': 5.0},
        {'use_condense': False, 'condense_sp': ['H2O'], 'fix_species': ['H2O']},
        {'use_condense': False, 'use_relax': ['NH3']},
        CONDENSING | {'condense_sp': ['S8']},
        {'use_moldiff': True, 'use_settling': True},
    ],
)
def test_hold_settings_that_can_work_are_accepted(settings):
    """Only a combination that cannot work is refused; without a cloud, everything is allowed."""
    cfg = Config()
    cfg.hold_water_clouds = [CLOUD]
    for key, value in settings.items():
        setattr(cfg, key, value)
    assert check_hold_config(cfg) is None
    if cfg.hold_water_clouds:
        with pytest.raises(ValueError, match='climate update'):
            check_hold_config(cfg, coupled=True)
