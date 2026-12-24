"""Water held in a cloud: budgets, transport against analytical profiles, and refused settings.

The columns are isothermal, with constant mixing, on a planet so large that gravity is constant.
Most have no chemistry, so that the exact result is known.
"""

from __future__ import annotations

import numpy as np
import pytest

from vulcan import Config, build_atm, op, run_vulcan, store
from vulcan.build_atm import compo, compo_row
from vulcan.chem_funs import chemdf, ni, nr, spec_list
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
    if cfg.hold_water_clouds:
        solver.hold_water(var, atm)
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
    too much water above the trap. A cloud held 1 layer too low or too high gives another
    x_trap, and a free cloud fills the column with the deep water.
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
    p, trap = atm.pco, cloud[-1]
    height = kb * T_GAS * Navo / (28.03 * GRAVITY)  # of CO and C2H4 [cm]
    law = x[trap] - flux * height * kb * T_GAS / KZZ * (1 / p[trap:] - 1 / p[trap])
    assert law[-1] < 0.6 * law[0]
    np.testing.assert_allclose(x[trap:], law, rtol=0.01)
    np.testing.assert_allclose(x[cloud], _water_profile(p)[cloud], rtol=1e-6)
    others = {
        f'cloud 1 layer too {name}': steady([(CLOUD[0], 0.99 * P_LAYERS[trap + shift])])[0]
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
        for (dt, run), marker in zip(runs.items(), ('o-', 's--')):
            label = f'held, steps to {dt:.0e} s'
            ax.semilogy(run[2], p / 1e6, marker, ms=3.5, markevery=2, label=label)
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

    The solver steps close the budget to round-off. The larger limit is for the step to a fixed
    total density, which has no budget: rain changes the total of the layers that it leaves.
    """
    settings = dict(chemistry=True, nz=12, Tiso=1000.0, dttry=1e-3, rtol=0.3)
    column = _start(tmp_path, dry={'CO': 0.9, 'H2': 0.1}, **settings)
    _, solver, var, atm, _, _ = column
    before = _columns(var.y, atm)
    _run(column, 1e4)
    after, hold = _columns(var.y, atm), solver.water_hold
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
    sol[:, H2O] *= np.random.default_rng(2).uniform(0.9, 1.1, NZ)
    new = sol.copy()
    hold.restore(new, y, atm, np.zeros(ni))
    cloud = hold.clouds[0]
    np.testing.assert_allclose(new[cloud, H2O], y[cloud, H2O], rtol=1e-12)
    assert _columns(new, atm)[H2O] == pytest.approx(_columns(sol, atm)[H2O], rel=1e-14)
    changed = np.zeros(NZ, bool)
    changed[[hold.below[0], *cloud]] = True
    np.testing.assert_array_equal(np.any(new != sol, axis=1), changed)
    drift = heights @ (sol - y)[:, H2O]
    np.testing.assert_allclose(hold._step_drift, [2.0 * drift, drift], rtol=1e-9)


def test_only_an_accepted_step_enters_the_budget(tmp_path, monkeypatch):
    """A step that the solver repeats leaves no trace, and a drift above the limit stops the run."""
    _, solver, var, atm, para, _ = _start(tmp_path)
    hold, drifts, answers = solver.water_hold, [], iter([False, False, True])
    solve = solver.solver

    def drifting(*args):
        result = solve(*args)
        hold._step_drift = 1e-7 * hold.start_column * (len(drifts) + 1)
        drifts.append(hold._step_drift)
        return result

    monkeypatch.setattr(solver, 'solver', drifting)
    monkeypatch.setattr(solver, 'step_ok', lambda *args, **kwargs: next(answers))
    var.y_prev, var.dt = var.y.copy(), 1.0
    solver.one_step(var, atm, para)
    assert len(drifts) == 3
    np.testing.assert_allclose(hold.drift, 3e-7 * hold.start_column, rtol=1e-12)
    hold._step_drift = -1.4e-6 * hold.start_column * [0.0, 1.0]
    with pytest.raises(
        RuntimeError, match=r'changed the columns of H and O by 3\.0e-07 and 1\.1e'
    ):
        hold.accept()
    hold.drift, hold._step_drift = np.zeros(2), np.array([np.nan, 0.0])
    with pytest.raises(RuntimeError, match='limit 1e-06'):
        hold.accept()


@pytest.mark.parametrize('factor, level', [(0.8, 'WARNING'), (0.95, 'INFO'), (1.2, 'WARNING')])
def test_a_large_change_of_the_deep_water_gives_a_warning(tmp_path, caplog, factor, level):
    """The report compares the water below the cloud with its start, not that in the cloud."""
    _, solver, var, atm, _, _ = _start(tmp_path)
    low = slice(0, solver.water_hold.below[0] + 1)
    moved = (1.0 - factor) * var.y[low, H2O]
    var.y[low, H2O] -= moved
    var.y[low, CO] += moved
    var.y[solver.water_hold.clouds[0], H2O] *= 0.5
    caplog.set_level('INFO', logger='fwl')
    assert solver.water_hold.report(var, atm) == pytest.approx(factor - 1.0, rel=1e-9)
    last = caplog.records[-1]
    assert last.levelname == level
    assert f'changed by {factor - 1.0:+.1%}' in last.message


def test_the_report_counts_the_molecules_below_the_cloud(tmp_path):
    """Water that leaves the lowest, densest layer counts more than the mean over the layers."""
    _, solver, var, atm, _, _ = _start(tmp_path)
    low = slice(0, solver.water_hold.below[0] + 1)
    column = layer_heights(atm)[low] * var.y[low, H2O]  # [cm-2]
    moved = 0.5 * var.y[0, H2O]
    var.y[0, H2O] -= moved
    var.y[0, CO] += moved
    lost = -0.5 * column[0] / column.sum()
    assert abs(lost) > 1.5 * 0.5 / column.size
    assert solver.water_hold.report(var, atm) == pytest.approx(lost, rel=1e-9)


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
            'no free layer below',
        ),
        ([(P_LAYERS[5], 1e3), (P_LAYERS[7], 1e3)], X_DEEP, 'no free layer below'),
        ([CLOUD], 0.95, 'more than 90% of water'),
    ],
    ids=[
        'below-the-column',
        'between-two-layers',
        'two-clouds-that-touch',
        'two-clouds-that-overlap',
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


@pytest.mark.parametrize('base', [2 * P_BOTTOM, 1.01 * P_LAYERS[0]])
def test_a_cloud_in_the_lowest_layer_is_not_held(tmp_path, caplog, base):
    """No layer lies below it to take the rain: a warning, and the other clouds are held."""
    ground, high = (base, 0.99 * P_LAYERS[3]), (1.01 * P_LAYERS[9], 0.99 * P_LAYERS[11])
    assert _start(tmp_path, hold_water_clouds=[ground])[1].water_hold is None
    assert 'reaches the lowest layer: its water is not held' in caplog.text
    solver = _start(tmp_path, hold_water_clouds=[ground, high])[1]
    assert [list(held) for held in solver.water_hold.clouds] == [[9, 10, 11]]


def test_a_network_without_water_is_refused(tmp_path, monkeypatch):
    """The rule needs H2O among the species."""
    _, solver, var, atm, _, _ = _start(tmp_path)
    held = solver.water_hold
    monkeypatch.setattr(op, 'species', ['steam' if sp == 'H2O' else sp for sp in spec_list])
    with pytest.raises(ValueError, match='needs H2O in the network'):
        solver.hold_water(var, atm)
    assert solver.water_hold is held


CONDENSING = {'use_condense': True, 'condense_sp': ['H2O']}


@pytest.mark.parametrize(
    'settings, match',
    [
        ({'hold_water_clouds': 'auto'}, 'must be a list of pairs'),
        ({'hold_water_clouds': CLOUD}, 'needs the pressures'),
        ({'hold_water_clouds': [CLOUD[::-1]]}, 'with base >= trap'),
        ({'use_vz': True, 'const_vz': 1.0}, 'vertical wind'),
        ({'use_vz': True, 'vz_prof': 'file'}, 'vertical wind'),
        ({'use_vm_mol': True}, 'use_vm_mol'),
        ({'agni_call_frq': 5}, 'climate update'),
        (CONDENSING, 'H2O in condense_sp'),
        (CONDENSING | {'condense_sp': ['S8'], 'fix_species': ['S8']}, 'fix_species'),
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
        {'hold_water_clouds': [], 'use_vm_mol': True, 'agni_call_frq': 5} | CONDENSING,
        {'use_vz': True, 'vz_prof': 'const', 'const_vz': 0},
        {'use_vz': False, 'const_vz': 5.0},
        {'use_condense': False, 'condense_sp': ['H2O'], 'fix_species': ['H2O']},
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
