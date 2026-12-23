"""One real step of the Rosenbrock solver for each transport option a run can select.

The state is the default HD 189733 b atmosphere on 10 layers, started at the equilibrium
composition from the FastChem executable.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.constants import c, h

from vulcan import Config, build_atm, op, store
from vulcan.build_atm import compo, compo_row
from vulcan.chem_funs import spec_list

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

NZ = 10
H2O, CO, HE = (spec_list.index(sp) for sp in ('H2O', 'CO', 'He'))
N_ATOMS = {
    el: np.array([compo[compo_row.index(sp)][el] for sp in spec_list], dtype=float)
    for el in ('H', 'O', 'C', 'He')
}
# Each set of options selects its own form of the transport equation and its Jacobian
each_transport_form = pytest.mark.parametrize(
    'transport',
    [{}, {'use_moldiff': False}, {'use_settling': True}],
    ids=['molecular-diffusion', 'eddy-diffusion-only', 'settling'],
)


@pytest.fixture(autouse=True)
def _without_upwind_scheme(monkeypatch):
    """Take away the upwind scheme, which the coverage count leaves out: no step may need it."""
    for name in ('diffdf_settling_vm', 'lhs_jac_tot_vm', 'lhs_jac_settling_vm'):
        monkeypatch.delattr(op.ODESolver, name)


def _start(tmp_path, **settings):
    """Solver and initial state of `run_vulcan` for the default config with `settings`."""
    cfg = Config()
    cfg.nz = NZ
    cfg.output_dir = str(tmp_path / 'out') + '/'
    cfg.plot_dir = str(tmp_path / 'out' / 'plot') + '/'
    cfg.plot_TP = False
    cfg.use_photo = False
    for key, value in settings.items():
        assert hasattr(cfg, key), key
        setattr(cfg, key, value)
    var, atm, para = store.Variables(cfg), store.AtmData(cfg), store.Parameters(cfg)
    make_atm = build_atm.Atm(cfg)
    output = op.Output(cfg)
    atm = make_atm.load_TPK(make_atm.f_pico(atm))
    make_atm.mol_diff(atm)
    rate = op.ReadRate(cfg)
    var = rate.rev_rate(rate.read_rate(var, atm), atm)
    ini = build_atm.InitialAbun(cfg)
    var = ini.ele_sum(ini.ini_y(var, atm))
    atm = make_atm.f_mu_dz(var, atm, output)
    solver = op.Ros2(cfg)
    if cfg.use_photo:
        rate.make_bins_read_cross(var, atm)
        make_atm.read_sflux(var, atm)
        solver.compute_tau(var, atm)
        solver.compute_flux(var, atm)
        solver.compute_J(var, atm)
    solver.naming_solver(para)
    var = op.Integration(solver, output, cfg).backup(var)
    return solver, var, atm, para


def _step(run, dt):
    """Take one step of `dt` [s] and return the change of the densities [cm-3]."""
    solver, var, atm, para = run
    before = var.y.copy()
    var.dt = dt
    solver.one_step(var, atm, para)
    assert var.dt == dt  # accepted at the first try
    assert np.all(var.y >= 0)
    np.testing.assert_allclose(var.ymix.sum(axis=1), 1.0, rtol=1e-12)
    return var.y - before


def _cell_heights(atm):
    """Heights [cm] of the cells of the solver."""
    return np.r_[atm.dzi[0], 0.5 * (atm.dzi[1:] + atm.dzi[:-1]), atm.dzi[-1]]


def _column(density, atm):
    """Integral of `density` [cm-3] over height [cm-2]."""
    return _cell_heights(atm) @ density


def _mean_height(var, atm):
    """Centre of mass [cm] of each species."""
    return _column(atm.zmco[:, None] * var.y, atm) / _column(var.y, atm)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'settings, dt',
    [
        ({}, 1.0),
        ({'use_moldiff': False}, 1.0),
        ({'use_settling': True}, 1.0),
        ({'const_vz': 100.0}, 1.0),
        ({'use_photo': True}, 1e-6),
    ],
    ids=['molecular-diffusion', 'eddy-diffusion-only', 'settling', 'wind', 'photolysis'],
)
def test_one_step_conserves_the_atoms_of_a_closed_column(tmp_path, settings, dt):
    """Chemistry and transport move atoms between species and layers and keep their number."""
    run = _start(tmp_path, **settings)
    _, var, atm, _ = run
    if 'use_settling' in settings:
        atm.vs[:, H2O] = -np.linspace(100.0, 500.0, NZ - 1)  # [cm s-1]
    start = var.y.copy()
    change = _step(run, dt)
    for element in ('H', 'O', 'C'):
        n_atoms = N_ATOMS[element]
        total = _column(start @ n_atoms, atm)
        moved = _column(np.abs(change) @ n_atoms, atm)
        assert moved > 1e-12 * total, element  # far above the round-off allowed below
        assert abs(_column(change @ n_atoms, atm)) < 5e-15 * total, element


@pytest.mark.physics_invariant
@each_transport_form
def test_a_bottom_flux_adds_its_molecules_to_the_column(tmp_path, transport):
    """With an H2O flux of 1e15 cm-2 s-1 the column gains flux x time atoms of O and twice H."""
    run = _start(tmp_path, use_botflux=True, **transport)
    _, _, atm, _ = run
    atm.bot_flux[H2O] = 1e15
    change = _step(run, 1.0)
    assert _column(change @ N_ATOMS['O'], atm) == pytest.approx(1e15, rel=1e-3)
    assert _column(change @ N_ATOMS['H'], atm) == pytest.approx(2e15, rel=0.05)
    assert abs(_column(change @ N_ATOMS['C'], atm)) < 1e12


@pytest.mark.physics_invariant
@each_transport_form
def test_deposition_and_escape_remove_their_molecules(tmp_path, transport):
    """CO that sticks to the surface and He that escapes leave the lowest and the highest layer.

    Against a step without both, the lowest layer loses v y[0] dt of CO and the highest layer
    the escape flux x dt of He. In 1 s the escape is 2000 times the round-off of the He column.
    """
    change = {}
    for name in ('closed', 'open'):
        run = _start(tmp_path / name, use_botflux=True, use_topflux=True, **transport)
        _, var, atm, _ = run
        if name == 'open':
            atm.bot_vdep[CO] = 0.5  # [cm s-1]
            atm.top_flux[HE] = -1e15  # [cm-2 s-1]
        deposited = 0.5 * var.y[0, CO]
        change[name] = _step(run, 1.0)
    loss = _cell_heights(atm)[:, None] * (change['open'] - change['closed'])
    np.testing.assert_allclose(loss[:, CO], -deposited * np.eye(NZ)[0], atol=2e-3 * deposited)
    np.testing.assert_allclose(loss[:, HE], -1e15 * np.eye(NZ)[-1], atol=1e12)


@pytest.mark.physics_invariant
def test_settling_moves_the_falling_species_down(tmp_path):
    """H2O that falls at v = 500 cm s-1 lowers its centre of mass, and only its own.

    Each interface j carries v y[j + 1] molecules one layer down, so the centre of mass falls by
    v dt sum(y[j + 1] dz[j]) / N in a column of N molecules.
    """
    height = []
    for name, settling in (('still', False), ('falling', True)):
        run = _start(tmp_path / name, use_settling=settling)
        _, var, atm, _ = run
        if settling:
            atm.vs[:, H2O] = -500.0
            expected = -500.0 * (atm.dzi @ var.y[1:, H2O]) / _column(var.y[:, H2O], atm)
        _step(run, 1.0)
        height.append(_mean_height(var, atm))
    shift = height[1] - height[0]
    assert shift[H2O] == pytest.approx(expected, rel=1e-3)
    assert abs(shift[CO]) < 1e-2 * abs(shift[H2O])


@pytest.mark.physics_invariant
@pytest.mark.parametrize('wind', [500.0, -500.0], ids=['up', 'down'])
@each_transport_form
def test_wind_carries_every_species_along(tmp_path, transport, wind):
    """A wind v [cm s-1] moves each centre of mass by v dt sum(y dz) / N, with y upwind."""
    height = []
    for name, speed in (('still', 0.0), ('windy', wind)):
        run = _start(tmp_path / name, const_vz=speed, **transport)
        _, var, atm, _ = run
        below, above = (
            wind * (atm.dzi @ y) / _column(var.y, atm) for y in (var.y[:-1], var.y[1:])
        )
        expected, wrong_side = (below, above) if wind > 0 else (above, below)
        _step(run, 1.0)
        height.append(_mean_height(var, atm))
    shift = height[1] - height[0]
    for species in (H2O, CO, HE):
        assert shift[species] == pytest.approx(expected[species], rel=2e-3)
        assert abs(wrong_side[species] / expected[species] - 1) > 0.1


@pytest.mark.physics_invariant
@pytest.mark.parametrize('use_settling', [False, True])
def test_molecular_diffusion_removes_the_heavy_gas_from_the_top(tmp_path, use_settling):
    """Above the homopause CO sinks through the lighter gas; in the well-mixed layers nothing changes.

    `use_settling` with no falling species selects the settling form and must change nothing.
    """
    mixing_ratio = {}
    for option in (False, True):
        run = _start(tmp_path / str(option), use_moldiff=option, use_settling=use_settling)
        _step(run, 1.0)
        mixing_ratio[option] = run[1].ymix[:, CO]
    assert mixing_ratio[True][-1] < 0.1 * mixing_ratio[False][-1]
    np.testing.assert_allclose(mixing_ratio[True][:6], mixing_ratio[False][:6], rtol=1e-9)


@pytest.mark.physics_invariant
def test_photolysis_splits_water_at_the_rate_j(tmp_path):
    """In the light H2O loses J n dt more molecules than in the dark; most of them become OH.

    For every branch, J is the trapezoid integral of the actinic flux times the cross section,
    on each of the two wavelength grids. The light shines during a fifth of the time, so each
    photolysis reaction has the rate coefficient J / 5.
    """
    dt = 1e-6  # [s]
    dark = _step(_start(tmp_path / 'dark', use_photo=False), dt)
    run = _start(tmp_path / 'light', use_photo=True, f_diurnal=0.2)
    light = _step(run, dt)
    var = run[1]
    grids = slice(var.sflux_din12_indx), slice(var.sflux_din12_indx, None)
    for branch, cross in var.cross_J.items():
        absorbed = var.aflux * cross
        j = sum(np.trapezoid(absorbed[:, grid], var.bins[grid]) for grid in grids)
        np.testing.assert_allclose(var.J_sp[branch], j, rtol=1e-9, err_msg=str(branch))
        k = var.k[var.pho_rate_index[branch]]
        np.testing.assert_allclose(k, 0.2 * j, rtol=1e-9, err_msg=str(branch))
    layer = NZ // 2
    j_water = var.J_sp['H2O', 0][layer]  # branch 0: all branches
    photolysed = 0.2 * j_water * var.y[layer, H2O] * dt
    assert photolysed > 0
    difference = light[layer] - dark[layer]
    assert difference[H2O] == pytest.approx(-photolysed, rel=1e-2)
    assert difference[spec_list.index('OH')] == pytest.approx(photolysed, rel=1e-2)


@pytest.mark.physics_invariant
def test_the_top_layer_receives_the_photon_flux_of_the_star(tmp_path):
    """Where nothing is above the gas and it scatters little, the actinic flux is F lambda / (h c).

    That holds from 40 to 180 nm, where the gas absorbs far more than it scatters.
    """
    var = _start(tmp_path, use_photo=True)[1]
    band = (var.bins > 40.0) & (var.bins < 180.0) & (var.sflux_top > 0)
    assert band.sum() > 1000
    assert np.all(var.tau[-2, band] < 1e-5)
    photons = var.sflux_top * var.bins / (h * c * 1e16)  # h c from [J m] to [erg nm]
    np.testing.assert_allclose(var.aflux[-1, band], photons[band], rtol=2e-3)


def test_a_fixed_bottom_mixing_ratio_holds_after_the_step(tmp_path):
    """The lowest layer takes the prescribed H2O; the layers above keep the step of the solver."""
    free = _start(tmp_path / 'free')
    x_fixed = 1.001 * free[1].ymix[0, H2O]
    free_change = _step(free, 1e-2)
    run = _start(tmp_path / 'fixed', use_fix_sp_bot={'H2O': x_fixed})
    _, var, atm, _ = run
    change = _step(run, 1e-2)
    assert var.y[0, H2O] == pytest.approx(x_fixed * atm.n_0[0], rel=1e-12)
    np.testing.assert_allclose(change[1:, H2O], free_change[1:, H2O], rtol=1e-6)
    assert np.all(change[1:, H2O] != 0)
