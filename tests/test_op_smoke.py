"""One real step of the Rosenbrock solver for each transport option a run can select.

The state is the default HD 189733 b atmosphere on 10 layers, started at the equilibrium
composition from the FastChem executable.
"""

from __future__ import annotations

import numpy as np
import pytest

from vulcan import Config, build_atm, op, store
from vulcan.build_atm import compo, compo_row
from vulcan.chem_funs import spec_list

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

NZ = 10
H2O, CO = spec_list.index('H2O'), spec_list.index('CO')
N_ATOMS = {
    el: np.array([compo[compo_row.index(sp)][el] for sp in spec_list], dtype=float)
    for el in ('H', 'O', 'C', 'He')
}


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


def _column(density, atm):
    """Integral of `density` [cm-3] over height [cm-2], with the cell heights of the solver."""
    dz = np.r_[atm.dzi[0], 0.5 * (atm.dzi[1:] + atm.dzi[:-1]), atm.dzi[-1]]
    return dz @ density


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'settings, dt',
    [
        ({}, 1.0),
        ({'use_moldiff': False}, 1.0),
        ({'use_settling': True}, 1.0),
        ({'use_photo': True}, 1e-6),
    ],
    ids=['molecular-diffusion', 'eddy-diffusion-only', 'settling', 'photolysis'],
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
def test_a_bottom_flux_adds_its_molecules_to_the_column(tmp_path):
    """With an H2O flux of 1e15 cm-2 s-1 the column gains flux x time atoms of O and twice H."""
    run = _start(tmp_path, use_botflux=True)
    _, _, atm, _ = run
    atm.bot_flux[H2O] = 1e15
    change = _step(run, 1.0)
    assert _column(change @ N_ATOMS['O'], atm) == pytest.approx(1e15, rel=1e-3)
    assert _column(change @ N_ATOMS['H'], atm) == pytest.approx(2e15, rel=0.05)
    assert abs(_column(change @ N_ATOMS['C'], atm)) < 1e12


@pytest.mark.physics_invariant
@pytest.mark.parametrize('use_moldiff', [True, False])
def test_deposition_and_escape_remove_their_molecules(tmp_path, use_moldiff):
    """CO that sticks to the surface at 1 cm s-1 and He that escapes leave the column.

    The column loses v y[0] dt of C at the bottom and the escape flux x dt of He at the top. In
    1 s the escape of He is 2000 times the round-off of its column.
    """
    run = _start(tmp_path, use_botflux=True, use_topflux=True, use_moldiff=use_moldiff)
    _, var, atm, _ = run
    atm.bot_vdep[CO] = 1.0
    atm.top_flux[spec_list.index('He')] = -1e15
    deposited = var.y[0, CO]
    change = _step(run, 1.0)
    assert _column(change @ N_ATOMS['C'], atm) == pytest.approx(-deposited, rel=1e-3)
    assert _column(change @ N_ATOMS['He'], atm) == pytest.approx(-1e15, rel=1e-3)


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
        expected = -500.0 * (atm.dzi @ var.y[1:]) / _column(var.y, atm)
        _step(run, 1.0)
        height.append(_column(atm.zmco[:, None] * var.y, atm) / _column(var.y, atm))
    shift = height[1] - height[0]
    assert shift[H2O] == pytest.approx(expected[H2O], rel=1e-3)
    assert abs(shift[CO]) < 1e-2 * abs(shift[H2O])


@pytest.mark.physics_invariant
def test_molecular_diffusion_removes_the_heavy_gas_from_the_top(tmp_path):
    """Above the homopause CO sinks through the lighter gas; in the well-mixed layers nothing changes."""
    mixing_ratio = {}
    for option in (False, True):
        run = _start(tmp_path / str(option), use_moldiff=option)
        _step(run, 1.0)
        mixing_ratio[option] = run[1].ymix[:, CO]
    assert mixing_ratio[True][-1] < 0.1 * mixing_ratio[False][-1]
    np.testing.assert_allclose(mixing_ratio[True][:6], mixing_ratio[False][:6], rtol=1e-9)


@pytest.mark.physics_invariant
def test_photolysis_splits_water_at_the_rate_j(tmp_path):
    """In the light H2O loses J n dt more molecules than in the dark; most of them become OH.

    For every species, J is the trapezoid integral of the actinic flux times the cross section,
    on each of the two wavelength grids. The light shines during half of the time.
    """
    change, dt = {}, 1e-6
    for light in (False, True):
        run = _start(tmp_path / str(light), use_photo=light, f_diurnal=0.5)
        change[light] = _step(run, dt)
    _, var, _, _ = run
    grids = slice(var.sflux_din12_indx), slice(var.sflux_din12_indx, None)
    for branch, cross in var.cross_J.items():
        absorbed = var.aflux * cross
        j = sum(np.trapezoid(absorbed[:, grid], var.bins[grid]) for grid in grids)
        np.testing.assert_allclose(var.J_sp[branch], j, rtol=1e-9, err_msg=str(branch))
    layer = NZ // 2
    j_water = var.J_sp['H2O', 0][layer]  # branch 0: all branches
    photolysed = 0.5 * j_water * var.y[layer, H2O] * dt
    assert photolysed > 0
    difference = change[True][layer] - change[False][layer]
    assert difference[H2O] == pytest.approx(-photolysed, rel=1e-2)
    assert difference[spec_list.index('OH')] == pytest.approx(photolysed, rel=1e-2)


def test_a_fixed_bottom_mixing_ratio_holds_after_the_step(tmp_path):
    """The lowest layer takes the prescribed H2O; the layer above keeps the step of the solver."""
    x_start = _start(tmp_path / 'free')[1].ymix[0, H2O]
    run = _start(tmp_path / 'fixed', use_fix_sp_bot={'H2O': 1.001 * x_start})
    _, var, atm, _ = run
    change = _step(run, 1e-2)
    assert var.y[0, H2O] == pytest.approx(1.001 * x_start * atm.n_0[0], rel=1e-12)
    assert abs(change[1, H2O]) < 1e-6 * var.y[1, H2O]
