"""Unit tests for vulcan.op: numerics of transport, time stepping, rates and bookkeeping.

These tests build a small (nz = 10) model state through the same set-up sequence as
`run_vulcan`, for the default CHO network, without running the integration.
"""

from __future__ import annotations

import copy
import logging
import os
import pickle
import re
from functools import partial

import numpy as np
import pytest
import scipy.linalg

from vulcan import Config, build_atm, linear_solve, op, store
from vulcan.chem_funs import ni, nr, spec_list
from vulcan.climate import ClimateUpdate
from vulcan.paths import CROSS_DIR
from vulcan.phy_const import Navo, kb

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

NZ = 10
R_ROS2 = 1.0 + 1.0 / np.sqrt(2.0)  # gamma^-1 of the 2nd-order Rosenbrock scheme


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture(scope='module')
def base_state(tmp_path_factory):
    """Initial state of the default HD 189733b model on a 10-layer grid (no integration)."""
    tmp = tmp_path_factory.mktemp('vulcan_op')
    cfg = Config()
    cfg.nz = NZ
    cfg.ini_mix = 'const_mix'  # avoids the FastChem executable
    cfg.output_dir = str(tmp / 'out') + '/'
    cfg.plot_dir = str(tmp / 'out' / 'plot') + '/'
    cfg.plot_TP = False
    cfg.use_photo = False
    cfg.save_type = ['pickle', 'plain']

    var, atm, para = store.Variables(cfg), store.AtmData(cfg), store.Parameters(cfg)
    make_atm = build_atm.Atm(cfg)
    output = op.Output(cfg)
    atm = make_atm.f_pico(atm)
    atm = make_atm.load_TPK(atm)
    make_atm.mol_diff(atm)
    rate = op.ReadRate(cfg)
    var = rate.read_rate(var, atm)
    var = rate.rev_rate(var, atm)
    var = rate.remove_rate(var)
    ini = build_atm.InitialAbun(cfg)
    var = ini.ini_y(var, atm)
    var = ini.ele_sum(var)
    atm = make_atm.f_mu_dz(var, atm, output)
    make_atm.BC_flux(atm)
    return cfg, var, atm, para


@pytest.fixture
def state(base_state):
    """Independent copy of the base state that a test may mutate."""
    return copy.deepcopy(base_state)


@pytest.fixture
def mixed_state(state):
    """State with an asymmetric, layer-dependent composition and chemistry switched off.

    Chemistry is switched off (all k = 0) so that the right-hand side and the Jacobian
    contain transport only.
    """
    cfg, var, atm, para = state
    rng = np.random.default_rng(0)
    y = rng.uniform(0.01, 1.0, (NZ, ni)) * atm.n_0[:, None] / ni
    var.y = y
    var.ymix = y / y.sum(axis=1, keepdims=True)
    var.y_prev = y.copy()
    var.dt = 1.0e3
    var.k = {i: np.zeros(NZ) for i in range(1, nr + 1)}
    return cfg, var, atm, para


def _column_weights(atm):
    """Control-volume widths implied by the flux-form discretisation of the transport.

    Interior layers use the mean distance to the two neighbouring layer centres. Boundary
    layers use the only adjacent distance. With these weights a conservative flux-form
    operator telescopes, so sum_j w_j * (dn_j/dt) = 0 for zero-flux boundaries.
    """
    return np.r_[atm.dzi[0], 0.5 * (atm.dzi[:-1] + atm.dzi[1:]), atm.dzi[-1]]


def _relative_column_change(w, tendency):
    """|sum_j w_j dn_j/dt| relative to the gross weighted tendency, per species."""
    gross = np.sum(np.abs(w[:, None] * tendency), axis=0)
    return np.abs(w @ tendency) / np.where(gross > 0, gross, 1.0)


# ---------------------------------------------------------------------------
# safe_rm
# ---------------------------------------------------------------------------


def test_safe_rm_removes_file_and_tree(tmp_path):
    """safe_rm deletes a plain file and a whole directory tree, reporting success."""
    f = tmp_path / 'a.txt'
    f.write_text('x')
    d = tmp_path / 'tree'
    (d / 'sub').mkdir(parents=True)
    (d / 'sub' / 'b.txt').write_text('y')

    assert op.safe_rm(str(f)) is True
    assert not f.exists()
    assert op.safe_rm(str(d)) is True
    assert not d.exists()


def test_safe_rm_missing_and_empty_paths_are_not_removed(tmp_path):
    """A missing path and an empty path are reported as not removed (falsy)."""
    assert op.safe_rm(str(tmp_path / 'does_not_exist')) is False
    # documented as returning bool, currently returns None for ''
    assert not op.safe_rm('')


def test_safe_rm_refuses_git_repository(tmp_path, caplog):
    """A directory containing a .git folder is never deleted."""
    repo = tmp_path / 'repo'
    (repo / '.git').mkdir(parents=True)
    with caplog.at_level(logging.WARNING):
        assert op.safe_rm(str(repo)) is False
    assert (repo / '.git').is_dir()
    assert 'Git repository' in caplog.text


def test_safe_rm_refuses_current_directory(tmp_path, monkeypatch):
    """The current working directory is never deleted."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'keep.txt').write_text('x')
    assert op.safe_rm(str(tmp_path)) is False
    assert (tmp_path / 'keep.txt').is_file()


# ---------------------------------------------------------------------------
# Tridiagonal solver
# ---------------------------------------------------------------------------


@pytest.mark.parametrize('nf', [2, 7])
def test_thomas_vec_matches_dense_solve(nf):
    """The Thomas algorithm solves a tridiagonal system with several right-hand sides.

    Reference: numpy.linalg.solve on the assembled dense matrix. a[0] and c[-1] lie
    outside the matrix and are set to NaN to show that they are ignored.
    """
    rng = np.random.default_rng(1)
    a = rng.uniform(-1, 1, nf)
    c = rng.uniform(-1, 1, nf)
    b = 3.0 + rng.uniform(0, 1, nf)  # diagonally dominant, well conditioned
    a[0], c[-1] = np.nan, np.nan
    d = rng.uniform(-5, 5, (nf, 3))

    dense = np.diag(b) + np.diag(a[1:], -1) + np.diag(c[:-1], 1)
    expected = np.linalg.solve(dense, d)

    x = op.ODESolver.thomas_vec(a, b, c, d)
    # well-conditioned algebra: machine-precision tolerance
    np.testing.assert_allclose(x, expected, rtol=1e-12, atol=1e-12)


# ---------------------------------------------------------------------------
# Transport operators
# ---------------------------------------------------------------------------


def test_eddy_diffusion_vanishes_for_well_mixed_column(mixed_state):
    """Eddy diffusion acts on mixing-ratio gradients, so a well-mixed column is steady.

    A column with height-independent mixing ratios but a number density falling with
    height must give zero tendency; diffusing number density instead would not.
    """
    cfg, var, atm, para = mixed_state
    solver = op.Ros2(cfg)
    x = np.linspace(1.0, 3.0, ni)
    x /= x.sum()
    y_mixed = np.outer(atm.n_0, x)

    scale = np.abs(solver.diffdf_no_mol(var.y, atm)).max()
    tendency = solver.diffdf_no_mol(y_mixed, atm)
    # round-off of O(10) terms of size `scale`
    np.testing.assert_allclose(tendency, 0.0, atol=1e-13 * scale)


@pytest.mark.parametrize('with_advection', [False, True])
def test_eddy_diffusion_conserves_column(mixed_state, with_advection):
    """With zero-flux boundaries, eddy diffusion and advection conserve each species' column."""
    cfg, var, atm, para = mixed_state
    if with_advection:
        atm.vz = np.linspace(-5.0, 5.0, NZ - 1)  # cm/s, both signs to exercise upwinding
    solver = op.Ros2(cfg)
    tendency = solver.diffdf_no_mol(var.y, atm)
    # telescoping sum: machine precision
    assert _relative_column_change(_column_weights(atm), tendency).max() < 1e-13


@pytest.mark.parametrize('settling', [False, True])
def test_molecular_diffusion_conserves_column_uniform_gravity(mixed_state, settling):
    """Molecular diffusion (and settling) conserve each species' column when g is uniform."""
    cfg, var, atm, para = mixed_state
    atm.g[:] = atm.g.mean()
    solver = op.Ros2(cfg)
    if settling:
        cfg.use_settling = True
        atm.vs = np.zeros((NZ - 1, ni))
        atm.vs[:, spec_list.index('H2O')] = -np.linspace(1.0, 50.0, NZ - 1)
        tendency = solver.diffdf_settling(var.y, atm)
    else:
        tendency = solver.diffdf(var.y, atm)
    assert _relative_column_change(_column_weights(atm), tendency).max() < 1e-13


def test_settling_moves_species_downward(mixed_state):
    """Downward settling (vs < 0) removes a species from the top layer and adds it at the bottom.

    Only the settling species may change relative to the no-settling operator.
    """
    cfg, var, atm, para = mixed_state
    solver = op.Ros2(cfg)
    isp = spec_list.index('H2O')
    atm.vs = np.zeros((NZ - 1, ni))
    atm.vs[:, isp] = -10.0  # cm/s, downward

    no_settling = solver.diffdf(var.y, atm)
    cfg.use_settling = True
    extra = solver.diffdf_settling(var.y, atm) - no_settling

    assert extra[-1, isp] < 0  # top layer loses
    assert extra[0, isp] > 0  # bottom layer gains
    others = np.delete(extra, isp, axis=1)
    np.testing.assert_allclose(others, 0.0, atol=1e-12 * np.abs(no_settling).max())


@pytest.mark.parametrize(
    'rhs_name, lhs_name, flags',
    [
        ('diffdf_no_mol', 'lhs_jac_no_mol', {'use_moldiff': False}),
        ('diffdf', 'lhs_jac_tot', {}),
        ('diffdf_settling', 'lhs_jac_settling', {'use_settling': True}),
    ],
)
def test_transport_jacobian_matches_rhs(mixed_state, rhs_name, lhs_name, flags):
    """The Rosenbrock matrix is consistent with the transport right-hand side.

    The transport terms are linear in y for fixed total density, f(y) = D y, and the solver
    matrix is lhs = I/(r dt) - J with J = D when chemistry is off. Hence
    (I/(r dt) - lhs) @ y must reproduce f(y) for every solver variant. Advection, settling and
    deposition velocities are non-zero so that those terms are exercised.
    """
    cfg, var, atm, para = mixed_state
    for key, val in flags.items():
        setattr(cfg, key, val)
    atm.vz = np.linspace(-5.0, 5.0, NZ - 1)
    atm.vs = np.zeros((NZ - 1, ni))
    atm.vs[:, spec_list.index('H2O')] = -np.linspace(1.0, 50.0, NZ - 1)
    cfg.use_botflux = True
    atm.bot_vdep = np.linspace(1.0, 50.0, ni)
    solver = op.Ros2(cfg)

    rhs = getattr(solver, rhs_name)(var.y, atm).flatten()
    lhs = getattr(solver, lhs_name)(var, atm)
    c0 = 1.0 / (R_ROS2 * var.dt)
    jac = c0 * np.eye(NZ * ni) - lhs

    # cancellation between terms of size max|rhs|: ~1e-12 relative is round-off
    np.testing.assert_allclose(jac @ var.y.flatten(), rhs, atol=1e-10 * np.abs(rhs).max())


# ---------------------------------------------------------------------------
# Fluxes at the ends and settling velocity, against values worked out by hand
# ---------------------------------------------------------------------------


@pytest.mark.physics_invariant
def test_fluxes_of_the_boundary_files_enter_the_end_layers(state, tmp_path):
    """The files give cm-2 s-1, positive into the atmosphere, and cm s-1 for the deposition.

    A flux of 3e9 cm-2 s-1 into a layer that is 1e6 cm high adds 3e3 cm-3 s-1; a deposition of
    0.5 cm s-1 at 2e3 cm-3 takes 1e-3 cm-3 s-1.
    """
    cfg, _, atm, _ = state
    cfg.use_botflux = cfg.use_topflux = True
    cfg.bot_BC_flux_file = str(tmp_path / 'bottom.txt')
    cfg.top_BC_flux_file = str(tmp_path / 'top.txt')
    (tmp_path / 'bottom.txt').write_text('# species flux v_dep\nH2O 3.0e9 0.\nCO 0. 0.5\n')
    (tmp_path / 'top.txt').write_text('# species flux\nO 4.0e9\nH -5.0e9\n')
    build_atm.Atm(cfg).BC_flux(atm)
    atm.dzi[:] = 1e6
    atm.Kzz[:] = atm.vz[:] = 0
    y = np.full((NZ, ni), 2e3)
    tendency = op.Ros2(cfg).diffdf_no_mol(y, atm)
    expected = np.zeros((NZ, ni))
    for layer, sp, value in (
        (0, 'H2O', 3e3),
        (0, 'CO', -1e-3),
        (-1, 'O', 4e3),
        (-1, 'H', -5e3),
    ):
        expected[layer, spec_list.index(sp)] = value
    np.testing.assert_allclose(tendency, expected, rtol=1e-12)
    assert np.count_nonzero(atm.bot_vdep) == 1  # only CO sticks to the surface


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_a_particle_falls_at_the_stokes_velocity(state):
    """A water drop of 10 um radius falls at 2 rho g r^2 / (9 mu) = 2.5 cm s-1 in hydrogen at 300 K.

    Reference: the law of Stokes with rho = 1 g cm-3, g = 1000 cm s-2 and the viscosity of H2 at
    300 K and 1 bar, 8.938e-5 g cm-1 s-1 (Lemmon et al., Thermophysical Properties of Fluid
    Systems, NIST Chemistry WebBook, https://doi.org/10.18434/T4D303). The fit of Cloutman (2000),
    https://doi.org/10.2172/793685, Table 1, gives 8.901e-5, 0.4 % less; the tolerance is 1 %.
    """
    cfg, _, atm, _ = state
    cfg.non_gas_sp = ['H2O']  # stands for the condensate, which the CHO network lacks
    atm.rho_p, atm.r_p = {'H2O': 1.0}, {'H2O': 1e-3}
    atm.Tco[:], atm.vs = 300.0, np.zeros((NZ - 1, ni))
    atm.g = 1000.0 + 20.0 * (np.arange(NZ) % 2 - 0.5)  # each pair of layers has a mean of 1000
    build_atm.Atm(cfg).settling_velocity(atm)
    water = spec_list.index('H2O')
    np.testing.assert_allclose(atm.vs[:, water], -2.0 / 9.0 * 1e-6 * 1000 / 8.938e-5, rtol=0.01)
    assert not np.any(np.delete(atm.vs, water, axis=1))


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_diffusion_limited_escape_takes_the_values_of_the_top_layer(state):
    """Atomic H escapes with D n (1/H - m g / (R T)), here 3.8e10 cm-2 s-1.

    Reference: the limiting flux of Hunten (1973), Eq. 12, without its thermal diffusion term,
    https://doi.org/10.1175/1520-0469(1973)030<1481:TEOLGF>2.0.CO;2.
    D = 1e10 cm2 s-1, n = 2e8 cm-3, H = 3e7 cm, g = 1000 cm s-2 and T = 850 K give
    1/H = 3.333e-8 and m g / (R T) = 1.008 x 1000 / (8.314e7 x 850) = 1.426e-8 cm-1.
    """
    cfg, var, atm, _ = state
    cfg.diff_esc = ['H']
    hydrogen = spec_list.index('H')
    top = ((atm.Dzz, 1e10), (var.y, 2e8), (atm.Hp, 3e7), (atm.g, 1000.0), (atm.Tco, 850.0))
    for profile, value in top:
        profile[:] = 7.0 * value  # the layers below differ from the top
        profile[-1] = value
    atm.top_flux[:] = 0
    integration = op.Integration(op.Ros2(cfg), None, cfg)
    escape = integration.update_phi_esc(var, atm).top_flux
    assert escape[hydrogen] == pytest.approx(-3.814e10, rel=1e-3)
    assert not np.any(np.delete(escape, hydrogen))
    cfg.max_flux = 1e10
    limited = integration.update_phi_esc(var, atm).top_flux[hydrogen]
    assert limited == pytest.approx(-1e10, rel=1e-12)


# ---------------------------------------------------------------------------
# Molecular diffusion with height-dependent gravity
# ---------------------------------------------------------------------------

MOLDIFF_PATHS = [
    ('diffdf', 'lhs_jac_tot', {}),
    ('diffdf_settling', 'lhs_jac_settling', {'use_settling': True}),
]
JAC_PATHS = MOLDIFF_PATHS + [('diffdf', 'lhs_jac_fix_all_bot', {})]


def _molecular_only(cfg, atm, flags):
    """Keep molecular diffusion as the only transport: no eddy diffusion, wind or settling."""
    for key, val in flags.items():
        setattr(cfg, key, val)
    cfg.diff_esc = []
    atm.Kzz = np.zeros(cfg.nz - 1)
    atm.vz = np.zeros(cfg.nz - 1)
    atm.vs = np.zeros((cfg.nz - 1, ni))


def _falling_gravity(atm):
    """Make gravity fall strictly with height, so that no 2 layers share a value."""
    atm.g = atm.g * (1.0 - 0.004 * np.arange(len(atm.g)))
    assert np.all(np.diff(atm.g) < 0)
    return atm.g


def _pair_fluxes(solver, rhs_name, y, atm, w):
    """Upward flux through each interface as seen by the layer below and the layer above.

    Dzz is kept at one interface at a time, so only the 2 adjacent rows change:
    dn_below/dt = -F/w_below and dn_above/dt = +F/w_above. Returns 2 arrays (nz-1, ni).
    """
    dzz = atm.Dzz.copy()
    below, above = np.empty_like(dzz), np.empty_like(dzz)
    try:
        for pair in range(len(dzz)):
            atm.Dzz = np.zeros_like(dzz)
            atm.Dzz[pair] = dzz[pair]
            tendency = getattr(solver, rhs_name)(y, atm)
            assert not np.any(np.delete(tendency, [pair, pair + 1], axis=0))
            below[pair] = -w[pair] * tendency[pair]
            above[pair] = w[pair + 1] * tendency[pair + 1]
    finally:
        atm.Dzz = dzz
    return below, above


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_molecular_diffusion_conserves_column_variable_gravity(mixed_state, validation_plot):
    """Molecular diffusion conserves each species' column when gravity falls with height.

    Reference: the flux form, sum_j w_j dn_j/dt = 0 for zero-flux boundaries, in diffdf and
    diffdf_settling with zero settling velocity. Gravity falls by 2.3 % from layer 0 to layer
    1 and by 1.6 % from layer NZ-2 to the top. A boundary row that weighs its neighbour's
    density with its own gravity adds D m n (g_0 - g_1) / (2 N_A k_B T) at the bottom and the
    matching term at the top, 1e-4 to 1e-2 of the gross tendency of each species
    (9.8e-5 to 8.3e-3).
    """
    cfg, var, atm, para = mixed_state
    g = _falling_gravity(atm)
    assert g[0] > 1.02 * g[1] and g[-2] > 1.015 * g[-1]
    w = _column_weights(atm)
    gain = (
        atm.Dzz[0] * atm.ms * var.y[1] * (g[0] - g[1]) / atm.Ti[0]
        + atm.Dzz[-1] * atm.ms * var.y[-2] * (g[-2] - g[-1]) / atm.Ti[-1]
    ) / (2 * Navo * kb)
    relative, own_gravity = {}, {}
    for rhs_name, _, flags in MOLDIFF_PATHS:
        _molecular_only(cfg, atm, flags)
        tendency = getattr(op.Ros2(cfg), rhs_name)(var.y, atm)
        gross = np.sum(np.abs(w[:, None] * tendency), axis=0)
        assert np.all(np.isfinite(gross) & (gross > 0)), rhs_name
        relative[rhs_name] = np.abs(w @ tendency) / gross
        own_gravity[rhs_name] = gain / gross
    for rhs_name in relative:
        # round-off of the sum of O(NZ) terms
        assert relative[rhs_name].max() < 1e-13, rhs_name
        # discrimination: the gain of rows with their own gravity stands far above round-off
        assert own_gravity[rhs_name].min() > 1e-5, rhs_name

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        floor = 1e-15  # round-off level; values below it are drawn on it
        for (rhs_name, rel), (marker, size, face) in zip(
            relative.items(), [('o', 7, 'none'), ('s', 3, None)]
        ):
            ax.semilogy(
                atm.ms, np.maximum(rel, floor), marker, ms=size, mfc=face, label=rhs_name
            )
        ax.semilogy(
            atm.ms, own_gravity['diffdf'], 'x', ms=5, label='own-layer gravity at the ends'
        )
        ax.axhline(1e-13, color='0.55', ls='--', label='tolerance')
        ax.set(xlabel='Molar mass [g/mol]', ylabel='Relative change of the column')
        ax.set(ylim=(floor / 3, 1.0))
        ax.legend(loc='center right', fontsize='small')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'molecular_diffusion_column_variable_gravity')


@pytest.mark.physics_invariant
@pytest.mark.parametrize('seed', [0, 1, 2])
@pytest.mark.parametrize('rhs_name, lhs_name, flags', MOLDIFF_PATHS)
def test_molecular_flux_agrees_across_each_layer_pair(
    mixed_state, rhs_name, lhs_name, flags, seed
):
    """Both layers of every pair compute the same molecular flux through their interface.

    Checked pair by pair, so that the errors at the 2 ends of the column cannot cancel in
    the column sum. The composition is drawn at random for each seed.
    """
    cfg, var, atm, para = mixed_state
    _falling_gravity(atm)
    _molecular_only(cfg, atm, flags)
    rng = np.random.default_rng(seed)
    y = rng.uniform(0.01, 1.0, (NZ, ni)) * atm.n_0[:, None] / ni
    below, above = _pair_fluxes(op.Ros2(cfg), rhs_name, y, atm, _column_weights(atm))
    assert np.count_nonzero(below) > (NZ - 1) * ni // 2
    np.testing.assert_allclose(above, below, rtol=1e-13, atol=0)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('rhs_name, lhs_name, flags', MOLDIFF_PATHS)
def test_molecular_flux_pairs_each_density_with_its_own_gravity(
    mixed_state, rhs_name, lhs_name, flags
):
    """The gravity of a layer multiplies the density of that layer only.

    The upward flux through j+1/2 holds -D (n_j m g_j + n_{j+1} m g_{j+1}) / (2 N_A k_B T),
    so a change dg of g_j, with temperature, scale heights and densities held fixed, changes
    it by -D n_j m dg / (2 N_A k_B T), seen from both rows, and leaves every other pair as it
    is. Checked for every layer; a reversed sign of D, swapped gravities or one gravity for
    both densities fails.
    """
    cfg, var, atm, para = mixed_state
    _falling_gravity(atm)
    _molecular_only(cfg, atm, flags)
    solver, w, g = op.Ros2(cfg), _column_weights(atm), atm.g.copy()
    fluxes = _pair_fluxes(solver, rhs_name, var.y, atm, w)
    for layer in range(NZ):
        dg = 0.01 * g[layer]
        atm.g = g.copy()
        atm.g[layer] += dg
        changed = _pair_fluxes(solver, rhs_name, var.y, atm, w)
        atm.g = g
        pairs = [p for p in (layer - 1, layer) if 0 <= p < NZ - 1]
        for old, new in zip(fluxes, changed):
            others = np.delete(np.arange(NZ - 1), pairs)
            np.testing.assert_array_equal(new[others], old[others])
            for pair in pairs:
                expected = -atm.Dzz[pair] * atm.ms * var.y[layer] * dg
                expected /= 2 * Navo * kb * atm.Ti[pair]
                assert np.count_nonzero(expected) > ni // 2
                # round-off of the difference of 2 fluxes, per species
                bound = 1e-8 * np.abs(expected) + 1e-13 * np.abs(old[pair])
                assert np.all(np.abs(new[pair] - old[pair] - expected) <= bound), (layer, pair)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('rhs_name, lhs_name, flags', MOLDIFF_PATHS)
def test_molecular_flux_thermal_term_follows_eq2(mixed_state, rhs_name, lhs_name, flags):
    """The thermal diffusion part of the upward flux is -D n alpha_T / T dT/dz.

    Reference: Tsai et al. 2021, ApJ 923, 264, eq. 2. A change d_alpha of alpha_T changes the
    flux through j+1/2 by -D (n_j + n_{j+1}) / 2 * d_alpha (T_{j+1} - T_j) / (T_{j+1/2} dz),
    from both rows, at every pair; a reversed sign of alpha_T fails.
    """
    cfg, var, atm, para = mixed_state
    _molecular_only(cfg, atm, flags)
    assert np.count_nonzero(np.diff(atm.Tco)) == NZ - 1
    solver, w = op.Ros2(cfg), _column_weights(atm)
    fluxes = _pair_fluxes(solver, rhs_name, var.y, atm, w)
    d_alpha = 0.1
    atm.alpha = atm.alpha + d_alpha
    changed = _pair_fluxes(solver, rhs_name, var.y, atm, w)
    n_mid = 0.5 * (var.y[:-1] + var.y[1:])
    expected = -atm.Dzz * n_mid * d_alpha * (np.diff(atm.Tco) / (atm.Ti * atm.dzi))[:, None]
    assert np.count_nonzero(expected) > (NZ - 1) * ni // 2
    for old, new in zip(fluxes, changed):
        bound = 1e-8 * np.abs(expected) + 1e-13 * np.abs(old)
        assert np.all(np.abs(new - old - expected) <= bound)


JAC_CASES = [(*path, False) for path in JAC_PATHS] + [(*MOLDIFF_PATHS[1], True)]


@pytest.mark.physics_invariant
@pytest.mark.parametrize('rhs_name, lhs_name, flags, settling', JAC_CASES)
def test_molecular_jacobian_conserves_column_variable_gravity(
    mixed_state, rhs_name, lhs_name, flags, settling
):
    """Every column of the transport Jacobian has a zero weighted sum over layers.

    The solver's Jacobian holds the total density fixed. A change of one density then moves
    molecules between layers but creates none, and couples no species. Chemistry is off, so
    J = I/(r dt) - lhs. The solver matrix of `lhs_jac_fix_all_bot` has zero columns for the
    bottom layer; the other columns are checked.
    """
    cfg, var, atm, para = mixed_state
    _falling_gravity(atm)
    _molecular_only(cfg, atm, flags)
    w = _column_weights(atm)
    if settling:
        water = spec_list.index('H2O')
        rhs = getattr(op.Ros2(cfg), rhs_name)
        still = rhs(var.y, atm)
        atm.vs[:, water] = -np.linspace(1.0, 50.0, NZ - 1)
        tendency = rhs(var.y, atm)
        assert not np.array_equal(tendency[:, water], still[:, water])
        assert np.all(np.abs(w @ tendency) <= 1e-13 * (w @ np.abs(tendency)))
    # 1/(r dt) far below the transport entries, so that J = c0 I - lhs carries no round-off
    var.dt = 1.0e30
    lhs = getattr(op.Ros2(cfg), lhs_name)(var, atm)
    assert np.all(np.isfinite(lhs))
    jac = (np.eye(NZ * ni) / (R_ROS2 * var.dt) - lhs).reshape(NZ, ni, NZ, ni)
    species = np.arange(ni)
    off_species = jac.copy()
    off_species[:, species, :, species] = 0.0
    assert not np.any(off_species)
    first = 1 if lhs_name == 'lhs_jac_fix_all_bot' else 0
    assert not np.any(lhs.reshape(NZ, ni, NZ, ni)[:, :, :first])
    sums = np.tensordot(w, jac, axes=(0, 0))[:, first:]
    gross = np.tensordot(w, np.abs(jac), axes=(0, 0))[:, first:]
    moving = atm.Dzz[np.minimum(np.arange(first, NZ), NZ - 2)] > 0
    assert np.all(np.isfinite(gross))
    assert np.all(np.einsum('lii->li', gross.transpose(1, 0, 2))[moving] > 0)
    assert np.all(np.abs(sums) <= 1e-13 * gross)


@pytest.mark.parametrize('rhs_name, lhs_name, flags, settling', JAC_CASES)
def test_jacobian_entries_match_rhs_coefficients(
    mixed_state, rhs_name, lhs_name, flags, settling
):
    """The Jacobian entries of every free layer equal the tendency coefficients.

    The Jacobian holds the total density ysum fixed. Moving e from the most abundant other
    species k to species i in one layer keeps ysum, and at fixed ysum transport does not
    couple species, so the tendency of species i changes by its Jacobian column times e.
    The settling case adds an H2O settling velocity that differs at every interface.
    """
    cfg, var, atm, para = mixed_state
    _falling_gravity(atm)
    _molecular_only(cfg, atm, flags)
    if settling:
        atm.vs[:, spec_list.index('H2O')] = -np.linspace(1.0, 50.0, NZ - 1)
    # 1/(r dt) far below the transport entries, so that J = c0 I - lhs carries no round-off
    var.dt = 1.0e30
    solver = op.Ros2(cfg)
    rhs = getattr(solver, rhs_name)
    lhs = getattr(solver, lhs_name)(var, atm)
    jac = (np.eye(NZ * ni) / (R_ROS2 * var.dt) - lhs).reshape(NZ, ni, NZ, ni)
    base = rhs(var.y, atm)
    first = 1 if lhs_name == 'lhs_jac_fix_all_bot' else 0
    for layer in range(first, NZ):
        for i in range(ni):
            donor = max((k for k in range(ni) if k != i), key=lambda k: var.y[layer, k])
            e = 0.5 * min(var.y[layer, i], var.y[layer, donor])
            y = var.y.copy()
            y[layer, i] += e
            y[layer, donor] -= e
            assert y.min() > 0
            assert np.sum(y[layer]) == pytest.approx(np.sum(var.y[layer]), rel=1e-13)
            diff = (rhs(y, atm)[:, i] - base[:, i]) / e
            # linear at fixed ysum: the difference is exact up to round-off of base
            atol = 1e-12 * np.abs(base[:, i]).max() / e
            np.testing.assert_allclose(jac[:, i, layer, i], diff, rtol=1e-9, atol=atol)


@pytest.mark.physics_invariant
def test_direct_transport_jacobian_matches_ros2(mixed_state, monkeypatch):
    """Compare J with the Ros2 matrix at fixed total density and zero chemical rates.

    Supply the layer count that jac_tot omits in the call to symjac. This isolates
    the transport coefficients and leaves the solver call path unchanged.
    """
    cfg, var, atm, _ = mixed_state
    _falling_gravity(atm)
    _molecular_only(cfg, atm, {})
    solver = op.Ros2(cfg)
    monkeypatch.setattr(op, 'achemjac', partial(op.achemjac, nz=cfg.nz))
    var.dt = 1e30
    expected = np.eye(NZ * ni) / (R_ROS2 * var.dt) - solver.lhs_jac_tot(var, atm)
    np.testing.assert_allclose(solver.jac_tot(var, atm), expected, rtol=1e-12, atol=1e-27)


def _isothermal_equilibrium(state, n_layers, temperature=1000.0, g0=2000.0):
    """Exact diffusive equilibrium of trace species in an isothermal column.

    Gravity g = g0 (R0 / (R0 + z))^2. The total density is hydrostatic for the mass of H2,
    n = n0 exp(-m_H2 Phi / (N_A k_B T)) with Phi = g0 R0 z / (R0 + z). Each trace species
    follows its own mass, n_i = c_i exp(-m_i Phi / (N_A k_B T)), so dn_i/dz + n_i m_i g /
    (N_A k_B T) = 0: its molecular flux is zero. The layer centres follow a smooth uneven
    map of [0, L].
    """
    cfg, var, atm, para = copy.deepcopy(state)
    cfg.nz = n_layers
    m_bg = atm.ms[spec_list.index('H2')]
    h0 = Navo * kb * temperature / (m_bg * g0)  # scale height at the base [cm]
    length, r0 = 0.5 * h0, h0  # gravity falls to 0.44 of its value at the base
    s = np.linspace(0.0, 1.0, n_layers)
    z = length * (s + 0.5 * s**2) / 1.5
    phi = g0 * r0 * z / (r0 + z)
    _molecular_only(cfg, atm, {})
    atm.g = g0 * (r0 / (r0 + z)) ** 2
    atm.dzi = np.diff(z)
    atm.Tco = np.full(n_layers, temperature)
    atm.Ti = np.full(n_layers - 1, temperature)
    atm.Hp = Navo * kb * temperature / (m_bg * atm.g)
    atm.Hpi = 0.5 * (atm.Hp[:-1] + atm.Hp[1:])
    atm.alpha = np.zeros(ni)
    atm.Dzz = np.full((n_layers - 1, ni), 1.0e5)
    n_tot = 1.0e15 * np.exp(-m_bg * phi / (Navo * kb * temperature))
    traces = [spec_list.index(sp) for sp in ('H', 'H2O', 'CO2')]
    y = np.zeros((n_layers, ni))
    for i in traces:
        y[:, i] = 1.0e-4 * n_tot[0] * np.exp(-atm.ms[i] * phi / (Navo * kb * temperature))
    y[:, spec_list.index('H2')] = n_tot - y[:, traces].sum(axis=1)
    w = _column_weights(atm)
    # flux scale per pair: the operator's gravity term D m_i (n_j g_j + n_j+1 g_j+1) / (2 N_A k_B T)
    ng_mid = 0.5 * (y[:-1] * atm.g[:-1, None] + y[1:] * atm.g[1:, None])
    scale = atm.Dzz * atm.ms * ng_mid / (Navo * kb * temperature)
    return cfg, atm, y, w, traces, scale


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_molecular_flux_vanishes_in_diffusive_equilibrium(base_state, validation_plot):
    """The discrete molecular flux of each trace species goes to zero at second order in
    diffusive equilibrium with height-dependent gravity.

    Reference: the analytical isothermal equilibrium n_i ~ exp(-m_i Phi / (N_A k_B T)),
    whose flux is zero (Tsai et al. 2021, ApJ 923, 264, eq. 2 with v = Kzz = alpha_T = 0).
    The relative flux, flux / (D m_i mean(n_i g) / (N_A k_B T)), falls as h^2 on 3 grids for
    each of H, H2O and CO2 at the bottom pair, the top pair and the worst interior pair,
    seen from both layers. End rows that weigh their neighbour with their own gravity fall
    at an order below 1.5 there.
    """
    grids = (17, 33, 65)
    errors = {key: [] for key in ('bottom', 'top', 'interior', 'bottom, own', 'top, own')}
    spacing = []
    for n_layers in grids:
        cfg, atm, y, w, traces, scale = _isothermal_equilibrium(base_state, n_layers)
        solver, g = op.Ros2(cfg), atm.g.copy()
        below, above = _pair_fluxes(solver, 'diffdf', y, atm, w)
        settling = _pair_fluxes(solver, 'diffdf_settling', y, atm, w)
        np.testing.assert_allclose(settling, (below, above), rtol=1e-12, atol=0)
        rel = np.maximum(np.abs(below), np.abs(above))[:, traces] / scale[:, traces]
        errors['bottom'].append(rel[0])
        errors['top'].append(rel[-1])
        errors['interior'].append(rel[1:-1].max(axis=0))
        # most plausible wrong formula: an end row weighs its neighbour with its own gravity
        atm.g = np.r_[g[0], g[0], g[2:]]
        own = _pair_fluxes(solver, 'diffdf', y, atm, w)[0][0, traces]
        errors['bottom, own'].append(np.abs(own) / scale[0, traces])
        atm.g = np.r_[g[:-2], g[-1], g[-1]]
        own = _pair_fluxes(solver, 'diffdf', y, atm, w)[1][-1, traces]
        errors['top, own'].append(np.abs(own) / scale[-1, traces])
        atm.g = g
        spacing.append(atm.dzi.max())
    errors = {key: np.array(val) for key, val in errors.items()}  # (grid, species)
    order = {key: np.log2(val[:-1] / val[1:]) for key, val in errors.items()}
    # second order, with a margin for the h^3 terms of the coarsest grid
    for key in ('bottom', 'top', 'interior'):
        assert np.all(errors[key][-1] < 2e-3), (key, errors[key][-1])
        assert np.all(order[key] > 1.8), (key, order[key], errors[key])
    # A local excess at fixed total density must diffuse away in both directions.
    mid = len(y) // 2
    excess = 0.1 * y[mid, traces]
    y[mid, traces] += excess
    y[mid, spec_list.index('H2')] -= excess.sum()
    for path in ('diffdf', 'diffdf_settling'):
        for flux in _pair_fluxes(solver, path, y, atm, w):
            assert np.all(flux[mid - 1, traces] < 0)
            assert np.all(flux[mid, traces] > 0)
    # discrimination: the wrong end rows converge more slowly and stay above the code's error
    for end in ('bottom', 'top'):
        assert np.all(order[f'{end}, own'][-1] < 1.5), (end, order[f'{end}, own'])
        assert np.all(errors[f'{end}, own'][-1] > 2 * errors[end][-1]), end

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8.4, 4.2))
        h = np.array(spacing)
        labels = {'bottom, own': 'bottom row, own gravity', 'top, own': 'top row, own gravity'}
        for (key, val), marker in zip(errors.items(), 'osdx+'):
            ax.loglog(h, val.max(axis=1), marker + '-', label=labels.get(key, f'{key} pair'))
        ref = 0.5 * errors['bottom'][0].max() * (h / h[0]) ** 2
        ax.loglog(h, ref, color='0.55', ls='--', label='slope 2')
        ax.set(xlabel='Largest layer spacing [cm]', ylabel='Flux relative to the gravity term')
        ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize='small')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'molecular_flux_diffusive_equilibrium')


# ---------------------------------------------------------------------------
# Banded linear solver
# ---------------------------------------------------------------------------


def test_solver_matrix_bandwidth_is_number_of_species(state):
    """The Rosenbrock matrix with chemistry and transport has bandwidth exactly ni.

    Chemistry couples species within a layer (|row - col| < ni) and transport couples each
    species only to itself in the adjacent layers (|row - col| = ni). band_lu relies on
    this: any entry further from the diagonal would be silently dropped.
    """
    cfg, var, atm, para = state
    var.dt = 1.0e3
    lhs = op.Ros2(cfg).lhs_jac_tot(var, atm)
    rows, cols = np.nonzero(lhs)
    offset = np.abs(rows - cols)
    assert offset.max() == ni


def test_band_solve_matches_dense_solve(mixed_state):
    """One band LU factorisation solves the system for several right-hand sides.

    Reference: numpy.linalg.solve on the dense matrix. Chemistry is off, so the matrix is
    the well-conditioned transport operator plus I/(r dt).
    """
    cfg, var, atm, para = mixed_state
    lhs = op.Ros2(cfg).lhs_jac_tot(var, atm)
    rng = np.random.default_rng(2)
    lu = op.Ros2.band_lu(lhs, ni)
    for _ in range(2):
        b = rng.uniform(-1.0, 1.0, NZ * ni)
        expected = np.linalg.solve(lhs, b)
        # well-conditioned algebra: machine-precision tolerance
        np.testing.assert_allclose(op.Ros2.band_solve(lu, b), expected, rtol=1e-12, atol=0)


def test_band_lu_rejects_singular_and_non_finite_matrices():
    """band_lu raises like scipy.linalg.solve_banded for singular or non-finite input."""
    nb, nlev = 3, 4
    a = np.eye(nb * nlev)
    a[5, 5] = 0.0  # zero row and column: exactly singular
    with pytest.raises(np.linalg.LinAlgError):
        op.Ros2.band_lu(a, nb)

    a = np.eye(nb * nlev)
    a[2, 3] = np.nan
    with pytest.raises(ValueError):
        op.Ros2.band_lu(a, nb)


# ---------------------------------------------------------------------------
# Rosenbrock time step
# ---------------------------------------------------------------------------


def test_the_step_error_counts_drops_after_the_layer_shrinks(mixed_state, monkeypatch):
    """Water has no step error where a layer has 0.99 of its limit after it shrinks with its drops.

    Half of the gas is steam and grows drops, 1e7 s at the rates of `conden`. The drops take no
    space, so the layer shrinks and has more of them per cm3. The density of the drops before
    that is too small: with it, 9 of the 10 layers would count as dry.
    """
    cfg, var, atm, para = mixed_state
    steam, drop, h2 = (spec_list.index(sp) for sp in ('H2O', 'He', 'H2'))
    monkeypatch.setattr(op, 'species', [{'He': 'H2O_l_s'}.get(sp, sp) for sp in spec_list])
    chemdf, jacobian = op.chemdf, op.neg_achemjac

    def tendency(y, M, k):
        df = chemdf(y, M, k)
        df[:, [steam, drop]] += np.outer(k[nr + 1] * y[:, steam], [-1, 1])
        return df

    def negative_jacobian(y, M, k, nz):
        lhs = jacobian(y, M, k, nz)
        i = np.arange(nz) * ni + steam
        lhs[i, i] += k[nr + 1]
        lhs[i - steam + drop, i] -= k[nr + 1]
        return lhs

    monkeypatch.setattr(op, 'chemdf', tendency)
    monkeypatch.setattr(op, 'neg_achemjac', negative_jacobian)
    cfg.use_condense, cfg.condense_sp, cfg.non_gas_sp = True, ['H2O'], ['H2O_l_s']
    cfg.use_settling, atm.vs[:, drop] = True, -10.0
    atm.gas_indx.remove(drop)
    atm.rho_p, atm.r_p = {'H2O_l_s': 1.0}, {'H2O_l_s': 1e-3}
    limit = 0.45 * atm.n_0
    atm.sat_p['H2O'] = limit * kb * atm.Tco
    var.ymix[:] = 0.0
    var.ymix[:, [steam, h2]] = 0.5
    var.y = atm.n_0[:, None] * var.ymix
    var.ymix[:, h2] = 0.0  # leaves out the error of H2
    var.conden_re_list, var.Rf, var.dt = [nr + 1], {nr + 1: 'H2O -> H2O_l_s'}, 1e7
    integ = _integration(cfg)
    integ.conden(var, atm)
    assert np.all(var.k[nr + 1] > 0) and np.all(var.k[nr + 2] == 0)

    integ.odesolver.solver(var, atm, para)
    before = var.y[:, drop].copy()
    integ.balance_gas(var, atm, para)
    assert np.all(var.y[:, [steam, drop]].sum(axis=1) > 0.99 * limit)
    assert np.all((var.y[:, steam] + before)[1:] < 0.99 * limit[1:])
    assert para.delta == 0


def _ros2_step(cfg, var, atm, para, dt):
    v = copy.deepcopy(var)
    p = copy.deepcopy(para)
    v.dt = dt
    v.y_prev = v.y.copy()
    v, p = op.Ros2(cfg).solver(v, atm, p)
    return v, p


def test_ros2_is_second_order_against_matrix_exponential(mixed_state):
    """One Ros2 step converges to the exact solution with local error O(dt^3).

    With chemistry off, no advection and eddy diffusion only, the total density is
    stationary, so dy/dt = D y with a constant matrix D. The exact solution is
    expm(D dt) y0 (scipy.linalg.expm, independent of VULCAN). For a 2nd-order method,
    halving dt reduces the one-step error by 2^3 = 8.
    """
    cfg, var, atm, para = mixed_state
    cfg.use_moldiff = False
    solver = op.Ros2(cfg)
    # D is the transport Jacobian (validated against the RHS in another test)
    c0 = 1.0 / (R_ROS2 * var.dt)
    D = c0 * np.eye(NZ * ni) - solver.lhs_jac_no_mol(var, atm)

    # the asymptotic regime needs |lambda_max| dt << 1; check it rather than assume it
    lam_max = np.abs(np.linalg.eigvals(D)).max()
    dts = (1250.0, 625.0, 312.5)
    assert lam_max * dts[0] < 0.1

    errors = []
    for dt in dts:
        exact = scipy.linalg.expm(D * dt) @ var.y.flatten()
        v, _ = _ros2_step(cfg, var, atm, para, dt)
        errors.append(np.abs(v.y.flatten() - exact).max() / np.abs(exact).max())

    ratios = np.array(errors[:-1]) / np.array(errors[1:])
    # asymptotic ratio 8 (a 1st-order method gives 4, 3rd-order 16); higher-order terms
    # still lower it by a few per cent at these steps
    assert np.all((ratios > 7.0) & (ratios < 9.0)), ratios
    assert errors[0] < 1e-8


def test_a_fixed_bottom_ratio_is_reached_after_a_few_steps(state):
    """The bottom layer is divided by its sum after the fixed value is set, so step 1 misses it.

    From a layer of pure H2, 0.00894 of H2O becomes 0.00894 / 1.00894; the next steps close the gap.
    """
    cfg, var, atm, para = state
    cfg.use_fix_sp_bot = {'H2O': 0.00894}
    var.k = {i: np.zeros(NZ) for i in range(1, nr + 1)}  # transport only
    var.ymix[:] = 0.0
    var.ymix[:, spec_list.index('H2')] = 1.0
    solver, ratios = op.Ros2(cfg), []
    for _ in range(3):
        var.y, var.dt = atm.n_0[:, None] * var.ymix, 1e-8
        solver.solver(var, atm, para)
        ratios.append(var.ymix[0, spec_list.index('H2O')])
    assert ratios[0] == pytest.approx(0.00894 / 1.00894, rel=1e-6)
    assert ratios[2] == pytest.approx(0.00894, rel=1e-5)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('settling', [False, True])
def test_ros2_molecular_step_conserves_column(mixed_state, settling):
    """A molecular diffusion step changes the profile and preserves each column."""
    cfg, var, atm, para = mixed_state
    _falling_gravity(atm)
    _molecular_only(cfg, atm, {'use_settling': settling})
    water = spec_list.index('H2O')
    if settling:
        atm.vs[:, water] = -np.linspace(1.0, 50.0, NZ - 1)
    cfg.use_moldiff = True
    v, _ = _ros2_step(cfg, var, atm, para, 1e5)
    w = _column_weights(atm)
    np.testing.assert_allclose(w @ v.y, w @ var.y, rtol=1e-12, atol=0)
    cfg.use_moldiff = False
    control, _ = _ros2_step(cfg, var, atm, para, 1e5)
    assert not np.allclose(v.y, control.y, rtol=1e-10, atol=0)
    if settling:
        cfg.use_moldiff = True
        cfg.use_settling = False
        still, _ = _ros2_step(cfg, var, atm, para, 1e5)
        assert not np.allclose(v.y[:, water], still.y[:, water], rtol=1e-10, atol=0)


def test_ros2_step_conserves_column_and_keeps_well_mixed_state(mixed_state):
    """A Ros2 step conserves every column, and a well-mixed column is a fixed point."""
    cfg, var, atm, para = mixed_state
    cfg.use_moldiff = False
    w = _column_weights(atm)

    v, p = _ros2_step(cfg, var, atm, para, 1e5)
    # each stage solves (I/(r dt) - D) k = f with w^T D = 0, so w^T k = 0 to round-off
    np.testing.assert_allclose(w @ v.y, w @ var.y, rtol=1e-12)
    np.testing.assert_allclose(v.ymix.sum(axis=1), 1.0, rtol=1e-12)
    assert p.delta >= 0

    x = np.linspace(1.0, 3.0, ni)
    x /= x.sum()
    var.y = np.outer(atm.n_0, x)
    var.ymix = var.y / var.y.sum(axis=1, keepdims=True)
    v, _ = _ros2_step(cfg, var, atm, para, 1e5)
    np.testing.assert_allclose(v.y, var.y, rtol=1e-12)


@pytest.mark.parametrize(
    'delta_over_rtol, expected_factor',
    [
        (0.25, 0.9 * 2.0),  # 0.9 * sqrt(4) = 1.8, inside the [0.5, 2] clamp
        (100.0, 0.5),  # 0.9 * 0.1 = 0.09, clamped to dt_var_min
        (0.0, 2.0),  # delta = 0 treated as 0.01 rtol -> 9, clamped to dt_var_max
    ],
)
def test_step_size_follows_error_controller(state, delta_over_rtol, expected_factor):
    """The step grows/shrinks by 0.9 sqrt(rtol/delta), clamped to [dt_var_min, dt_var_max]."""
    cfg, var, atm, para = state
    var.dt = 1.0e3
    var.atom_loss_prev = var.atom_loss.copy()
    para.delta = delta_over_rtol * cfg.rtol
    out = op.Ros2(cfg).step_size(
        var,
        para,
        dt_var_min=cfg.dt_var_min,
        dt_var_max=cfg.dt_var_max,
        dt_min=cfg.dt_min,
        dt_max=cfg.dt_max,
    )
    assert out.dt == pytest.approx(1.0e3 * expected_factor, rel=1e-12)


def test_step_size_respects_dt_bounds(state):
    """The new step never leaves [dt_min, dt_max]."""
    cfg, var, atm, para = state
    solver = op.Ros2(cfg)
    var.atom_loss_prev = var.atom_loss.copy()
    para.delta = 1e-6 * cfg.rtol
    var.dt = 0.9e3
    assert solver.step_size(var, para, 0.5, 2.0, 1e-8, 1e3).dt == pytest.approx(1e3)
    para.delta = 1e6 * cfg.rtol
    var.dt = 1.5e-8
    assert solver.step_size(var, para, 0.5, 2.0, 1e-8, 1e3).dt == pytest.approx(1e-8)


def test_step_size_keeps_the_atom_loss_below_its_limit(state):
    """A step that loses 4 times `loss_eps` counts as one with an error of 4 `rtol`."""
    cfg, var, atm, para = state
    solver = op.Ros2(cfg)
    para.delta = 0.25 * cfg.rtol  # alone, it gives a factor of 1.8
    var.atom_loss_prev = {'H': 0.0, 'O': 1e-3, 'C': 0.0}
    for factor, expected in ((4.0, 0.45), (0.01, 1.8)):
        var.dt = 1.0e3
        var.atom_loss = {'H': 0.0, 'O': 1e-3 - factor * cfg.loss_eps, 'C': 0.0}
        assert solver.step_loss(var) == pytest.approx(factor * cfg.loss_eps, rel=1e-6)
        out = solver.step_size(var, para, 0.1, 2.0, 1e-8, 1e18)
        assert out.dt == pytest.approx(1.0e3 * expected, rel=1e-6)


# ---------------------------------------------------------------------------
# Clipping, element conservation and step acceptance
# ---------------------------------------------------------------------------


def _set_heights(atm):
    """Give the layers heights that differ by up to a factor of 3."""
    atm.dzi = atm.dzi * np.linspace(0.5, 1.5, NZ - 1)


def _step_and_clip(cfg, var, atm, para, dt):
    """One attempt of `one_step` from the present state, after a backup; returns the solver."""
    integ = _integration(cfg)
    integ.backup(var)
    var.dt = dt
    integ.odesolver.solver(var, atm, para)
    integ.odesolver.clip(var, para, atm, pos_cut=cfg.pos_cut, nega_cut=cfg.nega_cut)
    assert para.repeat_count == 0  # the diagonal gives accurate pivots
    return integ.odesolver


def test_atom_sum_counts_atoms_from_composition(state):
    """Element totals follow the chemical formulae: H = 2 H2O + 4 CH4 + 2 H2, etc."""
    cfg, var, atm, para = state
    n_h2o, n_ch4, n_co2, n_h2 = 3.0e12, 5.0e11, -2.0e10, 7.0e15  # a negative one counts too
    y = np.zeros((NZ, ni))
    for sp, n in (('H2O', n_h2o), ('CH4', n_ch4), ('CO2', n_co2), ('H2', n_h2)):
        y[:, spec_list.index(sp)] = n
    var.y = y
    _integration(cfg).backup(var)
    var.column_atoms = np.ones(3)

    var = op.Ros2(cfg).loss(var, atm, para)

    # integer stoichiometry times exact inputs: machine precision
    assert var.atom_sum['H'] == pytest.approx(
        NZ * (2 * n_h2o + 4 * n_ch4 + 2 * n_h2), rel=1e-12
    )
    assert var.atom_sum['O'] == pytest.approx(NZ * (n_h2o + 2 * n_co2), rel=1e-12)
    assert var.atom_sum['C'] == pytest.approx(NZ * (n_ch4 + n_co2), rel=1e-12)


@pytest.mark.physics_invariant
def test_mixing_between_layers_of_different_height_loses_no_atoms(mixed_state):
    """The loss of a step weights each layer with its height, so mixing alone gives none.

    The sum of the densities without heights changes by more than 1e-4 in the same step.
    """
    cfg, var, atm, para = mixed_state
    _set_heights(atm)
    build_atm.InitialAbun(cfg).ele_sum(var)
    before = dict(var.atom_ini)
    _step_and_clip(cfg, var, atm, para, 1e7)
    for atom in cfg.atom_list:
        assert abs(var.atom_loss[atom]) < 1e-13
    assert max(abs(var.atom_sum[a] / before[a] - 1) for a in cfg.atom_list) > 1e-4


@pytest.mark.physics_invariant
def test_the_loss_adds_up_the_atoms_that_a_step_removes(mixed_state):
    """Atoms that leave a layer without a flux are counted, on top of the loss so far."""
    cfg, var, atm, para = mixed_state
    _set_heights(atm)
    var.atom_loss = {'H': 2e-3, 'O': 0.0, 'C': -1e-3}
    solver = _step_and_clip(cfg, var, atm, para, 1e3)
    methane, heights = spec_list.index('CH4'), _column_weights(atm)
    removed = 0.5 * var.y[1, methane]
    var.y[1, methane] -= removed
    solver.loss(var, atm, para)

    column = dict(zip(cfg.atom_list, heights @ var.y_prev @ solver.atoms, strict=True))
    carbon, hydrogen = (n * removed * heights[1] / column[a] for a, n in (('C', 1), ('H', 4)))
    assert min(carbon, hydrogen) > 1e-4
    assert var.atom_loss['C'] == pytest.approx(-1e-3 - carbon, abs=1e-10)
    assert var.atom_loss['H'] == pytest.approx(2e-3 - hydrogen, abs=1e-10)
    assert var.atom_loss['O'] == pytest.approx(0.0, abs=1e-10)
    assert solver.step_loss(var) == pytest.approx(max(carbon, hydrogen), abs=1e-10)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('boundary', ['use_fix_sp_bot', 'use_topflux', 'use_botflux'])
def test_atoms_that_cross_the_ends_of_the_column_are_no_loss(mixed_state, boundary):
    """A surface with a fixed mixing ratio, an escape flux and deposition change the column only."""
    cfg, var, atm, para = mixed_state
    _set_heights(atm)
    water = spec_list.index('H2O')
    setattr(cfg, boundary, {'H2O': 0.3} if boundary == 'use_fix_sp_bot' else True)
    atm.top_flux[water] = -1e12  # [cm-2 s-1]
    atm.bot_flux[water], atm.bot_vdep[water] = 1e15, 10.0  # [cm-2 s-1], [cm s-1]
    start = _column_weights(atm) @ var.y[:, water]
    _step_and_clip(cfg, var, atm, para, 1e3)
    assert abs(_column_weights(atm) @ var.y[:, water] / start - 1) > 1e-11
    for atom in cfg.atom_list:
        assert abs(var.atom_loss[atom]) < 1e-13


def test_the_net_charge_is_not_counted(mixed_state):
    """`solver` sets the electrons from the charges, so the element `e` has no budget."""
    cfg, var, atm, para = mixed_state
    cfg.atom_list, var.atom_loss['e'] = [*cfg.atom_list, 'e'], 0.0
    solver = _step_and_clip(cfg, var, atm, para, 1e5)
    solver.atoms[spec_list.index('CO'), -1] = 1.0
    solver.loss(var, atm, para)
    assert var.atom_loss['e'] == 0
    assert var.atom_loss['C'] == pytest.approx(0, abs=1e-10)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('cloud', [False, True])
@pytest.mark.parametrize('excess, accepted', [(0.9, True), (1.1, False), (1e10, False)])
def test_a_step_with_too_few_positive_ions_is_refused(
    mixed_state, monkeypatch, cloud, excess, accepted
):
    """Electrons balance the charges; a deficit beyond `nega_cut`, 1 cm-3, refuses the step."""
    cfg, var, atm, para = mixed_state
    if cloud:
        cfg.non_gas_sp = ['H2O']
        atm.gas_indx = np.delete(np.arange(ni), spec_list.index('H2O'))
    names = [{'C6H6': 'O_m', 'He': 'e'}.get(sp, sp) for sp in spec_list]
    monkeypatch.setattr(op, 'species', names)
    cfg.use_ion, var.charge_list, cfg.use_moldiff = True, ['O_m'], False
    atm.Kzz, atm.vz = 0.0 * atm.Kzz, 0.0 * atm.vz  # the ions stay as they are
    atm.fix_e_indx = np.arange(names.index('e'), NZ * ni, ni)
    var.y[:, names.index('O_m')] = excess
    solver = _step_and_clip(cfg, var, atm, para, 1e-3)
    electrons = var.y[:, names.index('e')]
    assert electrons == pytest.approx(0.0 if accepted else -excess, rel=1e-9)
    assert solver.step_ok(var, para, loss_eps=cfg.loss_eps, rtol=np.inf) == accepted


def test_mixing_ratios_are_fractions_of_the_gas_without_the_condensate(mixed_state):
    """With `non_gas_sp`, the ratios of the gases of a layer add up to 1 and exclude the cloud."""
    cfg, var, atm, para = mixed_state
    cloud = spec_list.index('H2O')
    cfg.non_gas_sp, atm.gas_indx = ['H2O'], np.delete(np.arange(ni), cloud)
    var.dt = 1e-3
    op.Ros2(cfg).solver(var, atm, para)
    assert var.ymix[:, atm.gas_indx].sum(axis=1) == pytest.approx(1, rel=1e-13)
    gas = var.y.sum(axis=1) - var.y[:, cloud]
    assert np.all(var.y[:, cloud] > 1e-3 * gas)
    assert var.ymix[:, cloud] == pytest.approx(var.y[:, cloud] / gas, rel=1e-10)


@pytest.mark.parametrize('trap', [None, 0, 3], ids=['whole-column', 'no-trap', 'trap'])
@pytest.mark.parametrize('started', [False, True])
@pytest.mark.parametrize('kept', [0.901, 0.899, 1.099, 1.101])
def test_a_held_gas_supplies_at_most_a_tenth_of_its_elements(mixed_state, started, trap, kept):
    """While a gas is held in a layer or more, a step may change its elements by up to 10 %.

    With `fix_species_from_coldtrap_lev` it is held below the cold trap, layer 0 without one.
    """
    cfg, var, atm, para = mixed_state
    solver = _step_and_clip(cfg, var, atm, para, 1e5)
    cfg.use_condense, cfg.fix_species = True, ['H2O']
    cfg.fix_species_from_coldtrap_lev, atm.conden_min_lev = trap is not None, {'H2O': trap}
    para.fix_species_start = started
    held = started and trap != 0
    var.y = kept * var.y
    solver.loss(var, atm, para)
    expected = 0.0 if held and abs(kept - 1) < 0.1 else kept - 1
    assert var.atom_loss['H'] == pytest.approx(expected, abs=1e-10)
    assert var.atom_loss['O'] == pytest.approx(expected, abs=1e-10)
    assert var.atom_loss['C'] == pytest.approx(kept - 1, abs=1e-10)
    assert var.atom_sum['O'] == pytest.approx(var.y.sum(axis=0) @ solver.atoms[:, 1], rel=1e-12)


@pytest.mark.parametrize(
    'density, atol', [(0.0, 0.1), (1e-30, 0.1), (0.0, 0.0)], ids=['absent', 'rare', 'no-atol']
)
def test_an_element_without_atoms_does_not_stop_the_step(mixed_state, density, atol):
    """A step without carbon, or with 1e-30 cm-3 of CO that the step may lose, is a good step."""
    cfg, var, atm, para = mixed_state
    cfg.atol = atol
    var.y[:, ['C' in sp for sp in spec_list]] = 0.0
    var.y[:, spec_list.index('CO')] = density
    var.ymix = var.y / var.y.sum(axis=1, keepdims=True)
    solver = _step_and_clip(cfg, var, atm, para, 1e-10)
    assert var.atom_loss['C'] == pytest.approx(0, abs=1e-12)
    assert solver.step_ok(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)
    with np.errstate(divide='ignore'):
        var.y[0, spec_list.index('CO')] = atm.n_0[0]  # new carbon does count
        assert solver.loss(var, atm, para).atom_loss['C'] > 1


@pytest.mark.physics_invariant
def test_new_atoms_of_an_absent_element_count_against_atol(mixed_state):
    """1 % of `atol` in 1 of the layers is 1 % of the share of this layer in the height."""
    cfg, var, atm, para = mixed_state
    _set_heights(atm)
    var.y[:, ['C' in sp for sp in spec_list]] = 0.0
    solver = _step_and_clip(cfg, var, atm, para, 1e-10)
    var.y[1, spec_list.index('CO')] = 0.01 * cfg.atol
    heights = _column_weights(atm)
    solver.loss(var, atm, para)
    assert var.atom_loss['C'] == pytest.approx(0.01 * heights[1] / heights.sum(), rel=1e-9)
    assert abs(var.atom_loss['O']) < 1e-12  # the same atoms are nothing next to those of H2O


@pytest.mark.physics_invariant
@pytest.mark.parametrize('taken', [0.5, 1.0, 21.0])
def test_a_flux_that_takes_more_than_the_column_holds_is_refused(mixed_state, taken):
    """Escape takes the carbon of the column and `taken` times `atol`: the atoms made count > 0."""
    cfg, var, atm, para = mixed_state
    _set_heights(atm)
    monoxide, heights = spec_list.index('CO'), _column_weights(atm)
    var.y[:, ['C' in sp for sp in spec_list]] = 0.0
    var.y[:, monoxide] = cfg.atol
    cfg.use_topflux = True
    atm.top_flux[monoxide] = -(1 + taken) * cfg.atol * heights.sum() / 1e-3  # [cm-2 s-1]
    with np.errstate(all='raise'):
        solver = _step_and_clip(cfg, var, atm, para, 1e-3)
    made = var.y[:, monoxide] @ heights / (cfg.atol * heights.sum()) + taken
    assert made > taken  # the layers below the top one keep their carbon
    assert var.atom_loss['C'] == pytest.approx(made / (1 + taken), rel=1e-6)
    assert not solver.step_ok(var, para, loss_eps=cfg.loss_eps, rtol=np.inf)


def test_an_element_in_loss_ex_keeps_its_loss(mixed_state):
    """`loss_ex` leaves an element out: its total and its loss stay as they are."""
    cfg, var, atm, para = mixed_state
    solver = _step_and_clip(cfg, var, atm, para, 1e5)
    total = var.atom_sum['O']
    cfg.loss_ex = ['O']
    var.y = 0.9 * var.y
    solver.loss(var, atm, para)
    assert (var.atom_sum['O'], var.atom_loss_prev['O']) == (total, 0.0)
    assert abs(var.atom_loss['O']) < 1e-10
    assert var.atom_loss['C'] == pytest.approx(-0.1, abs=1e-10)


def test_clip_zeroes_negatives_and_renormalises(state):
    """Negative densities are zeroed and the mixing ratios renormalised.

    Values in [nega_cut, pos_cut) are zeroed and their magnitude is counted in nega_y.
    Larger negatives are not counted, but are still zeroed because their (negative)
    mixing ratio is below mtol.
    """
    cfg, var, atm, para = state
    y = np.abs(var.y) + 1.0
    i_co = spec_list.index('CO')
    y[2, i_co] = -0.5  # inside [nega_cut=-1, 0): clipped
    y[4, i_co] = -5.0  # below nega_cut: not counted, zeroed by the mtol rule
    var.y = y
    var.ymix = y / y.sum(axis=1, keepdims=True)
    para.nega_y = 0.0
    _integration(cfg).backup(var)
    var.column_atoms = np.ones(3)

    var, para = op.Ros2(cfg).clip(var, para, atm, pos_cut=0, nega_cut=-1)

    assert var.y[2, i_co] == 0.0
    assert var.y[4, i_co] == 0.0
    assert np.all(var.y >= 0)
    assert para.nega_y == pytest.approx(0.5, rel=1e-12)
    np.testing.assert_allclose(var.ymix.sum(axis=1), 1.0, rtol=1e-12)


def _ready_for_acceptance(var, para, cfg):
    var.y_prev = var.y.copy()
    var.atom_loss_prev = dict.fromkeys(cfg.atom_list, 0.0)
    var.atom_loss = dict.fromkeys(cfg.atom_list, 0.0)
    para.delta = 0.1 * cfg.rtol
    var.dt = 1.0e3


@pytest.mark.parametrize('fault', ['empty', 'density', 'ratio', 'overflow', 'refused', 'error'])
def test_invalid_states_fail_even_at_the_smallest_step(state, fault):
    """Neither an infinite tolerance nor the time step floor permits an invalid state."""
    cfg, var, atm, para = state
    solver = op.Ros2(cfg)
    _ready_for_acceptance(var, para, cfg)
    if fault == 'empty':
        var.y[0] = 0.0
    elif fault == 'density':
        var.y[0, 0] = np.inf
    elif fault == 'ratio':
        var.ymix[0, 0] = np.nan
    elif fault == 'overflow':
        var.y[0, :2] = np.finfo(float).max
    elif fault == 'refused':
        para.solve_refused = True
    else:
        para.delta = np.inf
    assert not solver.step_ok(var, para, rtol=np.inf)
    with pytest.raises(RuntimeError):
        solver.check_smallest_step(var, para)


def test_particles_alone_cannot_keep_a_layer_at_the_smallest_step(smallest_step, monkeypatch):
    """A positive particle density cannot substitute for the missing gas."""
    cfg, var, atm, para, solver = smallest_step
    cfg.non_gas_sp, atm.gas_indx = [spec_list[0]], list(range(1, len(spec_list)))
    _ready_for_acceptance(var, para, cfg)
    cfg.dt_min = var.dt
    var.y[0] = 0.0
    var.y[0, 0] = 1.0
    monkeypatch.setattr(solver, para.solver_str, lambda *args: (var, para))
    monkeypatch.setattr(solver, 'clip', lambda *args, **kwargs: (var, para))
    with pytest.raises(RuntimeError, match='gas'):
        solver.one_step(var, atm, para)


def test_step_ok_rejects_each_failure_mode(state):
    """A step is accepted only if y >= 0, the element budget is stable and delta <= rtol."""
    cfg, var, atm, para = state
    solver = op.Ros2(cfg)
    _ready_for_acceptance(var, para, cfg)
    assert solver.step_ok(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)

    para.delta = 2.0 * cfg.rtol
    assert not solver.step_ok(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)

    _ready_for_acceptance(var, para, cfg)
    var.atom_loss['C'] = 2.0 * cfg.loss_eps
    assert not solver.step_ok(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)

    _ready_for_acceptance(var, para, cfg)
    var.y = var.y.copy()
    var.y[0, 0] = -1.0
    assert not solver.step_ok(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)


def test_a_step_with_values_at_their_limits(state):
    """An error of `rtol` and a density of 0 are accepted, a loss of `loss_eps` is not."""
    cfg, var, atm, para = state
    solver = op.Ros2(cfg)
    _ready_for_acceptance(var, para, cfg)
    para.delta, var.y[0, 0] = cfg.rtol, 0.0
    assert solver.step_ok(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)
    solver.check_smallest_step(var, para)
    var.atom_loss['C'] = cfg.loss_eps
    assert not solver.step_ok(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)
    with pytest.raises(RuntimeError, match='smallest step'):
        solver.check_smallest_step(var, para)
    solver.step_reject(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)
    assert (para.delta_count, para.loss_count) == (0, 1)


@pytest.mark.parametrize('delta', [2.0, np.nan])
def test_step_reject_truncation_error_resets_and_shrinks_step(state, delta):
    """A step with delta > rtol, or not a number, is undone and retried with dt * dt_var_min."""
    cfg, var, atm, para = state
    solver = op.Ros2(cfg)
    _ready_for_acceptance(var, para, cfg)
    y_prev = var.y_prev.copy()
    var.y = var.y * 3.0
    para.delta = delta * cfg.rtol

    stop = solver.step_reject(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)

    assert stop is False
    assert para.delta_count == 1
    np.testing.assert_array_equal(var.y, y_prev)
    assert var.dt == pytest.approx(1.0e3 * cfg.dt_var_min, rel=1e-12)


def test_step_reject_negative_reports_the_right_species(state, caplog):
    """A negative solution is counted and logged with its layer and species name."""
    cfg, var, atm, para = state
    cfg.use_print_prog = True
    solver = op.Ros2(cfg)
    _ready_for_acceptance(var, para, cfg)
    var.y = var.y.copy()
    var.y[3, spec_list.index('C2H2')] = -2.0

    with caplog.at_level(logging.WARNING):
        solver.step_reject(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)

    assert para.nega_count == 1
    assert "['C2H2']" in caplog.text
    assert 'from levels: [3]' in caplog.text


def test_step_reject_element_loss_branch(state, caplog):
    """A step that changes the atoms too much is counted as such, and only the debug log tells it."""
    cfg, var, atm, para = state
    cfg.use_print_prog = True
    solver = op.Ros2(cfg)
    _ready_for_acceptance(var, para, cfg)
    var.atom_loss['H'] = 1.0

    with caplog.at_level(logging.DEBUG, logger='fwl.vulcan.op'):
        solver.step_reject(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)

    assert para.loss_count == 1
    lines = [r for r in caplog.records if 'atoms of an element' in r.message]
    assert [r.levelname for r in lines] == ['DEBUG']  # a shorter step repairs it, no warning


def test_a_rejected_step_gives_back_the_mixing_ratios(state):
    """The next try starts from the densities and the mixing ratios of the last good step."""
    cfg, var, atm, para = state
    integ = _integration(cfg)
    var.atom_loss = dict.fromkeys(cfg.atom_list, 0.0)
    integ.backup(var)
    ymix = var.ymix.copy()
    var.y, var.ymix = 3.0 * var.y, var.ymix[::-1].copy()
    para.delta = 2.0 * cfg.rtol
    var.dt = 1.0e3
    assert not integ.odesolver.step_reject(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)
    np.testing.assert_array_equal(var.ymix, ymix)
    np.testing.assert_allclose(var.y / var.y.sum(axis=1, keepdims=True), ymix, rtol=1e-12)


def test_the_smallest_step_is_tried_before_the_solver_gives_up(state):
    """A rejected step between dt_min and 2 dt_min is repeated with dt_min."""
    cfg, var, atm, para = state
    solver = op.Ros2(cfg)
    _ready_for_acceptance(var, para, cfg)
    var.ymix_prev, cfg.dt_min = var.ymix, 0.6 * var.dt
    para.delta = 2.0 * cfg.rtol
    assert not solver.step_reject(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)
    assert var.dt == cfg.dt_min
    assert solver.step_reject(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)
    assert (var.dt, para.delta_count) == (cfg.dt_min, 2)


@pytest.fixture
def smallest_step(mixed_state):
    """The mixed state and its solver at the smallest step, 1000 s."""
    cfg, var, atm, para = mixed_state
    integ = _integration(cfg)
    var.atom_loss = dict.fromkeys(cfg.atom_list, 0.0)
    integ.backup(var)
    integ.odesolver.naming_solver(para)
    cfg.dt_min = var.dt
    return cfg, var, atm, para, integ.odesolver


@pytest.mark.physics_invariant
def test_a_step_rejected_at_dt_min_keeps_its_composition_and_its_time(smallest_step, caplog):
    """The composition, the densities and the time of the step that moves on belong together."""
    cfg, var, atm, para, solver = smallest_step
    dt, cfg.rtol = var.dt, 0.0  # no step fulfils this tolerance
    with caplog.at_level(logging.WARNING):
        solver.one_step(var, atm, para)
    assert (var.dt, para.delta_count) == (dt, 1)
    np.testing.assert_allclose(var.ymix, var.y / var.y.sum(axis=1, keepdims=True), rtol=1e-12)
    assert np.abs(var.y / var.y_prev - 1).max() > 1e-6  # the state moved with the time
    assert np.all(var.y >= 0)
    assert solver.step_loss(var) < 1e-12
    assert 'smallest time step kept' in caplog.text


def test_a_step_at_dt_min_that_loses_atoms_stops_the_run(smallest_step, monkeypatch):
    """No smaller step can keep the atoms, so the run stops with the size of the loss."""
    cfg, var, atm, para, solver = smallest_step
    step = type(solver).solver

    def with_lost_carbon(self, var, atm, para):
        step(self, var, atm, para)
        var.y[2, spec_list.index('CO')] *= 0.5
        return var, para

    monkeypatch.setattr(op.Ros2, 'solver', with_lost_carbon)
    with pytest.raises(RuntimeError, match='changes the atoms of the column by'):
        solver.one_step(var, atm, para)
    assert para.loss_count == 1


def test_negative_densities_at_dt_min_stop_the_run(smallest_step):
    """A step that leaves a negative density is never kept."""
    cfg, var, atm, para, solver = smallest_step
    para.delta = 0.0
    solver.check_smallest_step(var, para)
    var.y[0, 0] = -1.0
    with pytest.raises(RuntimeError, match='smallest density -1.0'):
        solver.check_smallest_step(var, para)


def test_the_floor_of_the_solve_is_a_density_of_atol(mixed_state, monkeypatch):
    """Terms below atol / (r h) do not count: the rate at which atol appears in 1 step."""
    cfg, var, atm, para = mixed_state
    floors = []

    class Recorded(linear_solve.LinearSolve):
        def __init__(self, a, nb, floor, *rest):
            floors.append(floor)
            super().__init__(a, nb, floor, *rest)

    monkeypatch.setattr(op, 'LinearSolve', Recorded)
    _step_and_clip(cfg, var, atm, para, 1e3)
    _step_and_clip(cfg, var, atm, para, 1e4)
    assert floors[0] == pytest.approx(cfg.atol / ((1 + 0.5**0.5) * 1e3), rel=1e-12)
    assert floors[1] == pytest.approx(0.1 * floors[0], rel=1e-12)


def test_a_step_without_an_accurate_solve_is_halved_and_stops_at_dt_min(
    smallest_step, monkeypatch
):
    """Each refused solve halves the step; at `dt_min` the run stops, whatever the tolerance."""
    cfg, var, atm, para, solver = smallest_step
    cfg.dt_min, cfg.rtol = 0.2 * var.dt, np.inf
    monkeypatch.setattr(linear_solve, 'MAX_RESIDUAL', -1.0)  # no solution is accurate
    with pytest.raises(RuntimeError, match='no accurate linear solve'):
        solver.one_step(var, atm, para)
    assert var.dt == pytest.approx(200)  # 1000, 500, 250 and 200 s were refused
    assert (para.refused_count, para.repeat_count, para.delta_count) == (4, 4, 0)


def test_a_refused_second_stage_halves_the_step_whatever_its_densities(
    smallest_step, monkeypatch
):
    """Without a positive density there is no truncation error, and the solve still refuses."""
    cfg, var, atm, para, solver = smallest_step
    cfg.dt_min, r = 0.4 * var.dt, 1.0 + 0.5**0.5
    start = var.y.copy()

    class SecondStageFails:
        repeats, refused = 1, False

        def __init__(self, *_):
            pass

        def __call__(self, b):
            if self.refused:
                return np.zeros_like(b)
            type(self).refused = True
            return -2.0 * r * start.ravel()  # the densities of the step are -2 times the start

    monkeypatch.setattr(op, 'LinearSolve', SecondStageFails)
    solver.solver(var, atm, para)
    assert (para.delta, var.y.max() < 0) == (np.inf, True)
    assert not solver.step_reject(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)
    assert (var.dt, para.refused_count, para.nega_count) == (500, 1, 0)


# ---------------------------------------------------------------------------
# Rate coefficients
# ---------------------------------------------------------------------------


def _reaction_index(var, equation):
    for i, eq in var.Rf.items():
        if eq == equation:
            return i
    pytest.skip(f"'{equation}' is not in the network")


def test_low_temperature_limits_apply_only_below_thresholds(state):
    """Low-T caps replace k only at or below each reaction's temperature threshold.

    Caps and thresholds are those cited in the code from Moses et al. (2005); they are
    not independently verified here. CH3 + H uses the Lindemann form k0/(1 + k0 M/kinf)
    with k0 = 6e-29 cm6/s and kinf = 2.06e-10 T^-0.4 cm3/s.
    """
    cfg, var, atm, para = state
    # temperatures straddle the thresholds 200, 277.5 and 300 K
    atm.Tco = np.array([150.0, 199.0, 201.0, 250.0, 277.0, 278.0, 299.0, 301.0, 400.0, 900.0])
    atm.M = np.logspace(19, 13, NZ)

    i_ch4 = _reaction_index(var, 'H + CH3 + M -> CH4 + M')
    i_c2h5 = _reaction_index(var, 'H + C2H4 + M -> C2H5 + M')
    i_c2h6 = _reaction_index(var, 'H + C2H5 + M -> C2H6 + M')
    sentinel = 1.0
    for i in (i_ch4, i_c2h5, i_c2h6):
        var.k[i] = np.full(NZ, sentinel)
    untouched = {i: var.k[i].copy() for i in (1, 3, i_ch4 + 1)}

    var = op.ReadRate(cfg).lim_lowT_rates(var, atm)

    T, M = atm.Tco, atm.M
    k0, kinf = 6e-29, 2.06e-10 * T**-0.4
    exp_ch4 = np.where(T <= 277.5, k0 / (1.0 + k0 * M / kinf), sentinel)
    exp_c2h5 = np.where(T <= 300.0, 3.7e-30, sentinel)
    exp_c2h6 = np.where(T <= 200.0, 2.49e-27, sentinel)

    np.testing.assert_allclose(var.k[i_ch4], exp_ch4, rtol=1e-12)
    np.testing.assert_allclose(var.k[i_c2h5], exp_c2h5, rtol=1e-12)
    np.testing.assert_allclose(var.k[i_c2h6], exp_c2h6, rtol=1e-12)
    for i, k in untouched.items():
        np.testing.assert_array_equal(var.k[i], k)


def test_remove_rate_zeroes_listed_reactions(state):
    """Reactions in remove_list have zero rate coefficients, now and when re-evaluated."""
    cfg, var, atm, para = state
    cfg.remove_list = [1, 2]
    assert np.any(var.k[1] > 0)
    var = op.ReadRate(cfg).remove_rate(var)
    for i in (1, 2):
        np.testing.assert_array_equal(var.k[i], 0.0)
        np.testing.assert_array_equal(var.k_fun[i](atm.Tco, atm.M), 0.0)
    assert np.any(var.k[3] > 0)


def test_warm_cross_sections_are_found_from_any_folder(state, tmp_path, monkeypatch):
    """At 195 K, CO2 absorbs as its file for 195 K says, also when the run starts elsewhere."""
    cfg, var, atm, _ = state
    cfg.T_cross_sp, cfg.dbin1, cfg.dbin2 = ['CO2'], 1.0, 2.0  # [nm]
    atm.Tco[:] = 195.0
    monkeypatch.chdir(tmp_path)
    op.ReadRate(cfg).make_bins_read_cross(var, atm)
    data = np.genfromtxt(f'{CROSS_DIR}CO2/CO2_cross_195K.csv', delimiter=',')
    inside = (var.bins > 115) & (var.bins < 195)
    expected = np.interp(var.bins[inside], data[:, 0], data[:, 1])
    assert expected.min() > 0
    np.testing.assert_allclose(var.cross_T['CO2'][0, inside], expected, rtol=1e-9)
    assert np.abs(var.cross['CO2'][inside] / expected - 1).max() > 0.5  # the file for 300 K


def _cross_sections_at(state, sp, temperature, step=1.0):
    """Grid [nm], and absorption and photolysis cross sections [cm2] at each temperature [K].

    The grid has steps of `step` [nm], and twice that above `Config.dbin_12trans`.
    """
    cfg, var, atm, _ = state
    cfg.T_cross_sp, cfg.dbin1, cfg.dbin2 = [sp], step, 2.0 * step
    atm.Tco[:] = 300.0
    atm.Tco[: len(temperature)] = temperature
    op.ReadRate(cfg).make_bins_read_cross(var, atm)
    return var.bins, var.cross_T[sp][: len(temperature)], var.cross_J_T


def _file_at(sp, temperature):
    """Rows (wavelength [nm], absorption, photolysis [cm2]) of the file of one temperature [K]."""
    name = f'{sp}_cross.csv' if temperature == 300 else f'{sp}_cross_{temperature}K.csv'
    return np.genfromtxt(f'{CROSS_DIR}{sp}/{name}', delimiter=',', skip_header=1)


@pytest.mark.parametrize(
    'sp, measured', [('CO2', (150, 170, 420, 800, 1160)), ('H2O', (573, 1540, 1630))]
)
def test_a_measured_temperature_takes_its_whole_file(state, sp, measured):
    """At the temperature of a file, every wavelength of the file has the value of the file.

    The files of one gas start and end at different wavelengths, so the file of the next warmer
    temperature must not limit the range.
    """
    bins, cross, photolysis = _cross_sections_at(state, sp, measured)
    for layer, temperature in enumerate(measured):
        data = _file_at(sp, temperature)
        inside = (bins >= data[0, 0]) & (bins <= data[-1, 0])
        assert np.count_nonzero(inside) > 15
        products = sum(branch[layer] for branch in photolysis.values())
        for column, values in ((1, cross[layer]), (2, products)):
            expected = np.interp(bins[inside], data[:, 0], data[:, column])
            np.testing.assert_allclose(values[inside], expected, rtol=1e-6)


@pytest.mark.parametrize('sp', ['CO2', 'H2O'])
def test_a_layer_at_300_k_keeps_the_photolysis_of_the_room_temperature_file(state, sp):
    """At 300 K each photolysis branch has the cross section it has without `T_cross_sp`."""
    _, cross, photolysis = _cross_sections_at(state, sp, (300.0,), step=0.1)
    var = state[1]
    np.testing.assert_allclose(cross[0], var.cross[sp], rtol=1e-12)
    assert np.any(sum(branch[0] for branch in photolysis.values()) < 0.9 * cross[0])
    for branch, values in photolysis.items():
        assert np.any(values[0] > 0)
        np.testing.assert_allclose(values[0], var.cross_J[branch], rtol=1e-12)


def _measured(wavelength, cross):
    """Table of one temperature, as `make_bins_read_cross` reads it."""
    return np.array(list(zip(wavelength, cross)), dtype=[('lambda', float), ('cross', float)])


def test_a_gas_absorbs_nothing_beyond_its_files():
    """Cold gas has no absorption where only hot gas was measured, not a small number."""
    raw = {
        300: _measured([100, 200], [1e-20, 1e-20]),
        800: _measured([116.9, 230], [2e-22, 2e-22]),
    }
    cross = op.cross_at_temperature(
        raw, 'cross', np.array([220.0, 240.0]), np.array([300.0, 800.0])
    )
    assert cross[1, 0] == pytest.approx(2e-22, rel=1e-9, abs=0)
    np.testing.assert_array_equal([cross[0, 0], *cross[:, 1]], 0.0)


@pytest.mark.parametrize('wrong', [np.nan, -1e-22, np.inf])
def test_a_cross_section_that_is_missing_or_negative_is_refused(wrong):
    """A gap in a file must not turn into a gas that lets all light through."""
    raw = {
        300: _measured([100, 200], [1e-20, 1e-20]),
        500: _measured([100, 200], [1e-20, wrong]),
    }
    with pytest.raises(ValueError, match='500 K'):
        op.cross_at_temperature(raw, 'cross', np.array([150.0]), np.array([400.0]))


@pytest.mark.parametrize(
    'sp, wavelength, temperature, cold, warm',
    [
        ('CO2', 114.0, 180.0, 170, 300),  # the files for 195 and 230 K start above 114 nm
        ('CO2', 114.0, 195.0, 170, 300),
        ('CO2', 180.0, 182.5, 170, 195),  # both neighbours have data
        ('H2O', 150.0, 1540.0, 573, 1630),  # the file for 1540 K starts at 190 nm
    ],
)
def test_a_gap_in_one_file_is_bridged_by_the_nearest_files(
    state, sp, wavelength, temperature, cold, warm
):
    """Between the nearest temperatures with data, log(cross section) is linear in temperature."""
    bins, cross, _ = _cross_sections_at(state, sp, (temperature,))
    n = np.argmin(np.abs(bins - wavelength))
    low, high = (
        np.interp(bins[n], *_file_at(sp, measured)[:, :2].T) for measured in (cold, warm)
    )
    weight = (temperature - cold) / (warm - cold)
    assert cross[0, n] == pytest.approx(low ** (1 - weight) * high**weight, rel=1e-9, abs=0)
    assert abs(high / low - 1) > 0.05


def test_absorption_of_hot_gas_is_not_given_to_cold_gas(state):
    """At 228 nm CO2 has a value at 800 K and none at 300 K, where it does not absorb."""
    bins, cross, _ = _cross_sections_at(state, 'CO2', (200.0, 300.0, 750.0, 800.0))
    n = np.argmin(np.abs(bins - 228.0))
    assert np.all(cross[:3, n] < 1e-28)
    expected = np.interp(bins[n], *_file_at('CO2', 800)[:, :2].T)
    assert cross[3, n] == pytest.approx(expected, rel=1e-9, abs=0)
    assert cross[3, n] > 1e-23


def test_a_gas_without_warm_cross_sections_is_refused_by_name(state):
    """`T_cross_sp` needs files for other temperatures; CH4 has none."""
    cfg, var, atm, _ = state
    cfg.T_cross_sp = ['CH4']
    with pytest.raises(ValueError, match='CH4'):
        op.ReadRate(cfg).make_bins_read_cross(var, atm)


# ---------------------------------------------------------------------------
# Stopping criteria
# ---------------------------------------------------------------------------


def _integration(cfg):
    return op.Integration(op.Ros2(cfg), op.Output(cfg), cfg)


def _history(var, para, n, last_change=0.0):
    """Fill the stored history with n steps of a constant state, optionally changing the last."""
    para.count = n
    var.t_time = list(np.logspace(0, 8, n))
    var.t = var.t_time[-1]
    var.y_time = [var.y.copy() for _ in range(n)]
    var.y_time[-1] = var.y * (1.0 + last_change)
    var.ymix = var.y / var.y.sum(axis=1, keepdims=True)
    var.aflux_change = 0.0


class _CountingSolver(op.Ros2):
    """A solver whose steps change the composition and give a chosen loss; counts the light."""

    loss_so_far = 0.0

    def one_step(self, var, atm, para):
        var.ymix = np.roll(var.ymix, 1, axis=0)
        var.y = var.ymix * atm.n_0[:, None]
        var.atom_loss = dict.fromkeys(self.cfg.atom_list, self.loss_so_far)
        para.delta = self.cfg.rtol
        return var, para

    def compute_tau(self, var, atm):
        self.light_from.append(var.ymix.copy())

    def compute_flux(self, var, atm):
        pass

    compute_J = compute_flux


def _run_loop(state, steps, loss=0.0, **settings):
    """Run the integration loop for `steps` steps of `_CountingSolver`; returns the solver."""
    cfg, var, atm, para = state
    for key, value in settings.items():
        assert hasattr(cfg, key), key
        setattr(cfg, key, value)
    cfg.count_min, cfg.count_max, cfg.use_print_prog = 10**6, steps - 1, False
    para.start_time = 0.0
    solver = _CountingSolver(cfg)
    solver.loss_so_far, solver.light_from = loss, []
    solver.loop = op.Integration(solver, op.Output(cfg), cfg)
    solver.loop(var, atm, para, build_atm.Atm(cfg))
    assert (para.count, para.end_case) == (steps, 3)
    return solver


def test_light_and_layer_heights_belong_to_the_present_composition(state):
    """With the default options, light and heights are renewed in each step."""
    cfg, var, atm, para = state
    rng = np.random.default_rng(3)
    var.ymix = rng.dirichlet(np.ones(ni), NZ)
    var.y = var.ymix * atm.n_0[:, None]
    start = var.ymix.copy()
    solver = _run_loop(state, 4, use_photo=True)
    assert len(solver.light_from) == 4
    for step, ymix in enumerate(solver.light_from):
        np.testing.assert_allclose(ymix, np.roll(start, step, axis=0), rtol=1e-12)
    np.testing.assert_allclose(atm.mu, var.ymix @ atm.ms, rtol=1e-12)
    assert np.ptp(atm.mu) > 1.0  # [g mol-1]: old heights would show


@pytest.mark.parametrize(
    'loss, cuts',
    [(4e-4, 0), (6e-4, 1), (3e-3, 3)],
    ids=['below-the-first-limit', 'above-1-limit', 'above-3-limits'],
)
def test_the_tolerance_falls_once_for_each_limit_of_the_loss(state, loss, cuts):
    """Every tenth step cuts `rtol` by 0.75 while the loss is above 5e-4, 1e-3, 2e-3 and so on."""
    cfg = state[0]
    cfg.rtol = 0.25
    solver = _run_loop(state, 45, loss=loss)
    assert cfg.rtol == pytest.approx(0.25 * 0.75**cuts, rel=1e-12)
    assert solver.loop.loss_criteria == pytest.approx(5e-4 * 2**cuts, rel=1e-12)


def test_stop_reports_convergence(state):
    """A run whose abundances no longer change, after count_min steps, ends as converged."""
    cfg, var, atm, para = state
    _history(var, para, cfg.count_min + 10)
    assert _integration(cfg).stop(var, para, atm)
    assert para.end_case == 1
    assert var.longdy == 0.0


def test_stop_does_not_converge_while_abundances_change(state):
    """A 50% change over the convergence window is not steady state; the run continues."""
    cfg, var, atm, para = state
    _history(var, para, cfg.count_min + 10, last_change=0.5)
    assert not _integration(cfg).stop(var, para, atm)
    assert para.end_case == 0
    # longdy = max |dy| / n_0 / ymix = 0.5 * ysum / n_0, maximised over layers
    expected = 0.5 * np.max(var.y.sum(axis=1) / atm.n_0)
    assert var.longdy == pytest.approx(expected, rel=1e-12)


def test_stop_at_runtime_and_step_limits(state):
    """Exceeding runtime gives end_case 2; exceeding count_max gives end_case 3."""
    cfg, var, atm, para = state
    integ = _integration(cfg)
    para.start_time = 0.0

    var.t, para.count = 2.0 * cfg.runtime, 5  # too few steps to test convergence
    assert integ.stop(var, para, atm)
    assert para.end_case == 2

    para.end_case = 0
    var.t, para.count = 1.0, cfg.count_max + 1
    assert integ.stop(var, para, atm)
    assert para.end_case == 3


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------


def test_save_out_writes_pickle_and_plain(state):
    """The pickle round-trips the final abundances; the plain files are labelled text."""
    cfg, var, atm, para = state
    cfg.use_plot_evo = False
    cfg.use_plot_end = False
    cfg.save_type = ['pickle', 'plain']
    cfg.out_name = 'unit.pkl'  # a known extension is replaced, not doubled
    out = op.Output(cfg)
    var.y_time, var.t_time = [], []

    out.save_out(var, atm, para)

    pkl = os.path.join(cfg.output_dir, 'unit.pkl')
    with open(pkl, 'rb') as hdl:
        data = pickle.load(hdl)
    assert data['variable']['species'] == spec_list
    np.testing.assert_array_equal(data['variable']['ymix'], var.ymix)
    np.testing.assert_array_equal(data['atm']['Tco'], atm.Tco)

    for ext in ('.var', '.atm', '.par'):
        assert os.path.isfile(os.path.join(cfg.output_dir, 'unit' + ext))
    with open(os.path.join(cfg.output_dir, 'unit.var')) as hdl:
        assert hdl.readline().strip() == '# species'
    assert not os.path.exists(os.path.join(cfg.output_dir, 'unit.nc'))


def test_output_rejects_unknown_save_type(state):
    """An unknown output format is a configuration error, raised before the run starts."""
    cfg, var, atm, para = state
    cfg.save_type = 'hdf5'
    with pytest.raises(ValueError, match='Invalid save_type'):
        op.Output(cfg)


# ---------------------------------------------------------------------------
# Climate coupling
# ---------------------------------------------------------------------------


def _climate_setup(state):
    """The state with its Integration and atmosphere builder, as `run_vulcan` makes them."""
    cfg, var, atm, para = state
    return cfg, var, atm, para, _integration(cfg), build_atm.Atm(cfg)


def _isothermal_scaled(factor):
    """Climate hook that returns the present temperature times `factor`."""

    def hook(pco, tco, species, ymix):
        return ClimateUpdate(p=pco, tmp=tco * factor)

    return hook


def _rates_at(cfg, atm):
    """Rate coefficients from a fresh ReadRate on `atm`, as at the start of a run."""
    fresh = store.Variables(cfg)
    rate = op.ReadRate(cfg)
    rate.read_rate(fresh, atm)
    rate.rev_rate(fresh, atm)
    rate.remove_rate(fresh)
    return fresh.k


def test_identity_climate_update_changes_nothing(state):
    """A hook that returns VULCAN's own temperature leaves rates, densities and Kzz unchanged."""
    cfg, var, atm, para, integ, make_atm = _climate_setup(state)
    k_before = {i: np.copy(k) for i, k in var.k.items()}
    n0, kzz, ymix = atm.n_0.copy(), atm.Kzz.copy(), var.ymix.copy()

    d_tmp = integ.update_climate(_isothermal_scaled(1.0), var, atm, para, make_atm)

    assert d_tmp == 0.0
    np.testing.assert_allclose(atm.n_0, n0, rtol=1e-14)
    np.testing.assert_array_equal(atm.Kzz, kzz)
    np.testing.assert_array_equal(var.ymix, ymix)
    for i, k in k_before.items():
        np.testing.assert_allclose(var.k[i], k, rtol=1e-12, err_msg=f'reaction {i}')
    assert para.climate_dT == [0.0]


@pytest.mark.physics_invariant
def test_climate_update_recomputes_densities_and_rates_at_the_new_temperature(state):
    """After T rises by 30%, n_0 = p / (k_B T_new) and every rate equals a fresh set at T_new.

    The stale density p / (k_B T_old) is 30% higher, far outside the tolerance, and many
    rate coefficients change by more than 1%, so stale rates would fail the comparison.
    """
    cfg, var, atm, para, integ, make_atm = _climate_setup(state)
    t_old, n_old, ymix = atm.Tco.copy(), atm.n_0.copy(), var.ymix.copy()
    k_old = {i: np.copy(k) for i, k in var.k.items()}

    d_tmp = integ.update_climate(_isothermal_scaled(1.3), var, atm, para, make_atm)

    assert d_tmp == pytest.approx(0.3, rel=1e-12)
    np.testing.assert_allclose(atm.Tco, 1.3 * t_old, rtol=1e-12)
    np.testing.assert_allclose(atm.n_0, atm.pco / (kb * 1.3 * t_old), rtol=1e-12)
    assert np.all(np.abs(atm.n_0 / n_old - 1.0) > 0.2)
    np.testing.assert_allclose(var.ymix, ymix, rtol=1e-14)
    np.testing.assert_allclose(var.y, atm.n_0[:, None] * ymix, rtol=1e-12)

    k_fresh = _rates_at(cfg, atm)
    for i in k_fresh:
        np.testing.assert_allclose(var.k[i], k_fresh[i], rtol=1e-12, err_msg=f'reaction {i}')
    changed = [
        i for i in k_old if np.any(np.abs(k_fresh[i] - k_old[i]) > 0.01 * np.abs(k_old[i]))
    ]
    assert len(changed) > 10

    # at the reference layer the scale height is k_B T / (mu g_s), with unchanged mu and g_s
    i = atm.pref_indx
    hp_ref = kb * atm.Tco[i] / (atm.mu[i] / Navo * atm.gs)
    assert atm.Hp[i] == pytest.approx(hp_ref, rel=1e-12)


def test_a_climate_update_too_cold_for_the_viscosity_of_steam_changes_nothing(state):
    """The law for steam starts at 250 K: a colder climate is refused before any state changes."""
    cfg, var, atm, para, integ, make_atm = _climate_setup(state)
    cfg.atm_base, cfg.use_settling = 'H2O', True
    cfg.non_gas_sp = ['H2O']  # stands for the condensate, which the CHO network lacks
    atm.rho_p, atm.r_p = {'H2O': 1.0}, {'H2O': 1e-3}
    before = copy.deepcopy((vars(atm), var.y, var.k, var.atom_ini, var.atom_sum))

    def cold(pco, tco, species, ymix):
        return ClimateUpdate(p=pco, tmp=np.full(pco.size, 249.0))

    with pytest.raises(ValueError, match='250 K'):
        integ.update_climate(cold, var, atm, para, make_atm)
    np.testing.assert_equal((vars(atm), var.y, var.k, var.atom_ini, var.atom_sum), before)
    assert para.climate_dT == []
    cfg.non_gas_sp, cfg.use_moldiff = [], False  # no particle falls, so the cold is accepted
    integ.update_climate(cold, var, atm, para, make_atm)
    np.testing.assert_allclose(atm.Tco, 249.0, rtol=1e-12)


def _held_after_one_step(mixed_state, sat_mix=None, **settings):
    """Density of H2O before and after the second step, which holds the fixed layers.

    H2O is a gas with the saturation mixing ratio `sat_mix`, or it stands for a condensate, which
    the CHO network lacks, if `sat_mix` is None. Its mixing ratio rises from 1e-3 to 2e-3.
    """
    cfg, var, atm, para, _, make_atm = _climate_setup(mixed_state)
    water, hydrogen = spec_list.index('H2O'), spec_list.index('H2')
    if sat_mix is None:
        cfg.non_gas_sp = ['H2O']
        atm.gas_indx.remove(water)
    else:
        cfg.condense_sp, atm.sat_mix['H2O'] = ['H2O'], sat_mix
    cfg.use_condense, cfg.fix_species = True, ['H2O']
    cfg.fix_species_from_coldtrap_lev = True
    cfg.stop_conden_time, cfg.count_max = -1.0, 1
    cfg.atom_list = ['H', 'O']
    for name, value in settings.items():
        setattr(cfg, name, value)
    var.ymix[:] = 0.0
    var.ymix[:, water] = 1e-3 * np.linspace(1.0, 2.0, NZ)
    var.ymix[:, hydrogen] = 1.0 - var.ymix[:, water]
    var.y = atm.n_0[:, None] * var.ymix
    build_atm.InitialAbun(cfg).ele_sum(var)
    steps = []

    class Recorded(op.Ros2):
        def one_step(self, var, atm, para):
            before = var.y[:, water].copy()
            result = super().one_step(var, atm, para)
            steps.append((before, var.y[:, water].copy()))
            return result

    solver = Recorded(cfg)
    solver.naming_solver(para)
    para.start_time = 0.0
    op.Integration(solver, op.Output(cfg), cfg)(var, atm, para, make_atm)
    return atm, *steps[1]


@pytest.mark.parametrize(
    'sat_mix, held',
    [
        (1e-9 * (2.0 + np.abs(np.arange(NZ) - 5)), 5),  # least in layer 5
        (np.full(NZ, 1.5e-3), 5),  # the same everywhere, saturated from layer 5 up
        (np.full(NZ, 1.0), 0),  # nowhere saturated
        (None, NZ),  # a condensate
    ],
    ids=['minimum', 'plateau', 'unsaturated', 'condensate'],
)
def test_a_species_is_held_fixed_only_below_its_cold_trap(mixed_state, sat_mix, held):
    """`fix_species_from_coldtrap_lev` holds a gas below the trap and a condensate everywhere."""
    atm, before, after = _held_after_one_step(mixed_state, sat_mix)
    assert atm.conden_min_lev == {'H2O': held}
    np.testing.assert_allclose(after[:held], before[:held], rtol=1e-9)
    assert np.all(np.abs(after[held:] / before[held:] - 1) > 1e-6)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('gas', ['H2O', 'NH3'])
@pytest.mark.parametrize('dt', [1e5, 1e8])
def test_relaxation_does_not_move_the_cold_trap(state, monkeypatch, gas, dt):
    """A gas that relaxes to saturation is held below the layer with its least saturation ratio.

    Eddy mixing brings gas into that layer from both sides, so it is far above saturation before
    the relaxation. The fast relaxation puts every cloud layer at saturation, and a slow descent
    removes less than 0.01 % of the total density. Neither moves the trap. The recorded state is
    the relaxed one: gas at saturation, and the condensate with the excess.
    """
    cfg, var, atm, para, _, make_atm = _climate_setup(state)
    trap, vapour, solid = 5, spec_list.index('H2O'), spec_list.index('He')
    # H2O stands for NH3 too, and helium for the condensate, which the CHO network lacks
    names = {vapour: gas, solid: f'{gas}_l_s'}
    for module in (op, build_atm):
        renamed = [names.get(n, x) for n, x in enumerate(spec_list)]
        monkeypatch.setattr(module, 'species', renamed)
    atm.gas_indx.remove(solid)
    cfg.condense_sp, cfg.non_gas_sp, cfg.use_relax = [gas], [f'{gas}_l_s'], [gas]
    cfg.use_condense, cfg.fix_species = True, [gas, f'{gas}_l_s']
    cfg.fix_species_from_coldtrap_lev = True
    cfg.stop_conden_time, cfg.count_max = -1.0, 0
    cfg.atom_list = ['H']
    saturation = 1e-5 * (1.0 + (np.arange(NZ) - trap) ** 2.0)
    atm.sat_mix[gas], atm.sat_p[gas] = saturation, saturation * atm.pco
    atm.r_p, atm.rho_p = {f'{gas}_l_s': 1e-6}, {f'{gas}_l_s': 1.0}
    atm.vz[:] = -5e3 / dt  # [cm s-1], 50 m in the step
    var.k = {i: np.zeros(NZ) for i in range(1, nr + 1)}
    var.ymix[:] = 0.0
    var.ymix[:, vapour], var.ymix[:, spec_list.index('H2')] = saturation, 1.0 - saturation
    var.ymix[trap, vapour] *= 0.99  # the state before the step is not the one that counts
    var.y, var.dt = atm.n_0[:, None] * var.ymix, dt
    build_atm.InitialAbun(cfg).ele_sum(var)
    solver, para.start_time = op.Ros2(cfg), 0.0
    solver.naming_solver(para)
    op.Integration(solver, op.Output(cfg), cfg)(var, atm, para, make_atm)
    assert var.t == dt
    assert atm.conden_min_lev == {gas: trap, f'{gas}_l_s': NZ}
    recorded = var.fix_y[gas][1 : trap + 1] / atm.n_0[1 : trap + 1]
    np.testing.assert_allclose(recorded, saturation[1 : trap + 1], rtol=1e-3)
    assert var.fix_y[f'{gas}_l_s'][trap] > saturation[trap] * atm.n_0[trap]


@pytest.mark.physics_invariant
@pytest.mark.parametrize('gas', ['H2O', 'NH3'])
def test_a_condensate_evaporates_no_further_than_saturation(state, monkeypatch, gas):
    """A layer just below saturation reaches it in a long step, and not a multiple of it.

    With D m / (rho r^2) (n_sat - n) as the rate, an explicit step of 1e7 s gives far more gas. The
    condensate that is there sets the other limit, and gas and condensate together stay constant.
    """
    cfg, var, atm, _, integ, _ = _climate_setup(state)
    vapour, solid = spec_list.index('H2O'), spec_list.index('He')  # stand-ins, as above
    names = {vapour: gas, solid: f'{gas}_l_s'}
    monkeypatch.setattr(op, 'species', [names.get(n, x) for n, x in enumerate(spec_list)])
    atm.gas_indx.remove(solid)
    atm.r_p, atm.rho_p = {f'{gas}_l_s': 1e-4}, {f'{gas}_l_s': 1.0}
    saturation, cfg.humidity = 1e-5, 0.5
    atm.sat_p[gas] = saturation * atm.pco / {'H2O': cfg.humidity, 'NH3': 1.0}[gas]
    before = np.zeros_like(var.ymix)
    before[:, vapour] = 0.95 * saturation
    before[:, spec_list.index('H2')] = 1.0 - before[:, vapour]
    before[:, solid] = np.where(np.arange(NZ) < 5, 1e-2, 1e-7)  # much ice, or too little
    relax = getattr(integ, f'{gas.lower()}_conden_evap_relax')
    rate = atm.Dzz[0, vapour] * {'H2O': 18.016, 'NH3': 17.031}[gas] / Navo / 1e-4**2
    rate *= 0.05 * saturation * atm.n_0[0]  # [s-1] in the lowest layer
    missing = 0.05 * saturation
    for dt, gained in [
        (1e7, missing),
        (1.0 / rate, missing / 2.0),
        (1e-6 / rate, 1e-6 * missing),
    ]:
        var.ymix, var.y, var.dt = before.copy(), before * atm.n_0[:, None], dt
        relax(var, atm)
        change = var.ymix - before
        assert change[0, vapour] == pytest.approx(gained, rel=1e-3)
        ratio = var.ymix[:, vapour] / var.ymix[:, atm.gas_indx].sum(axis=1)
        assert np.all(ratio <= saturation * (1.0 + 1e-12))
        np.testing.assert_allclose(change[:, solid], -change[:, vapour], atol=1e-17)
        assert np.all(var.ymix[:, solid] >= 0.0)
    var.ymix, var.y, var.dt = before.copy(), before * atm.n_0[:, None], 1e12
    relax(var, atm)
    np.testing.assert_allclose(var.ymix[5:, vapour], 0.96 * saturation, rtol=1e-6)


def _relaxed_gas(state, monkeypatch, *gases):
    """Atmosphere, state and Integration with stand-ins for each gas and its condensate.

    The CHO network lacks NH3 and the condensates: H2O stands for the first gas and helium for
    its condensate, CO2 and CO for those of a second one. The condensates are not in the gas.
    """
    _, var, atm, _, integ, _ = _climate_setup(state)
    pairs = [('H2O', 'He'), ('CO2', 'CO')][: len(gases)]
    names = {gas: new for (gas, _), new in zip(pairs, gases)}
    names |= {solid: f'{new}_l_s' for (_, solid), new in zip(pairs, gases)}
    monkeypatch.setattr(op, 'species', [names.get(x, x) for x in spec_list])
    for _, solid in pairs:
        atm.gas_indx.remove(spec_list.index(solid))
    atm.r_p = {f'{gas}_l_s': 1e-4 for gas in gases}
    atm.rho_p = {f'{gas}_l_s': 1.0 for gas in gases}
    var.ymix[:] = 0.0
    return var, atm, integ, [spec_list.index(x) for pair in pairs for x in pair]


@pytest.mark.physics_invariant
@pytest.mark.parametrize('gas, mass', [('H2O', 18.016), ('NH3', 17.031)])
@pytest.mark.parametrize('total', [0.98, 1.02])
def test_relaxation_follows_the_mixing_ratio_out_of_hydrostatic_balance(
    state, monkeypatch, gas, mass, total
):
    """The gas nears its saturation mixing ratio when the densities sum to 2 % more or less.

    The solver step changes the total density, and the balance is restored after the relaxation.
    A layer within 2 % of saturation then has a density on the other side of the saturation
    density. The implicit step with a = dt D m / (rho r^2) n_0 |x - s| changes x by
    (s - x) a / (1 + a), and by no more than the condensate that is there.
    """
    var, atm, integ, (vapour, solid) = _relaxed_gas(state, monkeypatch, gas)
    # least at the top: NH3 can condense in all layers
    saturation = 1e-5 * (1.0 - 1e-3 * np.arange(NZ))
    atm.sat_p[gas] = saturation * atm.pco
    before = var.ymix.copy()
    before[:, vapour] = saturation * np.tile([0.5, 0.99, 1.0, 1.01, 2.0], 2)
    before[:, spec_list.index('H2')] = 1.0 - before[:, vapour]
    before[:5, solid] = 1e-3  # much ice; above it too little, or none
    before[5, solid] = 0.1 * saturation[5]
    missing = saturation - before[:, vapour]
    diffusion = np.insert(atm.Dzz[:, vapour], 0, atm.Dzz[0, vapour])
    rate = diffusion * mass / Navo / 1e-4**2 * atm.n_0 * np.abs(missing)  # [s-1]
    for dt in (1.0 / rate[0], 1e15):
        var.ymix, var.y, var.dt = before.copy(), before * total * atm.n_0[:, None], dt
        with np.errstate(divide='raise', invalid='raise'):
            getattr(integ, f'{gas.lower()}_conden_evap_relax')(var, atm)
        gain = np.minimum(missing * dt * rate / (1.0 + dt * rate), before[:, solid])
        for change in (var.ymix - before)[:, [vapour, solid]].T * [[1], [-1]]:
            np.testing.assert_allclose(change, gain, rtol=1e-4, atol=1e-15)
        assert np.all(var.ymix[:, solid] >= 0.0)
    np.testing.assert_allclose(
        var.ymix[[0, 1, 3, 4], vapour], saturation[[0, 1, 3, 4]], rtol=1e-4
    )


@pytest.mark.physics_invariant
@pytest.mark.parametrize('gas', ['H2O', 'NH3'])
def test_relaxation_next_to_saturation_moves_no_gas_the_wrong_way(state, monkeypatch, gas):
    """Round-off makes no negative condensate just above saturation, and no condensate below it."""
    var, atm, integ, (vapour, solid) = _relaxed_gas(state, monkeypatch, gas)
    # least at the top: NH3 can condense in all layers
    atm.sat_p[gas] = 1e-5 * atm.pco * (1.0 - 1e-3 * np.arange(NZ))
    x = atm.sat_p[gas] / kb / atm.Tco / atm.n_0 * (1.0 + 2.3e-16 * np.arange(1, NZ + 1))
    for dt in np.geomspace(1e-15, 1e15, 60):
        var.ymix[:, vapour], var.ymix[:, solid] = x, 0.0
        var.ymix[:, spec_list.index('H2')] = 1.0 - x
        var.y, var.dt = var.ymix * atm.n_0[:, None], dt
        getattr(integ, f'{gas.lower()}_conden_evap_relax')(var, atm)
        assert np.all(var.ymix[:, solid] >= 0.0)
        assert np.all(var.ymix[:, vapour] <= x)
        dry = 0.9 * np.linspace(0.1, 1.0, NZ) * 1e-5
        var.ymix[:, vapour], var.ymix[:, solid] = dry, 0.0
        var.ymix[:, spec_list.index('H2')] = 1.0 - dry
        var.y = var.ymix * atm.n_0[:, None]
        getattr(integ, f'{gas.lower()}_conden_evap_relax')(var, atm)
        assert np.all(var.ymix[:, solid] == 0.0)


@pytest.mark.physics_invariant
def test_two_relaxed_gases_keep_the_molecules_of_each_other(state, monkeypatch):
    """Water that condenses raises the mixing ratio of NH3, and no molecule gets lost.

    H2O falls from 0.5 to 0.1, so NH3 rises from 0.06 to 0.108, above its saturation of 0.08.
    """
    var, atm, integ, (water, ice, ammonia, frost) = _relaxed_gas(
        state, monkeypatch, 'H2O', 'NH3'
    )
    atm.sat_p.update(H2O=0.1 * atm.pco, NH3=0.08 * atm.pco * (1.0 - 1e-6 * np.arange(NZ)))
    hydrogen = spec_list.index('H2')
    var.ymix[:, [water, ammonia, frost, hydrogen]] = 0.5, 0.06, 0.02, 0.44
    var.y, var.dt = var.ymix * atm.n_0[:, None], 1e15
    before = var.y.copy()
    integ.h2o_conden_evap_relax(var, atm)
    gas = var.y[:, atm.gas_indx].sum(axis=1)
    integ.nh3_conden_evap_relax(var, atm)
    np.testing.assert_allclose(var.y[:, hydrogen], before[:, hydrogen], rtol=1e-12)
    for group in ([water, ice], [ammonia, frost]):
        np.testing.assert_allclose(
            var.y[:, group].sum(axis=1), before[:, group].sum(axis=1), rtol=1e-12
        )
    np.testing.assert_allclose(before[:, ammonia] / gas, 0.108, rtol=1e-4)
    left = var.y[:, atm.gas_indx].sum(axis=1)
    np.testing.assert_allclose(var.y[:, ammonia] / left, 0.08, rtol=1e-4)
    assert np.all(var.y[:, frost] > before[:, frost])
    assert np.all(var.y[:, water] / left > 0.102)  # NH3 left the gas after the water relaxed
    for _ in range(2):
        integ.h2o_conden_evap_relax(var, atm)
        integ.nh3_conden_evap_relax(var, atm)
    left = var.y[:, atm.gas_indx].sum(axis=1)
    np.testing.assert_allclose(var.y[:, water] / left, 0.1, rtol=1e-4)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('gas, mass', [('H2O', 18.016), ('NH3', 17.031)])
@pytest.mark.parametrize('saturation', [1e-12, 1e-3, 0.3, 0.9, 1.2, 2.0])
def test_a_main_gas_relaxes_to_saturation(state, monkeypatch, gas, mass, saturation):
    """A gas that leaves makes the rest of the layer richer, and a long step ends at saturation.

    With c the part of the gas that condenses, the mixing ratio becomes X = (x - c) / (1 - c). The
    implicit step is c = a (X - s), with a = dt D m / (rho r^2) n_0 |x - s|. A gas can also be so
    warm that s is above 1; then all of the condensate evaporates in a long step. At 1e-12 the gas
    that is left is far below the round-off of the gas that was there.
    """
    var, atm, integ, (vapour, solid) = _relaxed_gas(state, monkeypatch, gas)
    # least at the top: NH3 can condense in all layers
    s = saturation * (1.0 - 1e-3 * np.arange(NZ))
    atm.sat_p[gas] = s * atm.pco
    x = np.array([0.02, 0.2, 0.5, 0.8, 0.95, 0.99, 0.999, 0.9999, 0.35, 0.05])
    ice = 50.0
    diffusion = np.insert(atm.Dzz[:, vapour], 0, atm.Dzz[0, vapour])
    speed = diffusion * mass / Navo / 1e-4**2 * atm.n_0 * np.abs(x - s)  # [s-1]
    for layer in range(NZ):
        # with the last a the linear term of the equation for c is 0 where s is above 1
        for a in (1e-6, 0.5, 1.0, 30.0, 1e15, 1.0 / abs(s[layer] - 1.0)):
            var.ymix[:] = 0.0
            var.ymix[:, vapour], var.ymix[:, solid] = x, ice
            var.ymix[:, spec_list.index('H2')] = 1.0 - x
            var.y, var.dt = var.ymix * atm.n_0[:, None], a / speed[layer]
            getattr(integ, f'{gas.lower()}_conden_evap_relax')(var, atm)
            left = var.ymix[layer, vapour]
            c, after = x[layer] - left, left / (1.0 - x[layer] + left)
            assert var.ymix[layer, solid] - ice == pytest.approx(c, rel=1e-9, abs=1e-13)
            if var.ymix[layer, solid] == 0.0:
                assert ice < a * (s[layer] - after)
            else:  # the round-off of the density differences is a few 1e-16
                assert after == pytest.approx(s[layer] + c / a, rel=1e-6, abs=5e-16)
            assert left > 0.0


@pytest.mark.physics_invariant
@pytest.mark.parametrize('top', [NZ, 4, 0])
def test_a_held_gas_keeps_its_density_in_the_balance(state, monkeypatch, top):
    """The other gases and the free particles fill the layer up to n_0, and keep their ratios."""
    var, atm, integ, (water, ice) = _relaxed_gas(state, monkeypatch, 'H2O')
    integ.cfg.fix_species, para = ['H2O'], store.Parameters(integ.cfg)
    para.fix_species_start = True
    dry = [spec_list.index(sp) for sp in ('H2', 'CO2')]
    var.y = np.zeros_like(var.y)
    var.y[:, [water, ice, *dry]] = np.array([0.6, 2.0, 0.5, 0.1]) * atm.n_0[:, None]
    before, held = var.y.copy(), np.arange(NZ) < top
    atm.fix_sp_indx['H2O'] = np.arange(water, water + len(spec_list) * top, len(spec_list))
    integ.balance_gas(var, atm, para)
    np.testing.assert_allclose(var.y[:, atm.gas_indx].sum(axis=1), atm.n_0, rtol=1e-12)
    np.testing.assert_allclose(var.ymix, var.y / atm.n_0[:, None], rtol=1e-12)
    np.testing.assert_allclose(
        var.y[:, water] / before[:, water], np.where(held, 1.0, 1.0 / 1.2), rtol=1e-12
    )
    for i in (ice, *dry):
        np.testing.assert_allclose(
            var.y[:, i] / before[:, i], np.where(held, 0.4 / 0.6, 1.0 / 1.2), rtol=1e-12
        )


@pytest.mark.physics_invariant
@pytest.mark.parametrize('gases', [['H2O'], ['H2O', 'NH3']])
def test_pure_steam_condenses_at_a_finite_rate_and_then_stops_the_run(
    state, monkeypatch, gases
):
    """The mixing ratio stays 1, so the rate stays a (1 - s) until no gas is left.

    A layer without a gas has no hydrostatic balance, so the run ends with an error, also when
    NH3 relaxes after the last water.
    """
    var, atm, integ, (vapour, solid, *_) = _relaxed_gas(state, monkeypatch, *gases)
    atm.sat_p['NH3'] = 0.1 * atm.pco
    atm.sat_p['H2O'] = 0.6 * atm.pco
    rate = atm.Dzz[0, vapour] * 18.016 / Navo / 1e-4**2 * atm.n_0[0] * 0.4  # [s-1]
    for a, condensed in ((0.1, 0.04), (2.5, 1.0), (1e6, 1.0)):
        var.ymix[:] = 0.0
        var.ymix[:, vapour] = 1.0
        var.y, var.dt = var.ymix * atm.n_0[:, None], a / rate
        integ.h2o_conden_evap_relax(var, atm)
        assert var.ymix[0, solid] == pytest.approx(condensed, rel=1e-7)
    if 'NH3' in gases:
        with np.errstate(divide='raise', invalid='raise'):
            integ.nh3_conden_evap_relax(var, atm)
    with pytest.raises(ValueError, match='layer 0 has no gas left'):
        integ.balance_gas(var, atm, store.Parameters(integ.cfg))


@pytest.mark.physics_invariant
def test_pure_steam_that_just_condenses_leaves_nothing(state, monkeypatch):
    """With a (1 - s) = 1 in every bit both roots of the equation for the vapour left are 0."""
    var, atm, integ, (vapour, solid) = _relaxed_gas(state, monkeypatch, 'H2O')
    atm.n_0 = np.full(NZ, 2.0**60)  # [cm-3]
    monkeypatch.setattr(integ, '_excess', lambda atm, gas, density: density - 0.5 * atm.n_0)
    monkeypatch.setattr(integ, '_growth', lambda atm, gas, ice: 1.0 / atm.n_0)
    var.ymix[:, vapour] = 1.0
    var.y, var.dt = var.ymix * atm.n_0[:, None], 4.0  # a = 2
    integ._relax(var, atm, 'H2O', NZ)
    np.testing.assert_array_equal(var.ymix[:, vapour], 0.0)
    np.testing.assert_array_equal(var.ymix[:, solid], 1.0)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('free, particles', [(0.0, 0.0), (0.1, 3e5)])
def test_a_layer_of_held_gas_needs_free_gas_to_fill_it(state, monkeypatch, free, particles):
    """0.6 of held water and no free gas stop the run, and so do particles that pass 1e6 times
    the gas when 0.1 of free gas swells to 0.4."""
    var, atm, integ, (water, ice) = _relaxed_gas(state, monkeypatch, 'H2O')
    integ.cfg.fix_species, para = ['H2O'], store.Parameters(integ.cfg)
    para.fix_species_start = True
    atm.fix_sp_indx['H2O'] = np.arange(water, var.y.size, len(spec_list))
    var.y = np.zeros_like(var.y)
    var.y[:, [water, spec_list.index('H2'), ice]] = 0.6, 0.4, 0.0
    var.y *= atm.n_0[:, None]
    integ.balance_gas(var, atm, para)
    np.testing.assert_allclose(var.y[:, water] / atm.n_0, 0.6, rtol=1e-12)
    pure = np.array([1.0, 0.0, 0.5]) * atm.n_0[1]  # held steam alone is balanced, with its ice
    var.y[1, [water, spec_list.index('H2'), ice]] = pure
    integ.balance_gas(var, atm, para)
    np.testing.assert_allclose(var.y[1, [water, ice]], pure[[0, 2]], rtol=1e-12)
    var.y[2, [spec_list.index('H2'), ice]] = np.array([free, particles]) * atm.n_0[2]
    with pytest.raises(ValueError, match='layer 2 has no gas left'):
        integ.balance_gas(var, atm, para)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('held, balanced', [(1.0 + 4e-16, True), (1.00001, False)])
def test_held_gas_that_fills_a_layer_leaves_no_negative_gas(state, monkeypatch, held, balanced):
    """Held water with the density of its layer, up to round-off, leaves no room for other gas;
    0.001 % more than this density stops the run."""
    var, atm, integ, (water, ice) = _relaxed_gas(state, monkeypatch, 'H2O')
    integ.cfg.fix_species, para = ['H2O'], store.Parameters(integ.cfg)
    para.fix_species_start = True
    atm.fix_sp_indx['H2O'] = np.arange(water, var.y.size, len(spec_list))
    var.y = np.zeros_like(var.y)
    var.y[:, [water, spec_list.index('H2'), ice]] = held, 1e-3, 1e-3
    var.y *= atm.n_0[:, None]
    if balanced:
        integ.balance_gas(var, atm, para)
        assert np.all(var.y >= 0.0)
        np.testing.assert_allclose(var.y[:, water], held * atm.n_0, rtol=1e-12)
    else:
        with pytest.raises(ValueError, match='layer 0 has no gas left'):
            integ.balance_gas(var, atm, para)


@pytest.mark.physics_invariant
def test_a_layer_needs_a_millionth_of_its_molecules_as_gas(state, monkeypatch):
    """A layer with 0.99e6 particles for each gas molecule gets n_0, one with 1.01e6 stops the run."""
    var, atm, integ, (_, ice) = _relaxed_gas(state, monkeypatch, 'H2O')
    para, gas = store.Parameters(integ.cfg), atm.n_0[3] / 1e6
    for share in (0.99e6, 1.01e6):
        var.y = np.zeros_like(var.y)
        var.y[:, spec_list.index('H2')] = atm.n_0
        var.y[3, [spec_list.index('H2'), ice]] = gas, share * gas
        if share > 1e6:
            with pytest.raises(ValueError, match='layer 3 has no gas left'):
                integ.balance_gas(var, atm, para)
        else:
            integ.balance_gas(var, atm, para)
            np.testing.assert_allclose(var.y[:, atm.gas_indx].sum(axis=1), atm.n_0, rtol=1e-12)
            assert var.y[3, ice] == pytest.approx(share * atm.n_0[3], rel=1e-12)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('gas, highest', [('H2O', NZ - 1), ('NH3', 4)])
def test_ammonia_condenses_only_up_to_its_least_saturation_ratio(
    state, monkeypatch, gas, highest
):
    """Above layer 4, where the ratio is least, NH3 keeps its excess; H2O condenses in all layers.

    The condensate evaporates in all layers.
    """
    var, atm, integ, (vapour, solid) = _relaxed_gas(state, monkeypatch, gas)
    saturation = 1e-5 * (1.0 + (np.arange(NZ) - 4.0) ** 2)
    atm.sat_p[gas] = saturation * atm.pco
    condenses = np.arange(NZ) <= highest
    for start, expected in ((2.0, np.where(condenses, 1.0, 2.0)), (0.5, np.ones(NZ))):
        var.ymix[:, vapour], var.ymix[:, solid] = start * saturation, 1e-2
        var.ymix[:, spec_list.index('H2')] = 1.0 - start * saturation
        var.y, var.dt = var.ymix * atm.n_0[:, None], 1e15
        getattr(integ, f'{gas.lower()}_conden_evap_relax')(var, atm)
        ratio = var.ymix[:, vapour] / var.ymix[:, atm.gas_indx].sum(axis=1)
        np.testing.assert_allclose(ratio / saturation, expected, rtol=1e-4)
        both = var.ymix[:, vapour] + var.ymix[:, solid]
        np.testing.assert_allclose(both, start * saturation + 1e-2, rtol=1e-12)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('relaxed', [[], ['H2O']])
@pytest.mark.parametrize('total', [0.98, 1.0, 1.02])
def test_the_cold_trap_comes_from_the_mixing_ratio_of_the_step(
    state, monkeypatch, total, relaxed
):
    """The trap is the saturated layer with the least ratio, also when the densities sum to 2 % off.

    Layer 5 has the least saturation ratio but is 1 % below it. Layer 6 has the next one and is
    1 % above it. A fast relaxation puts all layers at saturation to round-off, which must not
    decide. Then the layer shrinks until its gas has the hydrostatic density: the dry gas shows
    the factor, and all water molecules follow it, those in the ice too. The held water and the
    mean molar mass belong to the result.
    """
    _, _, _, (water, ice) = _relaxed_gas(state, monkeypatch, 'H2O')
    monkeypatch.setattr(build_atm, 'species', op.species)
    cfg, var, atm, para = state
    saturation = 1e-5 * (1.0 + (np.arange(NZ) - 5.4) ** 2)
    atm.sat_mix['H2O'], atm.sat_p['H2O'] = saturation, saturation * atm.pco
    cfg.use_condense, cfg.condense_sp, cfg.fix_species = True, ['H2O'], ['H2O']
    cfg.fix_species_from_coldtrap_lev, cfg.use_relax = True, relaxed
    cfg.non_gas_sp, cfg.atom_list = ['H2O_l_s'], ['H']
    cfg.stop_conden_time, cfg.count_max = -1.0, 1
    cfg.update_frq, para.count = 1000, 1  # a step that condenses always updates the heights

    class Shifted(op.Ros2):
        def one_step(self, var, atm, para):
            """Give a state whose densities sum to `total` times n_0."""
            var.ymix[:, water] = saturation * np.where(np.arange(NZ) == 5, 0.99, 1.01)
            var.ymix[:, spec_list.index('H2')] = 1.0 - var.ymix[:, water]
            var.ymix[:, ice] = 1e-3
            var.y, var.dt = total * atm.n_0[:, None] * var.ymix, 1e15
            self.after_step = var.y.copy()
            return var, para

    var.ymix[:, spec_list.index('H2')] = 1.0
    var.y = atm.n_0[:, None] * var.ymix
    build_atm.InitialAbun(cfg).ele_sum(var)
    solver, para.start_time = Shifted(cfg), 0.0
    op.Integration(solver, op.Output(cfg), cfg)(var, atm, para, build_atm.Atm(cfg))
    assert atm.conden_min_lev == {'H2O': 6}
    np.testing.assert_array_equal(np.flatnonzero(~atm.conden_status), [5])
    np.testing.assert_allclose(var.y[:, atm.gas_indx].sum(axis=1), atm.n_0, rtol=1e-12)
    np.testing.assert_allclose(var.ymix, var.y / atm.n_0[:, None], rtol=1e-12)
    dry = spec_list.index('H2')
    shrinks = var.y[:, dry] / solver.after_step[:, dry]
    molecules = solver.after_step[:, [water, ice]].sum(axis=1)
    np.testing.assert_allclose(
        var.y[:, [water, ice]].sum(axis=1), shrinks * molecules, rtol=1e-10
    )
    np.testing.assert_array_equal(var.fix_y['H2O'], var.y[:, water])
    # the gas also carries the weight of the ice
    molar_mass = var.ymix[:, [water, ice, dry]] @ [18.016, 18.016, 2.016]  # [g/mol]
    np.testing.assert_allclose(atm.mu, molar_mass, rtol=1e-10)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('relaxed', [[], ['H2O'], ['NH3'], ['H2O', 'NH3']])
@pytest.mark.parametrize(
    'reaction, mass',
    [
        ('H2O -> H2O_l_s', 2 * 1.008 + 16.0),
        ('NH3 -> NH3_l_s', 14.007 + 3 * 1.008),
        ('H2SO4 -> H2SO4_l', 2 * 1.008 + 32.06 + 4 * 16.0),
        ('S2 -> S2_l_s', 2 * 32.06),
        ('S8 -> S8_l_s', 8 * 32.06),
        ('C -> C_s', 12.011),
    ],
)
def test_particles_grow_by_the_formula_unless_their_gas_is_relaxed(
    state, monkeypatch, reaction, mass, relaxed
):
    """The rate is D m / (rho r^2) (n - n_sat), with m the sum of the atomic masses [g/mol]."""
    cfg, var, atm, _, integ, _ = _climate_setup(state)
    gas = spec_list.index('H2O')  # stands for the other gases, which the CHO network lacks
    sp, condensate = reaction.split(' -> ')
    monkeypatch.setattr(op, 'species', [sp if n == gas else x for n, x in enumerate(spec_list)])
    cfg.condense_sp, cfg.use_relax = [sp], relaxed
    var.conden_re_list, var.Rf[1] = [1], reaction.replace(' -> ', '  ->\t')
    atm.rho_p, atm.r_p = {condensate: 1.8}, {condensate: 1e-3}
    var.y[:, gas] = 1e-3 * atm.n_0
    saturated = 1e-3 * atm.n_0 * np.where(np.arange(NZ) < 4, 0.5, 2.0)  # [cm-3]
    atm.sat_p[sp] = saturated * kb * atm.Tco
    integ.conden(var, atm)
    diffusion = np.append(atm.Dzz[0, gas], atm.Dzz[:, gas])
    growth = diffusion * mass / Navo / (1.8 * 1e-3**2) * (var.y[:, gas] - saturated)
    if sp in relaxed:
        growth[:] = 0.0
    np.testing.assert_allclose(var.k[1], np.maximum(growth, 0.0), rtol=1e-9)
    np.testing.assert_allclose(var.k[2], np.maximum(-growth, 0.0), rtol=1e-9)
    both = {i: var.k[i].copy() for i in (1, 2)}
    for cfg.remove_list in ([1], [2], [1, 2]):
        integ.conden(var, atm)
        for i, rate in both.items():
            np.testing.assert_array_equal(var.k[i], 0 if i in cfg.remove_list else rate)
    assert build_atm.compo['mass'][build_atm.compo_row.index(condensate)] == pytest.approx(mass)


@pytest.mark.parametrize(
    'settings, match',
    [
        (dict(condense_sp=['H2O', 'NH3']), "condense_sp has 'NH3'"),
        (dict(r_p={}), "r_p of 'H2O_l_s'"),
        (dict(rho_p={'H2O_l_s': 0.0}), "rho_p of 'H2O_l_s'"),
        (dict(r_p={'H2O_l_s': np.nan}), "r_p of 'H2O_l_s'"),
        (dict(rho_p={'H2O_l_s': True}), "rho_p of 'H2O_l_s'"),
        (dict(condense_sp=[], use_settling=True, r_p={}), "r_p of 'H2O_l_s'"),
        (dict(condense_sp=[], r_p={}), None),
        (dict(use_condense=False, condense_sp=['NH3']), None),
        (dict(use_condense=False, use_settling=True, r_p={}), "r_p of 'H2O_l_s'"),
        (dict(use_condense=False, use_settling=True, condense_sp=['NH3']), None),
        (dict(use_condense=False, non_gas_sp=['typo']), None),
        (dict(non_gas_sp=['H2O_l_s', 'H2O']), "'H2O' is in both condense_sp and non_gas_sp"),
        (dict(non_gas_sp=['H2O_l_s', 'typo']), "non_gas_sp has 'typo'"),
        (dict(non_gas_sp=[]), "'H2O_l_s' forms but is not in non_gas_sp"),
        (dict(use_relax=['NH3']), "'NH3_l_s' forms but is not in non_gas_sp"),
        (dict(non_gas_sp=('H2O_l_s',), use_settling=True), None),
        ({}, None),
    ],
)
def test_a_condensate_needs_a_size_and_a_density(state, monkeypatch, settings, match):
    """A gas outside the network or a particle without data stops the run with its name."""
    monkeypatch.setattr(op, 'species', [*spec_list, 'H2O_l_s'])
    cfg, var, *_ = state
    cfg.use_condense, cfg.condense_sp, cfg.non_gas_sp = True, ['H2O'], ['H2O_l_s']
    cfg.r_p, cfg.rho_p = {'H2O_l_s': 1e-3}, {'H2O_l_s': 1.0}
    var.conden_re_list, var.Rf[1] = [1], 'H2O -> H2O_l_s'
    for key, value in settings.items():
        setattr(cfg, key, value)
    if match is None:
        assert op.check_condensates(cfg, var) is None
    else:
        with pytest.raises(ValueError, match=match):
            op.check_condensates(cfg, var)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('heating', [None, 1.0, 1.02])
@pytest.mark.parametrize('start, stop', [(0.0, 1e9), (1.5, 1e9), (0.0, 1.5)])
def test_each_step_has_the_condensation_rates_of_its_start(
    state, monkeypatch, heating, start, stop
):
    """Each step of 1 s gets the growth rate of the gas, the temperature and the time it starts from.

    A step takes a tenth of the water, which the hydrostatic balance then changes. The rates are 0
    before `start_conden_time` and in the steps that hold water.
    A climate that keeps the temperature changes nothing; one that heats changes D and n_sat.
    """
    cfg, var, atm, para, integ, make_atm = _climate_setup(state)
    warm = np.full(NZ, 450.0)  # [K]
    integ.update_climate(lambda p, *_: ClimateUpdate(p, warm), var, atm, para, make_atm)
    water, ice = spec_list.index('H2O'), 'H2O_l_s'
    refresh = op.Integration._refresh_rates

    def with_ice(integ, var, atm):
        """Refresh all rates; the network of the tests has no ice, so reaction 1 makes it."""
        refresh(integ, var, atm)
        var.conden_re_list, var.Rf[1] = [1], f'H2O -> {ice}'

    monkeypatch.setattr(op.Integration, '_refresh_rates', with_ice)
    var.conden_re_list, var.Rf[1] = [1], f'H2O -> {ice}'
    var.k[1], var.k[2] = np.zeros(NZ), np.zeros(NZ)
    cfg.use_condense, cfg.condense_sp, cfg.fix_species = True, ['H2O'], ['H2O']
    cfg.start_conden_time, cfg.stop_conden_time, cfg.count_max = start, stop, 3
    atm.fix_sp_indx['H2O'] = np.arange(water, var.y.size, len(spec_list))
    cfg.agni_call_frq = 1 if heating else 0
    atm.rho_p, atm.r_p = {ice: 1.0}, {ice: 1e-3}
    var.ymix[:, water] = 0.3
    var.ymix /= var.ymix.sum(axis=1, keepdims=True)
    var.y = var.ymix * atm.n_0[:, None]
    steps = []

    class Step(op.Ros2):
        def one_step(self, var, atm, para):
            """Compare the rates, then take a tenth of the water."""
            held = para.fix_species_start
            saturated = atm.sat_p['H2O'] / kb / atm.Tco
            diffusion = np.append(atm.Dzz[0, water], atm.Dzz[:, water])
            rate = diffusion * 18.016 / Navo / 1e-3**2 * (var.y[:, water] - saturated)
            expected = rate * (var.t >= start and not held)
            steps.append((held, expected))
            np.testing.assert_allclose(var.k[1], np.maximum(expected, 0.0), rtol=1e-9)
            np.testing.assert_allclose(var.k[2], np.maximum(-expected, 0.0), rtol=1e-9)
            var.y[:, water] *= 0.9
            var.ymix, var.dt = var.y / var.y.sum(axis=1, keepdims=True), 1.0
            return var, para

    make_atm.sp_sat(atm)
    solver, para.start_time = Step(cfg), 0.0
    climate = _isothermal_scaled(heating) if heating else None
    op.Integration(solver, op.Output(cfg), cfg)(var, atm, para, make_atm, climate=climate)
    assert [held for held, _ in steps] == [False, False, False, stop < 1e9]
    assert any(np.any(rate != 0) for _, rate in steps)
    if heating and stop > 1e6:  # the rates of the last climate update are those of the result
        saturated = atm.sat_p['H2O'] / kb / atm.Tco
        excess = atm.Dzz[0, water] * (var.y[0, water] - saturated[0])
        known = excess * 18.016 / Navo / 1e-3**2
        assert var.k[1][0] - var.k[2][0] == pytest.approx(known, rel=1e-9)


@pytest.mark.physics_invariant
def test_climate_update_keeps_the_accumulated_element_loss(state):
    """The new densities are no loss of a step: the loss so far stays, and the next step is fine.

    The densities themselves change by 1/1.3 - 1 = -23 %, far above the limit of a step.
    """
    cfg, var, atm, para, integ, make_atm = _climate_setup(state)
    var.atom_loss = {atom: 2e-3 for atom in cfg.atom_list}
    cold = var.y.copy()

    integ.update_climate(_isothermal_scaled(1.3), var, atm, para, make_atm)
    np.testing.assert_allclose(var.y, cold / 1.3, rtol=1e-3)
    solver = _step_and_clip(cfg, var, atm, para, 1e-12)  # short enough for the hot gas

    for atom in cfg.atom_list:
        assert var.atom_loss[atom] == pytest.approx(2e-3, rel=1e-9)
    assert solver.step_loss(var) < 1e-12


def test_climate_kzz_replaces_the_profile_only_with_kzz_prof_climate(state):
    """With Kzz_prof = 'climate' the hook's power-law Kzz is regridded exactly; otherwise kept.

    A hook that returns no Kzz under Kzz_prof = 'climate' is an error raised before the
    temperature is changed.
    """
    cfg, var, atm, para, integ, make_atm = _climate_setup(state)
    p_clim = np.logspace(np.log10(atm.pico[-1]) - 1, np.log10(atm.pico[0]) + 1, 30)

    def hook(pco, tco, species, ymix):
        return ClimateUpdate(p=pco, tmp=tco, p_kzz=p_clim, kzz=1e5 * (p_clim / 1e6) ** -0.5)

    kzz_file = atm.Kzz.copy()
    integ.update_climate(hook, var, atm, para, make_atm)
    np.testing.assert_array_equal(atm.Kzz, kzz_file)  # Kzz_prof = 'file' keeps its own

    cfg.Kzz_prof = 'climate'
    integ.update_climate(hook, var, atm, para, make_atm)
    expected = 1e5 * (atm.pico[1:-1] / 1e6) ** -0.5
    np.testing.assert_allclose(atm.Kzz, expected, rtol=1e-10)

    t_before = atm.Tco.copy()
    with pytest.raises(ValueError, match='no kzz'):
        integ.update_climate(_isothermal_scaled(1.3), var, atm, para, make_atm)
    np.testing.assert_array_equal(atm.Tco, t_before)


def test_only_a_real_temperature_change_restarts_the_step_and_the_window(state):
    """A 0.1% change (below agni_T_rtol = 1%) keeps the step and the window; 30% restarts both.

    Restarting on every small update would keep a run with frequent climate updates from
    ever reaching the count_min steps that the steady-state test needs.
    """
    cfg, var, atm, para, integ, make_atm = _climate_setup(state)
    cfg.agni_T_rtol = 1e-2
    para.count, var.dt = 500, 1e12

    integ.update_climate(_isothermal_scaled(1.001), var, atm, para, make_atm)
    assert para.climate_count == 0
    assert var.dt == 1e12

    integ.update_climate(_isothermal_scaled(1.3), var, atm, para, make_atm)
    assert para.climate_count == 500
    assert var.dt == cfg.dttry
    assert para.climate_dT == pytest.approx([1e-3, 0.3], rel=1e-9)


def _drive_to_stop(cfg, var, atm, para, integ, max_checks=30):
    """Present a steady history to `stop` until it ends the run; count_min steps between checks."""
    para.start_time = 0.0
    n = cfg.count_min + 10
    for _ in range(max_checks):
        _history(var, para, n)
        if integ.stop(var, para, atm):
            return True
        n = para.count + cfg.count_min + 10
    return False


def test_steady_state_climate_updates_stop_when_the_temperature_settles(state):
    """A climate that relaxes geometrically, T_n = T* + (T0 - T*) r^n, settles at a known call.

    With T* = 1.2 T0 and r = 1/2 the change of call n is 0.2 r^(n-1) (1 - r) / (1.2 - 0.2
    r^(n-1)); the first call at or below agni_T_rtol = 1e-2 is call 5.
    """
    cfg, var, atm, para, integ, make_atm = _climate_setup(state)
    cfg.agni_T_rtol, cfg.agni_max_calls = 1e-2, 20
    t0, r = atm.Tco.copy(), 0.5
    calls = []

    def hook(pco, tco, species, ymix):
        calls.append(1)
        return ClimateUpdate(p=pco, tmp=t0 * (1.2 - 0.2 * r ** len(calls)))

    integ.climate, integ.make_atm = hook, make_atm
    assert _drive_to_stop(cfg, var, atm, para, integ)

    expected = next(
        n
        for n in range(1, 50)
        if 0.2 * r ** (n - 1) * (1 - r) / (1.2 - 0.2 * r ** (n - 1)) <= cfg.agni_T_rtol
    )
    assert expected == 5
    assert para.end_case == 1
    assert para.climate_iter == expected
    assert para.climate_dT[-1] <= cfg.agni_T_rtol < para.climate_dT[-2]


def test_settled_climate_update_leaves_the_state_the_chemistry_is_steady_for(state):
    """When the update at a steady state changes T by less than agni_T_rtol, the run ends
    with the temperature, Kzz, densities and rates the chemistry was steady for, not with
    those of the update; the update is still recorded.

    The update here changes T by 0.5 % and doubles Kzz; keeping it would save a chemistry
    that was never integrated at that Kzz.
    """
    cfg, var, atm, para, integ, make_atm = _climate_setup(state)
    cfg.Kzz_prof, cfg.agni_T_rtol = 'climate', 1e-2
    p_clim = np.logspace(np.log10(atm.pico[-1]) - 1, np.log10(atm.pico[0]) + 1, 30)

    def hook(pco, tco, species, ymix):
        return ClimateUpdate(p=pco, tmp=tco * 1.005, p_kzz=p_clim, kzz=2e5 + 0.0 * p_clim)

    integ.climate, integ.make_atm = hook, make_atm
    para.start_time = 0.0
    _history(var, para, cfg.count_min + 10)
    t_before, kzz_before, n0_before = atm.Tco.copy(), atm.Kzz.copy(), atm.n_0.copy()
    k_before = {i: np.copy(k) for i, k in var.k.items()}

    assert integ.stop(var, para, atm)

    assert para.end_case == 1
    assert para.climate_dT == pytest.approx([0.005], rel=1e-9)
    np.testing.assert_array_equal(atm.Tco, t_before)
    np.testing.assert_array_equal(atm.Kzz, kzz_before)
    np.testing.assert_array_equal(atm.n_0, n0_before)
    for i, k in k_before.items():
        np.testing.assert_array_equal(var.k[i], k, err_msg=f'reaction {i}')


def test_oscillating_climate_stops_at_agni_max_calls(state):
    """A temperature that alternates by +-10% never settles: end_case 4 after agni_max_calls."""
    cfg, var, atm, para, integ, make_atm = _climate_setup(state)
    cfg.agni_max_calls = 3
    t0 = atm.Tco.copy()
    calls = []

    def hook(pco, tco, species, ymix):
        calls.append(1)
        return ClimateUpdate(p=pco, tmp=t0 * (1.1 if len(calls) % 2 else 1.0))

    integ.climate, integ.make_atm = hook, make_atm
    assert _drive_to_stop(cfg, var, atm, para, integ)
    assert para.end_case == 4
    assert para.climate_iter == 3
    assert min(para.climate_dT) > cfg.agni_T_rtol


def test_steady_state_test_ignores_steps_before_a_climate_update(state):
    """A history that is steady only across a climate update is not yet a steady state."""
    cfg, var, atm, para, integ, make_atm = _climate_setup(state)
    _history(var, para, cfg.count_min + 10)
    assert integ.conv(var, para, atm)  # steady, no climate update

    para.climate_dT, para.climate_count = [0.1], para.count - 1
    assert not integ.conv(var, para, atm)

    # stop also waits count_min steps after the update before it tests convergence
    para.climate_count = para.count - 5
    assert not integ.stop(var, para, atm)
    assert para.end_case == 0


# ---------------------------------------------------------------------------
# Order of the photo-species sums
# ---------------------------------------------------------------------------


def test_photo_species_are_listed_once_in_network_order(state):
    """`photo_sp` holds each photodissociating species once, in the order of its first reaction."""
    _, var, _, _ = state
    first = {}
    for (sp, _branch), index in var.pho_rate_index.items():
        first[sp] = min(index, first.get(sp, index))
    assert isinstance(var.photo_sp, list)
    assert len(var.photo_sp) >= 3
    assert var.photo_sp == sorted(first, key=first.get)


class _ReadOrder(dict):
    """Dict that records the order in which its keys are read."""

    def __init__(self, *args):
        super().__init__(*args)
        self.reads = []

    def __getitem__(self, key):
        self.reads.append(key)
        return super().__getitem__(key)


def test_compute_tau_sums_absorbers_in_list_order_once(state):
    """Each layer adds y dz sigma of the absorbers in `photo_sp` then `ion_sp` order, a shared species once."""
    cfg, var, atm, _ = state
    a, b, c, d = spec_list[:4]
    cfg.T_cross_sp, cfg.scat_sp = [], []
    var.photo_sp, var.ion_sp = [a, b], [b, c, d]
    rng = np.random.default_rng(1)
    var.y = rng.uniform(1.0, 2.0, (NZ, ni)) * 1.0e10
    atm.dz = rng.uniform(1.0, 3.0, NZ) * 1.0e5
    cross = {
        a: 1.0e-18,
        b: 3.0e-19,
        c: 5.0e-19,
        d: 7.5e-20,
    }  # 22 of the 23 other orders change the bits
    var.cross = _ReadOrder({sp: np.array([value]) for sp, value in cross.items()})
    var.tau = np.zeros((NZ + 1, 1))
    op.Ros2(cfg).compute_tau(var, atm)

    def tau_for(order):
        tau = np.zeros(NZ + 1)
        for j in range(NZ - 1, -1, -1):
            for sp in order:
                tau[j] += var.y[j, spec_list.index(sp)] * atm.dz[j] * cross[sp]
            tau[j] += tau[j + 1]
        return tau

    expected = tau_for([a, b, c, d])
    assert var.cross.reads == [a, b, c, d] * NZ
    assert np.array_equal(var.tau[:, 0], expected)
    for wrong in (
        [d, c, b, a],
        [a, b, d, c],
        [a, b, b, c, d],
    ):  # the case tells the right sum from these
        assert not np.array_equal(tau_for(wrong), expected)


# 6 species: a set of them kept file order for 1 of 1000 hash seeds
_ION_SPECIES = ['H2', 'H', 'O2', 'CO', 'H2O', 'CH4', 'H']
_ION_SECTION = '# ionisation\n' + ''.join(
    f'{{{n}}}  [ {sp} -> {sp} + H ]  {sp}  {_ION_SPECIES[: n + 1].count(sp)}\n'
    for n, sp in enumerate(_ION_SPECIES)
)


def test_ion_species_are_listed_once_in_file_order(state, tmp_path):
    """With `use_ion`, `ion_sp` holds each photoionised species once, in the order of the network."""
    cfg, _, atm, _ = state
    cfg = copy.deepcopy(cfg)
    with open(cfg.network) as f:
        text = f.read()
    last = max(int(line.split()[0]) for line in text.splitlines() if line[:1].isdigit())
    network = tmp_path / 'network_with_ions.txt'
    numbers = range(last + 2, last + 2 + 2 * len(_ION_SPECIES), 2)
    network.write_text(text.rstrip('\n') + '\n' + _ION_SECTION.format(*numbers))
    cfg.network = str(network)
    var = store.Variables(cfg)  # built before use_ion: the electron is not in this network
    cfg.use_ion = True
    var = op.ReadRate(cfg).read_rate(var, atm)
    assert var.ion_sp == list(dict.fromkeys(_ION_SPECIES))
    assert var.photo_sp[0] == 'H2O'  # the photo section is read as before


def test_photo_reactions_are_numbered_by_row(state, tmp_path):
    """The rate of a photolysis or ionisation branch goes to the row that lists it.

    The generated chemistry counts the rows of the network; the numbers printed in the file
    are only written there, and here every row prints 7.
    """
    cfg, _, atm, _ = state
    with open(cfg.network) as f:
        text = f.read().rstrip('\n') + '\n' + _ION_SECTION.format(*[7] * len(_ION_SPECIES))
    rows = [line for line in text.splitlines() if line.strip() and line[0] != '#']
    network = tmp_path / 'network.txt'
    network.write_text(re.sub(r'^ *\d* *\[', '7 [', text, flags=re.M))
    cfg.network = str(network)
    var = store.Variables(cfg)  # built before use_ion: the electron is not in this network
    cfg.use_ion = True
    var = op.ReadRate(cfg).read_rate(var, atm)
    first_photo = next(i for i, row in enumerate(rows) if '[ H2O -> H + OH ' in row)
    first_ion = len(rows) - len(_ION_SPECIES)
    for index, start, stop in (
        (var.pho_rate_index, first_photo, first_ion),
        (var.ion_rate_index, first_ion, len(rows)),
    ):
        branches = [row.partition(']')[2].split()[:2] for row in rows[start:stop]]
        forward = range(2 * start + 1, 2 * stop, 2)  # forward reactions are 1, 3, 5, ...
        assert index == {(sp, int(n)): i for (sp, n), i in zip(branches, forward, strict=True)}
    # the printed number of each row is kept as it is
    assert var.Rindx == {2 * row + 1: 7 for row in range(len(rows))}
