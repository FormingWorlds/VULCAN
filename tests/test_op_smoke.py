"""One real step of the Rosenbrock solver for each transport option a run can select.

The state is the default HD 189733 b atmosphere on 10 layers, started at the equilibrium
composition from the FastChem executable.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import R, c, h, k
from scipy.constants import atm as atm_pressure

from vulcan import Config, build_atm, op, store
from vulcan.build_atm import compo, compo_row
from vulcan.chem_funs import chemdf, spec_list
from vulcan.paths import CROSS_DIR

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

NZ = 10
H2O, CO, HE = (spec_list.index(sp) for sp in ('H2O', 'CO', 'He'))
N_ATOMS = {
    el: np.array([compo[compo_row.index(sp)][el] for sp in spec_list], dtype=float)
    for el in ('H', 'O', 'C', 'He')
}
# The function of `op.ODESolver` for each form of the transport equation, and its options
TRANSPORT = {
    'diffdf': {},
    'diffdf_no_mol': {'use_moldiff': False},
    'diffdf_settling': {'use_settling': True},
}
each_transport_form = pytest.mark.parametrize('form', TRANSPORT)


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


def _per_mass(y, atm):
    """Molecules of each species in 1 g/mol of the gas of each layer."""
    return y / (y @ atm.ms)[:, None]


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
@each_transport_form
def test_each_layer_gains_what_its_interfaces_carry(tmp_path, form):
    """dy/dt is the difference of the fluxes [cm-2 s-1] at the 2 interfaces, over the cell height.

    The flux at an interface is that of `op.ODESolver.diffdf`: eddy and molecular diffusion of
    the mixing ratio, molecular separation, wind and settling with the density upwind. Every
    profile is uneven, so a value of the wrong layer or interface shows.
    """
    solver, var, atm, _ = _start(
        tmp_path, use_botflux=True, use_topflux=True, **TRANSPORT[form]
    )
    rng = np.random.default_rng(1)
    y = atm.n_0[:, None] * rng.dirichlet(np.ones(len(spec_list)), NZ)
    atm.Kzz = 10 ** rng.uniform(6, 10, NZ - 1)
    atm.Dzz = 10 ** rng.uniform(6, 10, (NZ - 1, len(spec_list)))
    atm.vz = rng.uniform(-500, 500, NZ - 1)
    atm.vs = rng.uniform(-500, 500, atm.Dzz.shape)
    atm.g = atm.g * rng.uniform(0.5, 1.5, NZ)
    atm.alpha = rng.uniform(-0.5, 0.5, len(spec_list))
    # the fluxes at the ends, of the size of a flow of 100 cm s-1
    atm.bot_flux, atm.top_flux = rng.uniform(-100, 100, (2, len(spec_list))) * y[[0, -1]]
    atm.bot_vdep = rng.uniform(0, 100, len(spec_list))

    n = y.sum(axis=1)[:, None]
    dz, kzz, vz = (a[:, None] for a in (atm.dzi, atm.Kzz, atm.vz))
    ti, hp = (0.5 * (a[1:] + a[:-1])[:, None] for a in (atm.Tco, atm.Hp))
    d = atm.Dzz if form != 'diffdf_no_mol' else 0.0
    n_mean, dx_dz = 0.5 * (n[1:] + n[:-1]), np.diff(y / n, axis=0) / dz
    weight = atm.ms * atm.g[:, None] / (R * 1e7)  # [K cm-1], R from [J] to [erg]
    rest = atm.alpha / ti * np.diff(atm.Tco)[:, None] / dz - 1 / hp
    separation = 0.5 * (y[1:] * (weight[1:] / ti + rest) + y[:-1] * (weight[:-1] / ti + rest))
    flux = -(kzz + d) * n_mean * dx_dz - d * separation
    for speed in [vz, atm.vs] if form == 'diffdf_settling' else [vz]:
        flux = flux + speed * np.where(speed > 0, y[:-1], y[1:])
    flux = np.vstack([atm.bot_flux - atm.bot_vdep * y[0], flux, -atm.top_flux])
    height = _cell_heights(atm)[:, None]
    tendency = getattr(solver, form)(y, atm)
    size = (np.abs(flux[1:]) + np.abs(flux[:-1])) / height
    # N_A k_B of VULCAN differs from R by 3e-7, and the terms of a flux partly cancel
    assert np.all(np.abs(tendency + np.diff(flux, axis=0) / height) < 1e-5 * size)
    # in the column only the fluxes at the two ends count
    gain = _column(tendency, atm) - (flux[0] - flux[-1])
    assert np.all(np.abs(gain) < 1e-12 * _column(size, atm))


@pytest.mark.physics_invariant
@each_transport_form
def test_a_bottom_flux_adds_its_molecules_to_the_column(tmp_path, form):
    """An H2O flux of 1e18 cm-2 s-1 enters, and gas of the lowest layer with the same mass leaves.

    The lowest layer keeps its mass, so the column gains the atoms of the water less those of
    18 g of the mixture per mole of water. It loses carbon. Round-off limits the check: the
    column holds 5.5e28 H atoms cm-2, so 1 part in 2^52 is 1.2e13.
    """
    run = _start(tmp_path, use_botflux=True, **TRANSPORT[form])
    _, var, atm, _ = run
    atm.bot_flux[H2O] = 1e18
    leaves = atm.ms[H2O] * _per_mass(var.y, atm)[0]
    change = _step(run, 1.0)
    for element, atoms in (('O', 1.0), ('H', 2.0), ('C', 0.0)):
        gained = 1e18 * (atoms - leaves @ N_ATOMS[element])
        assert _column(change @ N_ATOMS[element], atm) == pytest.approx(gained, abs=2e13)
    assert 1e18 * (leaves @ N_ATOMS['C']) > 1e14  # the carbon that leaves


@pytest.mark.physics_invariant
@each_transport_form
def test_deposition_and_escape_remove_their_molecules(tmp_path, form):
    """Helium that sticks to the surface and escapes leaves the lowest and the highest layer.

    Helium does not react. Against a step without both, the lowest layer loses v y[0] dt and the
    highest layer the escape flux x dt. Gas with the same mass and the mixture of the lowest
    layer replaces both, so these losses count less by the mass fraction of helium. During the
    step the neighbour layers refill (K + D) dt / dz^2 of the loss, 6e-8 at the surface and up to
    3e-6 at the top.
    """
    change = {}
    for name in ('closed', 'open'):
        run = _start(tmp_path / name, use_botflux=True, use_topflux=True, **TRANSPORT[form])
        _, var, atm, _ = run
        if name == 'open':
            atm.bot_vdep[HE] = 0.5  # [cm s-1]
            atm.top_flux[HE] = -1e14  # [cm-2 s-1]
        deposited = 0.5 * var.y[0, HE]
        helium = atm.ms[HE] * _per_mass(var.y, atm)[:, HE]
        change[name] = _step(run, 1.0)[:, HE]
    loss = _cell_heights(atm) * (change['closed'] - change['open'])
    lower, upper = slice(None, NZ // 2), slice(NZ // 2, None)
    lost = np.eye(NZ) * (1 - helium[0])
    np.testing.assert_allclose(loss[lower] / deposited, lost[0, lower], atol=2e-7)
    # the gas that rises through a layer has the mixture of this layer or of the one below it
    np.testing.assert_allclose(loss[upper] / 1e14, lost[-1, upper], atol=np.ptp(helium) + 1e-5)
    assert helium[0] > 0.1 and np.ptp(helium) < 4e-4


@pytest.mark.physics_invariant
def test_settling_moves_the_falling_species_down(tmp_path):
    """H2O that falls at v = 500 cm s-1 lowers its centre of mass, and lifts the other gases.

    Each interface j carries v y[j + 1] molecules of H2O one layer down. As much mass of the mixed
    gas goes up through it. The centre of mass moves by dt sum(flux dz) / N in a column of N
    molecules.
    """
    height = []
    for name, settling in (('still', False), ('falling', True)):
        run = _start(tmp_path / name, use_settling=settling)
        _, var, atm, _ = run
        if settling:
            atm.vs[:, H2O] = -500.0
            falls = -500.0 * var.y[1:, H2O]
            share = _per_mass(var.y, atm)
            flux = -atm.ms[H2O] * falls[:, None] * 0.5 * (share[1:] + share[:-1])
            flux[:, H2O] += falls
            expected = atm.dzi @ flux / _column(var.y, atm)
        _step(run, 1.0)
        height.append(_mean_height(var, atm))
    shift = height[1] - height[0]
    assert shift[H2O] == pytest.approx(expected[H2O], rel=1e-3) and expected[H2O] < -20
    for gas, limit in ((HE, 0.01), (CO, 0.05)):  # the chemistry changes CO in this time
        assert shift[gas] == pytest.approx(expected[gas], rel=limit) and expected[gas] > 0


@pytest.mark.physics_invariant
@pytest.mark.parametrize('wind', [500.0, -500.0], ids=['up', 'down'])
@each_transport_form
def test_wind_carries_every_species_along(tmp_path, form, wind):
    """A wind v [cm s-1] brings the mixture of the layer upstream into each layer.

    As much mass of the mixture of the layer leaves sideways. So a gas changes only where its
    mass fraction changes along the wind, by v dt rho[up] (w[up] - w) / dz with w = n_i / rho.
    """
    after = []
    for name, speed in (('still', 0.0), ('windy', wind)):
        run = _start(tmp_path / name, const_vz=speed, **TRANSPORT[form])
        _, var, atm, _ = run
        share, rho = _per_mass(var.y, atm), (var.y @ atm.ms)[:, None]
        after.append(_step(run, 1e-3))
    rise = abs(wind) * 1e-3 * np.diff(share, axis=0)
    from_below, from_above = np.zeros_like(share), np.zeros_like(share)
    from_below[1:], from_above[:-1] = -rho[:-1] * rise, rho[1:] * rise
    expected, wrong_side = (from_below, from_above)[:: 1 if wind > 0 else -1]
    moved = _cell_heights(atm)[:, None] * (after[1] - after[0])
    for gas in (H2O, CO):
        size = np.abs(expected[:, gas]).max()
        np.testing.assert_allclose(moved[:, gas], expected[:, gas], atol=2e-3 * size)
        assert np.abs(wrong_side - expected)[:, gas].max() > 0.1 * size


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize('use_settling', [False, True])
def test_molecular_diffusion_lets_the_heavy_gas_sink_at_the_known_rate(tmp_path, use_settling):
    """In a mixed column of inert gases CO sinks out of the top layer at the known rate.

    Molecular diffusion moves D n_i (1/H - m_i g / (R T)) of each gas, and the gas as a whole
    carries the mass of these fluxes back.

    Reference: D of CH4 in H2 from Marrero and Mason (1972), Table 13,
    https://doi.org/10.1063/1.3253094, p D = 3.13e-5 T^1.765 atm cm2 s-1, scaled to CO with the
    square root of the reduced mass. All values belong to the interface below the top layer.
    `use_settling` with no falling species selects the settling form and must change nothing.
    """
    dt = 100.0  # [s]
    run = _start(tmp_path, use_settling=use_settling)
    _, var, atm, _ = run
    var.k = {i: np.zeros(NZ) for i in var.k}
    atm.alpha[:] = 0  # no thermal diffusion
    x = var.ymix[NZ // 2].copy()
    var.y = atm.n_0[:, None] * x
    temperature, density, height = (0.5 * (a[-2] + a[-1]) for a in (atm.Tco, atm.n_0, atm.Hp))
    d_ch4 = 3.13e-5 * temperature**0.765 * atm_pressure * 10 / (k * 1e7) / density  # [cm2 s-1]
    mass = atm.ms  # [g mol-1]
    diffusion = d_ch4 * np.sqrt((1 / mass + 1 / 2.016) / (1 / 16.04 + 1 / 2.016))
    weight = 0.5 * (atm.g[-2:] @ atm.n_0[-2:]) * mass / (R * 1e7 * temperature)
    fluxes = diffusion * x * (density / height - weight)  # [cm-2 s-1], upward
    flux = fluxes[CO] - x[CO] / (x @ mass) * (mass @ fluxes)
    assert abs(flux / fluxes[CO] - 1) > 0.05
    start = var.y[:, CO].copy()
    expected = flux * dt / atm.dzi[-1] / start[-1]
    assert -1e-3 < expected < -1e-4  # no density comes near 0
    change = _step(run, dt)[:, CO] / start
    # the fluxes change during the step by about 6e-4, the relative change of the layer
    assert change[-1] == pytest.approx(expected, rel=1e-3)
    assert np.all(np.abs(change[:6]) < 1e-6 * abs(expected))  # dense gas hardly separates


@pytest.mark.physics_invariant
def test_photolysis_splits_water_at_the_rate_j(tmp_path):
    """In the light H2O loses J n dt more molecules than in the dark; most of them become OH.

    For every branch in the network file, J is the trapezoid integral of the actinic flux times
    the dissociation cross section and the branching ratio of the data files, on each of the two
    wavelength grids. The light shines during a fifth of the time, so the reaction of the branch
    has the rate coefficient J / 5.
    """
    dt = 1e-6  # [s]
    dark = _step(_start(tmp_path / 'dark', use_photo=False), dt)
    run = _start(tmp_path / 'light', use_photo=True, f_diurnal=0.2)
    light = _step(run, dt)
    var = run[1]
    grids = slice(var.sflux_din12_indx), slice(var.sflux_din12_indx, None)
    photo_lines = Path(Config().network).read_text().split('# photo diss')[1]
    branches = re.findall(r'^\s*(\d+)\s*\[(.+?)\s*\]\s+(\w+)\s+(\d+)', photo_lines, re.M)
    assert len(branches) == len(var.pho_rate_index) > 30
    for number, reaction, species, index in branches:
        branch, folder = (species, int(index)), f'{CROSS_DIR}{species}/{species}'
        assert var.Rf[int(number)] == reaction.strip()
        data = np.genfromtxt(f'{folder}_cross.csv', delimiter=',', comments='#')
        ratio = np.genfromtxt(f'{folder}_branch.csv', delimiter=',', comments='#')
        cross = np.interp(var.bins, data[:, 0], data[:, 2], left=0, right=0)
        absorbed = var.aflux * cross * np.interp(var.bins, ratio[:, 0], ratio[:, int(index)])
        j = sum(np.trapezoid(absorbed[:, grid], var.bins[grid]) for grid in grids)
        np.testing.assert_allclose(var.J_sp[branch], j, rtol=1e-9, err_msg=str(branch))
        k = var.k[int(number)]
        np.testing.assert_allclose(k, 0.2 * j, rtol=1e-9, err_msg=str(branch))
    layer = NZ // 2
    j_water = var.J_sp['H2O', 0][layer]  # branch 0: all branches
    photolysed = 0.2 * j_water * var.y[layer, H2O] * dt
    assert photolysed > 0
    difference = light[layer] - dark[layer]
    assert difference[H2O] == pytest.approx(-photolysed, rel=1e-2)
    assert difference[spec_list.index('OH')] == pytest.approx(photolysed, rel=1e-2)


@pytest.mark.physics_invariant
def test_the_photolysis_integral_of_a_flat_spectrum_is_the_width_of_the_grids(tmp_path):
    """With a flux and a cross section of 1, J is the width [nm] of the two wavelength grids.

    The first point counts: HNCO, HNO2, HNO3, N2O5 and NO3 dissociate at 2 nm, where every
    molecule of the default network has a cross section of 0.
    """
    solver, var, atm, _ = _start(tmp_path, use_photo=True, f_diurnal=0.2)
    var.aflux = np.ones_like(var.aflux)
    var.cross_J['H2O', 1] = np.ones_like(var.bins)
    solver.compute_J(var, atm)
    grids = var.bins[: var.sflux_din12_indx], var.bins[var.sflux_din12_indx :]
    width = sum(grid[-1] - grid[0] for grid in grids)
    np.testing.assert_allclose(var.J_sp['H2O', 1], width, rtol=1e-9)
    np.testing.assert_allclose(var.k[var.pho_rate_index['H2O', 1]], 0.2 * width, rtol=1e-9)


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
    assert var.ymix[0, H2O] == pytest.approx(x_fixed, rel=1e-12)
    np.testing.assert_allclose(change[1:, H2O], free_change[1:, H2O], rtol=1e-6)
    assert np.all(change[1:, H2O] != 0)


MAIN_GASES = {'H2O': 0.6, 'CO2': 0.2, 'CO': 0.1, 'H2': 0.1}


@pytest.mark.physics_invariant
@pytest.mark.filterwarnings('error:divide by zero')
@pytest.mark.parametrize(
    'temperature, start, fixed',
    [
        (1500.0, {'H2': 0.99, 'CO': 0.01}, {'H2O': 0.00894}),
        (2500.0, MAIN_GASES, MAIN_GASES),
    ],
    ids=['one-gas', 'all-main-gases'],
)
def test_a_fixed_bottom_ratio_holds_in_a_hot_layer(tmp_path, temperature, start, fixed):
    """At 100 bar one fixed ratio holds; if all main gases are fixed, each one is 0.2 % too low.

    In the second case the fixed ratios have the sum 1 and leave no room for the gases that the
    chemistry forms. These take 0.2 % of the layer. OH and H react within 1e-8 s, so they balance
    the gases that are fixed: their net rate is below 1e-5 of the rate of their reactions.
    """
    solver, var, atm, para = _start(
        tmp_path,
        ini_mix='const_mix',
        const_mix=start,
        atm_type='isothermal',
        Tiso=temperature,
        Kzz_prof='const',
        use_fix_sp_bot=fixed,
        diff_esc=[],
    )
    ratio, room = [spec_list.index(sp) for sp in fixed], 1.0 - sum(fixed.values())
    integration = op.Integration(solver, op.Output(solver.cfg), solver.cfg)
    var.dt, time = 1e-9, 0.0  # [s]
    while time < 1e4:
        var.y = atm.n_0[:, None] * var.ymix
        integration.backup(var)
        solver.one_step(var, atm, para)
        formed = 1.0 - var.ymix[0, ratio].sum() if room < 1e-9 else 0.0
        expected = (1.0 - formed) * np.array(list(fixed.values()))
        np.testing.assert_allclose(var.ymix[0, ratio], expected, rtol=1e-7)  # `clip` acts last
        time += var.dt
        solver.step_size(var, para, dt_var_min=0.5, dt_var_max=5.0)
    assert formed == 0.0 if room > 1e-9 else 1e-3 < formed < 3e-3
    y = atm.n_0[:, None] * var.ymix
    net, radicals = chemdf(y, atm.M, var.k)[0], [spec_list.index('OH'), spec_list.index('H')]
    assert np.all(np.abs(net[radicals]) < 1e3 * y[0, radicals])  # rates per s
