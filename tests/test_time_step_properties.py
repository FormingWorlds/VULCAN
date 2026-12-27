"""Properties of a time step for any network, error and state: the solve, the next step, the undo."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip('hypothesis')
from hypothesis import given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

from vulcan import Config, op  # noqa: E402
from vulcan.chem_funs import ni, spec_list  # noqa: E402
from vulcan.linear_solve import MAX_RESIDUAL, LinearSolve  # noqa: E402
from vulcan.phy_const import kb  # noqa: E402

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

DT_MIN, DT_MAX = 1e-14, 1e17  # [s]
examples = settings(deadline=None, max_examples=200, derandomize=True)
seeds = st.integers(0, 2**32 - 1)
steps = st.floats(np.log(DT_MIN), np.log(DT_MAX)).map(np.exp)  # [s]


def _lapack(a):
    """Solve with row exchange, as `op.Ros2` gives it to `LinearSolve`."""
    return lambda b: np.linalg.solve(a, b)


def _random_network(rng, n_gases, n_layers, step):
    """Matrix 1 / step - J of random reactions 2 A -> B or A + B -> C + D and of mixing.

    The densities cover 1e-20 to 1e22 cm-3. Each layer has its own densities and rates.
    """
    n = n_gases * n_layers
    density = 10.0 ** rng.uniform(-20, 22, n)
    jacobian = np.zeros((n, n))
    for layer in range(n_layers):
        at = layer * n_gases
        for _ in range(3 * n_gases):
            left, right = at + rng.integers(0, n_gases, 2), at + rng.integers(0, n_gases, 2)
            rate = 10.0 ** rng.uniform(-3, 3) * min(density[left])  # [cm-3 s-1]
            for gas in left:
                jacobian[left, gas] -= rate / density[gas]
                np.add.at(jacobian, (right, gas), rate / density[gas])
    down, up = np.arange(n - n_gases), np.arange(n_gases, n)
    for a, b in ((down, up), (up, down)):
        jacobian[a, a] -= 1e-6
        jacobian[a, b] += 1e-6
    return np.eye(n) / step - jacobian, density


@pytest.mark.physics_invariant
@examples
@given(seed=seeds, n_gases=st.integers(1, 6), n_layers=st.integers(1, 4), step=steps)
def test_a_random_network_is_solved_or_refused(seed, n_gases, n_layers, step):
    """Whatever the densities, a solution fulfils each equation, or the solve says that it fails."""
    rng = np.random.default_rng(seed)
    a, density = _random_network(rng, n_gases, n_layers, step)
    b = rng.uniform(-1, 1, density.size) * density
    solve = LinearSolve(a, n_gases, 0.0, _lapack(a))
    x = solve(b)
    if solve.refused:
        assert not x.any()
        assert step > 1e-6  # a shorter step makes the diagonal larger than all other entries
    else:
        terms = np.abs(a) @ np.abs(x) + np.abs(b)
        assert np.max(np.abs(b - a @ x) / terms) < 1.01 * MAX_RESIDUAL + 1e-15
    assert np.isfinite(x).all()


@pytest.mark.physics_invariant
@pytest.mark.parametrize('seed', range(5))
def test_the_solution_does_not_depend_on_the_units_of_a_gas(seed):
    """Other units for each density scale the solution bit for bit; row exchange does not keep it."""
    rng = np.random.default_rng(seed)
    a, density = _random_network(rng, 6, 4, rng.choice([1e-3, 1.0, 1e3]))
    b = rng.uniform(-1, 1, density.size) * density
    unit = 2.0 ** -np.round(np.log2(density))  # powers of 2 have no round-off
    scaled = a * unit[:, None] / unit[None, :]
    x = LinearSolve(a, 6, 0.0, _lapack(a))(b)
    assert x.all()
    np.testing.assert_array_equal(
        LinearSolve(scaled, 6, 0.0, _lapack(scaled))(b * unit), x * unit
    )
    assert np.any(_lapack(scaled)(b * unit) != _lapack(a)(b) * unit)


@examples
@given(
    step=steps,
    delta=st.floats(0, 1e30),
    loss=st.floats(-1, 1e3),
    before=st.floats(-1, 1),
    rtol=st.floats(0.02, 2.5),
    loss_eps=st.floats(1e-15, 1.0),
)
def test_the_larger_of_the_two_errors_sets_the_next_step(
    step, delta, loss, before, rtol, loss_eps
):
    """Both errors relative to their limits count alike, and the step keeps its bounds."""
    cfg = Config()
    cfg.rtol, cfg.loss_eps = rtol, loss_eps
    var = SimpleNamespace(
        dt=step,
        atom_loss={'H': before + loss, 'O': before},
        atom_loss_prev={'H': before, 'O': before},
    )
    solver = op.ODESolver.__new__(op.Ros2)  # no network needed
    solver.cfg = cfg
    op.Ros2.step_size(solver, var, SimpleNamespace(delta=delta), 0.1, 2.0, DT_MIN, DT_MAX)
    error = max(delta / rtol, abs((before + loss) - before) / loss_eps)
    factor = 2.0 if error < 0.2 else np.clip(0.9 / np.sqrt(error), 0.1, 2.0)
    assert var.dt == pytest.approx(np.clip(step * factor, DT_MIN, DT_MAX), rel=1e-9)
    assert var.dt < step or error < 0.81 * (1 + 1e-9) or step <= DT_MIN


@examples
@given(seed=seeds, step=steps, shortest=steps, factor=st.floats(0.05, 0.95))
def test_a_rejected_step_gives_back_its_state_or_has_the_smallest_length(
    seed, step, shortest, factor
):
    """The densities and mixing ratios come back bit for bit, with a shorter step of `dt_min` or more."""
    rng = np.random.default_rng(seed)
    cfg = Config()
    cfg.dt_min, cfg.dt_var_min = shortest, factor
    y = 10.0 ** rng.uniform(-20, 22, (3, 5))
    state = {'y': y, 'ymix': y / y.sum(axis=1, keepdims=True), 'dy': y}
    var = SimpleNamespace(dt=step, atom_loss={'H': 0.0}, **state)
    kept = {name: value.copy() for name, value in state.items()}
    op.Integration.backup(None, var)
    var.y, var.ymix = 2 * y, rng.uniform(size=y.shape)
    solver = op.ODESolver.__new__(op.Ros2)
    solver.cfg, solver.water_hold = cfg, None
    para = SimpleNamespace(delta=np.inf, refused_count=0)
    at_the_limit = solver.step_reject(var, para, loss_eps=cfg.loss_eps, rtol=cfg.rtol)
    assert at_the_limit == (step <= shortest)
    assert para.refused_count == 1
    if at_the_limit:
        assert var.dt == step
        np.testing.assert_array_equal(var.y, 2 * kept['y'])
    else:
        assert var.dt == max(step * factor, shortest)
        np.testing.assert_array_equal(var.y, kept['y'])
        np.testing.assert_array_equal(var.ymix, kept['ymix'])


@pytest.mark.physics_invariant
@examples
@given(
    share=st.one_of(st.sampled_from([0.985, 0.9899, 0.9901, 0.995]), st.floats(0, 3)),
    solid=st.floats(0, 1),
    fill=st.floats(0.5, 2),
    limit=st.floats(1e-5, 1e25),  # [cm-3]
    others=st.floats(0, 1e25),  # [cm-3]
    temperature=st.floats(50, 5000),
    humidity=st.floats(0.01, 2),
    gas=st.sampled_from(['H2O', 'CO2']),
    relaxes=st.booleans(),
)
def test_a_cloud_has_99_percent_of_its_limit_in_gas_and_particles(
    share, solid, fill, limit, others, temperature, humidity, gas, relaxes
):
    """The limit is p_sat / (k T), times the humidity for H2O only, and it has no upper bound.

    `share` of it is in the layer after its gas has the density n_0 again, `solid` of this in
    particles, for which He stands. The step left the gas with n_0 / `fill`. Only a gas that
    relaxes takes its particles along when it gets n_0 back. Pure steam with p < 0.99 p_sat is a
    dry gas: the limit is not cut at the density of the layer.
    """
    y = np.zeros((1, ni))
    present = share * limit * (humidity if gas == 'H2O' else 1.0)
    y[0, spec_list.index(gas)] = (1 - solid) * present / fill
    y[0, spec_list.index('He')] = solid * present / (fill if relaxes else 1.0)
    y[0, spec_list.index('H2')] = others + 1.0
    gases = [i for i in range(ni) if i != spec_list.index('He')]
    atm = SimpleNamespace(
        sat_p={gas: np.array([limit]) * kb * temperature},
        Tco=np.array([temperature]),
        n_0=fill * y[:, gases].sum(axis=1),
        gas_indx=gases,
    )
    cfg = Config()
    cfg.humidity, cfg.use_relax = humidity, [gas] if relaxes else []
    cloud = op.cloud_after_step(cfg, atm, gas, 'He', y)
    assert cloud.shape == (1,)
    if share > 0.9900001 or share < 0.9899999:
        assert cloud[0] == (share > 0.99)
    atm.sat_p[gas][0] = np.inf
    assert not op.cloud_after_step(cfg, atm, gas, 'He', y)[0]
