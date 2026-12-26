"""Unit tests of `vulcan.mass_flow`: the flow of the gas that keeps the mass of each layer."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip('hypothesis')
from hypothesis import given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

from vulcan import mass_flow as module  # noqa: E402
from vulcan.mass_flow import mass_flow  # noqa: E402
from vulcan.water_hold import WaterHold, layer_heights  # noqa: E402

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

NZ = 8
MASS = np.array([2.0, 1.0, 4.0, 18.0, 28.0, 98.0])  # g/mol; the last one is a condensate
GAS, WATER, SOLID = [0, 1, 2, 3, 4], 3, 5
GAS_MASS = np.tile([2.0, 1.0, 4.0, 18.0, 28.0, 0.0], (NZ, 1))  # g/mol of the gases that change
TRACER = 2


def _column(seed, speed=1e5, molecular=0.0, wind=0.0):
    """Uneven column: atmosphere and number densities, with the mixing speed K / dz [cm s-1]."""
    rng = np.random.default_rng(seed)
    dzi = 10 ** rng.uniform(5.5, 6.5, NZ - 1)
    atm = SimpleNamespace(
        ms=MASS,
        gas_indx=GAS,
        dzi=dzi,
        Kzz=speed * dzi * rng.uniform(0.5, 2.0, NZ - 1),
        Dzz=molecular * dzi[:, None] * rng.uniform(0.2, 5.0, (NZ - 1, MASS.size)),
        vz=wind * rng.uniform(-1.0, 1.0, NZ - 1),
    )
    n = 1e19 * np.exp(-0.7 * np.arange(NZ))
    share = rng.dirichlet(np.ones(len(GAS)), NZ)
    return atm, n[:, None] * np.c_[share, 1e-3 * rng.uniform(0, 1, NZ)]


def _change(flux, atm):
    """Change of the densities [cm-3 s-1] by the fluxes [cm-2 s-1] through the inner faces."""
    ends = np.zeros((1, flux.shape[1]))
    return -np.diff(np.concatenate([ends, flux, ends]), axis=0) / layer_heights(atm)[:, None]


def _eddy_flux(y, atm):
    """Flux of eddies that mix mole fractions, as in `op.ODESolver.diffdf_no_mol` [cm-2 s-1]."""
    n = y[:, GAS].sum(axis=1)
    x = y / n[:, None]
    return -(atm.Kzz / atm.dzi * 0.5 * (n[1:] + n[:-1]))[:, None] * np.diff(x, axis=0)


def _wind_flux(y, atm):
    """Flux of a wind that carries the density of the layer from which it comes [cm-2 s-1]."""
    return np.maximum(atm.vz, 0)[:, None] * y[:-1] + np.minimum(atm.vz, 0)[:, None] * y[1:]


def _net_mass(change, atm, mass=GAS_MASS):
    """Mass that the gases of `mass` gain in each layer [g mol-1 cm-2 s-1]."""
    return layer_heights(atm) * (change * mass).sum(axis=1)


def _size(change, atm):
    """Largest mass of gas that moves into or out of a layer."""
    return np.max(layer_heights(atm) * (np.abs(change[:, GAS]) @ MASS[GAS]))


def _none_or(low, high):
    """0, or a number between `low` and `high` with an even spread of its logarithm."""
    return st.just(0.0) | st.floats(np.log(low), np.log(high)).map(np.exp)


@pytest.mark.physics_invariant
@given(
    seed=st.integers(0, 2**32 - 1),
    speed=_none_or(1e-3, 1e8),
    molecular=_none_or(1e-3, 1e8),
    wind=_none_or(1e-3, 1e6),
    source=_none_or(1.0, 1e16),
    held=st.sets(st.sampled_from(GAS)),
    trap=st.integers(1, NZ),
)
@settings(max_examples=200, deadline=None)
def test_no_layer_gains_mass(seed, speed, molecular, wind, source, held, trap):
    """Whatever moves or removes gas, the flow leaves each layer with the mass that it has.

    The random changes stand for transport and for fluxes at both ends. The gases `held` are held
    in the layers below the number `trap` and have no mass there. The highest of these layers
    gains the mass of the held gases that go up through the trap, and no other layer gains any.
    The product of the matrix with the densities is the added change.
    """
    atm, y = _column(seed, speed, molecular, wind)
    mass, held = GAS_MASS.copy(), sorted(held)
    mass[:trap, held] = 0
    change = _change(_eddy_flux(y, atm) + _wind_flux(y, atm), atm)
    change += source * np.random.default_rng(seed + 1).normal(size=y.shape)
    total, matrix, _ = mass_flow(change, y, atm, mass)
    size = _size(change, atm) + _size(matrix @ y, atm)
    gain = _net_mass(total, atm, mass)
    gain[trap - 1] -= _net_mass(total[:, held], atm, GAS_MASS[:, held])[trap:].sum()
    assert np.all(np.abs(gain) <= 1e-12 * size)
    np.testing.assert_allclose(total - change, matrix @ y, atol=1e-12 * np.abs(total).max())


@pytest.mark.physics_invariant
def test_eddies_mix_mass_fractions():
    """The flux through each face is -K rho d(n_i / rho)/dz, with rho = n x mean molar mass.

    A tracer with the same mass fraction in every layer therefore stays, although its mole
    fraction is uneven, so that fluxes that mix mole fractions move it.
    """
    atm, y = _column(3)
    others = [i for i in GAS if i != TRACER]
    y[:, TRACER] = 1e-3 * (y[:, others] @ MASS[others]) / (1 - 1e-3 * MASS[TRACER])
    n, rho = y[:, GAS].sum(axis=1), y[:, GAS] @ MASS[GAS]
    flux = _eddy_flux(y, atm)
    total, *_ = mass_flow(_change(flux, atm), y, atm, GAS_MASS)

    n_face, mean_mass = 0.5 * (n[1:] + n[:-1]), 0.5 * ((rho / n)[1:] + (rho / n)[:-1])
    fall = np.diff(y / rho[:, None], axis=0)
    expected = -(atm.Kzz / atm.dzi * n_face * mean_mass)[:, None] * fall
    size = _change(np.abs(flux), atm)
    np.testing.assert_allclose(total, _change(expected, atm), atol=1e-11 * np.abs(size).max())
    assert np.abs(total[:, TRACER]).max() < 1e-10 * np.abs(_change(flux, atm)[:, TRACER]).max()


@pytest.mark.physics_invariant
@pytest.mark.parametrize('top, bottom', [(-1e14, 0.0), (0.0, 1e14), (3e13, -1e14)])
def test_fluxes_at_the_ends_pass_through_the_mixed_column(top, bottom):
    """The mass that enters or leaves at an end leaves or enters through the bottom.

    In a mixed column each face carries the gas that replaces the mass lost above it, so a layer
    between the ends does not change. The end layers change by the gas of the flux, less its mass
    in mixed gas.
    """
    atm, y = _column(5)
    n = y[:, GAS].sum(axis=1)
    y = n[:, None] * (y[0] / n[0])
    per_mass = y[0] / (y[0, GAS] @ MASS[GAS])  # molecules of each gas in 1 g of the mixture
    gas = np.eye(MASS.size)[WATER]
    change = np.zeros_like(y)
    change[-1] += top * gas / layer_heights(atm)[-1]
    change[0] += bottom * gas / layer_heights(atm)[0]
    total, matrix, _ = mass_flow(change, y, atm, GAS_MASS)
    replaced = gas - MASS[WATER] * per_mass
    expected = np.zeros_like(y)
    expected[-1] += top * replaced / layer_heights(atm)[-1]
    expected[0] += bottom * replaced / layer_heights(atm)[0]
    scale = 1e14 / layer_heights(atm).min()
    np.testing.assert_allclose(total, expected, atol=1e-12 * scale)
    through_the_bottom = -(top + bottom) * MASS[WATER] * per_mass
    np.testing.assert_allclose(
        layer_heights(atm) @ matrix @ y, through_the_bottom, atol=1e-12 * 1e14
    )


@pytest.mark.physics_invariant
@pytest.mark.parametrize('direction', [1.0, -1.0], ids=['up', 'down'])
@pytest.mark.parametrize('strength', [0.0, 0.5, 3.0, 1e3])
@pytest.mark.parametrize('molecular', [False, True], ids=['eddies', 'molecular'])
def test_a_flow_of_any_strength_takes_gas_only_from_layers_that_have_it(
    direction, strength, molecular
):
    """With the mixing, no layer loses a gas that it does not have, and no gas is made.

    `strength` is the mass flux relative to the largest one for which the mean of 2 layers at
    their face keeps this property. At 0.5 the 2 layers have the same share in the flow.
    """
    atm, y = _column(7, *((1e-9, 1e5) if molecular else (1e5, 0.0)))
    n, rho = y[:, GAS].sum(axis=1), y[:, GAS] @ MASS[GAS]
    slowest = atm.Kzz + atm.Dzz.min(axis=1)  # cm2 s-1
    mu, speed = rho / n, 0.5 * (n[1:] + n[:-1]) * slowest / atm.dzi
    limit = 2 * np.min(speed * np.minimum(mu[1:], mu[:-1]))
    change = np.zeros_like(y)
    # what enters or leaves at the top flows through every face
    change[-1, WATER] = -direction * strength * limit / MASS[WATER] / layer_heights(atm)[-1]
    _, matrix, _ = mass_flow(change, y, atm, GAS_MASS)
    i = np.arange(NZ - 1)
    heights = layer_heights(atm)
    from_below = matrix[i + 1, i] * heights[1:] + speed / n[:-1]
    from_above = matrix[i, i + 1] * heights[:-1] + speed / n[1:]
    assert np.all(from_below >= -1e-12 * speed / n[:-1])
    assert np.all(from_above >= -1e-12 * speed / n[1:])
    share = matrix[i + 1, i] * heights[1:] * rho[:-1], matrix[i, i + 1] * heights[:-1] * rho[1:]
    flow = direction * strength * limit
    np.testing.assert_allclose(share[0] - share[1], flow, atol=1e-9 * limit)
    if 0 < strength < 1:
        np.testing.assert_allclose(share[0], -share[1], rtol=1e-9)
    if strength > 100:  # nearly all of it from upstream
        upstream = share[0] if direction > 0 else -share[1]
        np.testing.assert_allclose(upstream, flow, rtol=0.2)


@pytest.mark.physics_invariant
def test_the_mass_of_a_wind_leaves_sideways():
    """A wind changes a mixed column in no layer, and it brings no gas through the bottom.

    The wind carries every gas with the density of the layer from which it comes. Where it brings
    more mass into a layer than it takes out, the difference leaves with the mixture of the layer.
    """
    atm, y = _column(11, wind=100.0)
    n = y[:, GAS].sum(axis=1)
    mixed = n[:, None] * (y[0] / n[0])
    for density, same in ((mixed, True), (y, False)):
        carried = _change(_wind_flux(density, atm), atm)
        total, matrix, _ = mass_flow(carried, density, atm, GAS_MASS)
        sideways = -(carried[:, GAS] @ MASS[GAS]) / (density[:, GAS] @ MASS[GAS])
        np.testing.assert_allclose(
            matrix, np.diag(sideways), atol=1e-12 * np.abs(sideways).max()
        )
        assert (np.abs(total).max() < 1e-12 * np.abs(carried).max()) == same


@pytest.mark.physics_invariant
def test_the_flow_takes_no_condensate_from_a_layer_without_it():
    """Condensates have no molecular diffusion, so only the eddies limit the mean of 2 layers.

    Ice is in the top layer only, and the gas flows up. The layer below has no ice to give.
    """
    atm, y = _column(29, speed=1.0, molecular=1e5)
    atm.Dzz[:, SOLID] = 0.0
    y[:-1, SOLID] = 0.0
    change = _change(_eddy_flux(y, atm), atm)
    change[-1, WATER] -= 1e18 / layer_heights(atm)[-1]
    total, matrix, _ = mass_flow(change, y, atm, GAS_MASS)
    assert total[-2, SOLID] >= 0
    assert (matrix @ y)[-2, TRACER] != 0


def _held(y, atm, cloud):
    """Rules of `WaterHold` for water in the layers `cloud`, with eddy mixing only."""
    start = SimpleNamespace(y=y.copy(), ymix=y / y[:, GAS].sum(axis=1)[:, None])
    atoms = np.zeros((MASS.size, 2))
    atoms[WATER] = 2.0, 1.0
    return WaterHold([np.array(cloud)], start, atm, WATER, atoms, use_moldiff=False)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('flux', [0.0, 1e13])
def test_only_dry_gas_flows_through_a_held_cloud(flux):
    """The water of the cloud stays, no layer gains mass, and mixed dry gas is at rest there.

    Water leaves through the top. In the cloud it goes up by the rule of the rain, which brings
    the same mass of water up through each face of the cloud, and dry gas takes its place on the
    way down. The layer below the cloud pays the water.
    """
    atm, y = _column(13)
    cloud = [3, 4, 5]
    y[:, SOLID] = 0.0
    x = np.r_[[0.5] * 3, 0.3, 0.1, 0.02, 0.02, 0.02]  # of water
    n = y[:, GAS].sum(axis=1)
    dry = np.array([0.6, 0.0, 0.1, 0.0, 0.3, 0.0])
    y = n[:, None] * ((1 - x)[:, None] * dry)
    y[:, WATER] = n * x
    hold = _held(y, atm, cloud)
    transport = _change(_eddy_flux(y, atm), atm)
    transport[-1, WATER] -= flux / layer_heights(atm)[-1]
    change = hold.tendency(y, atm, transport.ravel()).reshape(y.shape)
    total, *_ = mass_flow(change, y, atm, GAS_MASS, hold)
    size = _size(transport, atm)
    heights = layer_heights(atm)
    assert np.all(total[cloud, WATER] == 0)
    assert np.all(np.abs(_net_mass(total, atm)) < 1e-12 * size)
    dry_change = total[:, [0, 2, 4]] / dry[[0, 2, 4]]
    assert np.ptp(dry_change, axis=1).max() < 1e-10 * np.abs(transport).max()
    if flux == 0:
        assert np.abs(total).max() < 1e-12 * np.abs(transport).max()
    else:
        # the dry gas goes down with the mass of the water that goes up through the cloud
        lost = flux * MASS[WATER]
        rho = y[:, GAS] @ MASS[GAS]
        through = lost - lost * (y[5, WATER] / rho[5]) * MASS[WATER]
        dry_mass = heights * (total[:, [0, 2, 4]] @ MASS[[0, 2, 4]])
        assert dry_mass[-2:].sum() == pytest.approx(through, rel=1e-6)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('flux', [1e14, 1e17, 1e20])
def test_the_flow_takes_only_gas_that_the_layer_below_a_held_cloud_has(flux):
    """In a cloud with 50 % of water the dry gas alone sets how much flow the mixing allows.

    The tracer is above the cloud base only, and the gas flows up through the cloud. So the layer
    below the base can gain this gas but not lose it.
    """
    atm, y = _column(31)
    cloud = [3, 4, 5]
    y[:, SOLID] = 0.0
    dry = [i for i in GAS if i != WATER]
    y[:, WATER] = y[:, dry].sum(axis=1)
    y[:3, TRACER] = 0.0
    hold = _held(y, atm, cloud)
    transport = _change(_eddy_flux(y, atm), atm)
    transport[-1, 0] -= flux / layer_heights(atm)[-1]
    change = hold.tendency(y, atm, transport.ravel()).reshape(y.shape)
    total, matrix, _ = mass_flow(change, y, atm, GAS_MASS, hold)
    assert np.all(total[:3, TRACER] >= 0)
    assert np.abs(matrix @ y).max() > 0


@pytest.mark.physics_invariant
def test_a_gas_that_moves_only_above_the_layers_that_hold_it_stops_no_run():
    """The other gases of the held layers move by the flow alone, which closes to its round-off."""
    atm, y = _column(29)
    mass, trap = GAS_MASS.copy(), 4
    mass[:trap, WATER] = 0
    change = np.zeros_like(y)
    change[trap:, WATER] = 1e12 / layer_heights(atm)[trap:]  # brought up through the trap
    total, *_ = mass_flow(change, y, atm, mass)
    gain = _net_mass(total, atm, mass)
    size = _size(total, atm)
    assert np.all(np.abs(gain[trap:]) <= 1e-12 * size)
    assert np.abs(gain[: trap - 1]).max() <= 1e-12 * size
    assert gain[trap - 1] > 1e-3 * size


def test_a_flow_that_does_not_close_stops_the_run(monkeypatch):
    """The routine compares its result with the mass that moves in the layers.

    A density below 0 comes from a step that is too long. The error control repeats such a step.
    """
    atm, y = _column(17)
    change = _change(_eddy_flux(y, atm), atm)
    mass_flow(change, y, atm, GAS_MASS)
    monkeypatch.setattr(module, 'MAX_NET_MASS', -1.0)
    with pytest.raises(RuntimeError, match='Transport brings .* into layer'):
        mass_flow(change, y, atm, GAS_MASS)
    y[2, TRACER] = -1.0
    mass_flow(change, y, atm, GAS_MASS)


def test_an_error_in_a_thin_layer_stops_the_run():
    """Mass that appears in the top layer stops the run, also when dense layers below move far more.

    The rule of a held cloud makes this mass here, 1e-3 of what mixing moves in the layer. The
    lowest layer moves 1e12 times more.
    """
    atm, y = _column(23)
    y *= 10.0 ** -np.linspace(0, 14, NZ)[:, None]
    change, thin = _change(_eddy_flux(y, atm), atm), []

    def give_back(water, heights):
        water[-1] += sum(thin)

    hold = SimpleNamespace(interfaces=np.array([], int), water=WATER, give_back=give_back)
    mass_flow(change, y, atm, GAS_MASS, hold)
    moved = np.abs(change) @ np.where(np.arange(MASS.size) == SOLID, 0, MASS)
    assert moved[0] > 1e12 * moved[-1] > 0
    thin.append(1e-3 * moved[-1] / MASS[WATER])
    with pytest.raises(RuntimeError, match='Transport brings .* into layer 7'):
        mass_flow(change, y, atm, GAS_MASS, hold)
