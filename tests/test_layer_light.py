"""Light in the layers: the photons that the gas uses and the share of light that is scattered."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest
from scipy.linalg import expm

from vulcan import Config, op
from vulcan.chem_funs import ni, spec_list
from vulcan.phy_const import hc, kb

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

BINS = np.linspace(100.0, 200.0, 32)  # [nm]
STAR = np.linspace(1.0, 50.0, 32)  # light at the top [erg cm-2 s-1 nm-1]


def _light(cfg, y, dz, calls=1, star=STAR, **gases):
    """Optical depth and fluxes of a column with the densities `y` [cm-3] and heights `dz` [cm].

    `gases` has the gases that light splits (`photo_sp`) or ionises (`ion_sp`), and the cross
    sections [cm2] `cross`, `cross_T` (one row per layer) and `cross_scat`. `star` is the light at
    the top [erg cm-2 s-1 nm-1], and `calls` the number of times that `compute_flux` runs.
    """
    no_gases = {'photo_sp': [], 'ion_sp': [], 'cross': {}, 'cross_T': {}, 'cross_scat': {}}
    flux = {name: np.zeros((cfg.nz + 1, BINS.size)) for name in ('tau', 'dflux_u', 'dflux_d')}
    var = SimpleNamespace(
        y=y,
        ymix=y / y.sum(axis=1, keepdims=True),
        bins=BINS,
        sflux_top=star,
        aflux=np.zeros((cfg.nz, BINS.size)),
        **flux,
        **(no_gases | gases),
    )
    solver = op.Ros2(cfg)
    solver.compute_tau(var, SimpleNamespace(dz=dz))
    for _ in range(calls):
        solver.compute_flux(var, None)
    return var


def _column(nz, empty=()):
    """Densities [cm-3], heights [cm] and edges [dyn cm-2] of `nz` layers in 10 decades of pressure.

    The column has 1000 K and 0.1 % of water in H2; the layers `empty` have no water.
    """
    p = np.geomspace(1e8, 1e-2, nz + 1)
    y = np.zeros((nz, ni))
    y[:, spec_list.index('H2')] = np.sqrt(p[1:] * p[:-1]) / kb / 1000.0
    y[:, spec_list.index('H2O')] = 1e-3 * y.sum(axis=1)
    y[list(empty), spec_list.index('H2O')] = 0.0
    return y, 4e7 * np.log(p[:-1] / p[1:]), p


def _absorber(nz, angle, empty=()):
    """Light in a column (`_column`) whose water absorbs, with the star at `angle` [degrees].

    The cross sections are 0 and 1e-30 to 1e-15 cm2, so the column
    is transparent in the first bins and black in the last. By the law of Beer a layer with the
    vertical optical depth t takes cos(a) F_top (1 - exp(-t / cos(a))) out of a beam at the angle
    a, per cm2 of the surface.

    Returns
    -------
    SimpleNamespace
        Per layer and bin [cm-2 s-1 nm-1]: the actinic flux `flux` of VULCAN and the beam `top` at
        the top of the layer; the photons `used` with this flux, `lost` by the law of Beer, and
        `edges` with the mean of the beam at the 2 edges. `depth` is t, `p` the pressure at the
        edges [dyn cm-2].
    """
    cfg = Config()
    cfg.nz, cfg.sl_angle, cfg.scat_sp, cfg.T_cross_sp = nz, np.deg2rad(angle), [], []
    y, dz, p = _column(nz, empty)
    cross = np.r_[0.0, np.geomspace(1e-30, 1e-15, BINS.size - 1)]
    var = _light(cfg, y, dz, photo_sp=['H2O'], cross={'H2O': cross})

    depth = cross * (y[:, spec_list.index('H2O')] * dz)[:, None]
    cos = np.cos(cfg.sl_angle)
    above = np.r_[np.cumsum(depth[::-1], axis=0)[::-1][1:], np.zeros((1, BINS.size))]
    top = STAR * BINS / hc * np.exp(-above / cos)  # [photons cm-2 s-1 nm-1], across the beam
    lost = -cos * top * np.expm1(-depth / cos)
    edges = depth * top * (1 + np.exp(-depth / cos)) / 2
    return SimpleNamespace(
        flux=var.aflux,
        top=top,
        used=var.aflux * depth,
        lost=lost,
        edges=edges,
        depth=depth,
        p=p,
    )


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize('empty', [(), (0, 7, 8, -1)])
@pytest.mark.parametrize('angle', [0.0, 60.0])
@pytest.mark.parametrize('nz', [30, 50, 100])
def test_a_layer_uses_the_photons_that_the_beam_loses(nz, angle, empty):
    """Law of Beer in thin, black and empty layers, with the star overhead and at 60 degrees.

    A layer that absorbs nothing has the light at its top.
    """
    c = _absorber(nz, angle, empty)
    np.testing.assert_allclose(c.used, c.lost, rtol=1e-10, atol=1e-290)
    clear = c.depth == 0
    assert clear[:, 0].all() and clear[list(empty)].all()
    np.testing.assert_allclose(c.flux[clear], c.top[clear], rtol=1e-10, atol=1e-290)
    np.testing.assert_allclose(
        c.edges[:, 1], c.lost[:, 1], rtol=1e-9
    )  # the same in thin layers
    assert np.any(c.edges > 10 * c.lost) and np.all(c.edges >= c.lost * (1 - 1e-12))


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_photons_used_do_not_depend_on_the_number_of_layers(validation_plot):
    """A black column uses all the light that enters it, with 20 layers or with 400.

    The mean of the flux at the 2 edges of a layer is too large by (s / 2) coth(s / 2), with s
    the optical depth of the layer along the beam.
    """
    band, number = 24, np.array([20, 30, 50, 100, 200, 400])  # cross section 3.2e-19 cm2
    columns = [_absorber(nz, 60.0) for nz in number]
    entering = np.cos(np.deg2rad(60.0)) * STAR[band] * BINS[band] / hc
    for c in columns:
        np.testing.assert_allclose(c.used[:, band], c.lost[:, band], rtol=1e-10, atol=1e-290)
    vulcan = np.array([c.used[:, band].sum() for c in columns]) / entering
    mean = np.array([c.edges[:, band].sum() for c in columns]) / entering
    np.testing.assert_allclose(vulcan, 1.0, rtol=1e-10)
    assert np.all(np.diff(mean) < 0)
    assert mean[1] > 1.05 and mean[-1] < 1.001

    def figure():
        import matplotlib.pyplot as plt

        fig, (left, right) = plt.subplots(1, 2, figsize=(8.0, 4.2), layout='constrained')
        c = columns[1]
        used, lost, edges = (100 * x[:, band] / entering for x in (c.used, c.lost, c.edges))
        p = c.p / 1e6  # [bar]
        middle = np.sqrt(p[1:] * p[:-1])
        left.plot(edges, middle, ':', label='mean of the 2 edges')
        left.plot(lost, middle, '-', label='law of Beer')
        left.plot(used, middle, 'o', mfc='none', label='VULCAN')
        left.set(yscale='log', ylim=(1e-2, 1e-8), xlabel='Light used per layer [%]')
        left.set(ylabel='Pressure [bar]')
        right.plot(number, 100 * mean, ':', number, 0 * number + 100.0, '-')
        right.plot(number, 100 * vulcan, 'o', mfc='none')
        right.set(xscale='log', xlabel='Number of layers')
        right.set(ylabel='Light used in total [%]')
        for ax in (left, right):
            ax.minorticks_off()
        left.set_yticks([1e-2, 1e-5, 1e-8])
        right.set_xticks([20, 100, 400], ['20', '100', '400'])
        fig.legend(loc='outside upper center', ncol=3)
        return fig

    validation_plot(figure, 'layer_light')


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'photo, ion, by_temperature',
    [
        (['H2O'], [], []),
        (['H2O'], ['CO', 'H2O'], []),
        (['CO2', 'H2O'], [], ['CO2']),
        (['CO2', 'H2O'], ['CO', 'CO2'], ['CO2']),
    ],
)
def test_the_scattered_share_belongs_to_the_optical_depth(photo, ion, by_temperature):
    """The albedo of a layer is the part of its optical depth that comes from scattering.

    Gases that light only ionises and cross sections that depend on temperature count in both.
    `compute_flux` keeps the albedo w as zeta_p = (1 + sqrt(1 - w)) / 2.
    """
    cfg = Config()
    cfg.nz, cfg.scat_sp, cfg.T_cross_sp = 12, ['H2', 'He'], by_temperature
    rng = np.random.default_rng(7)
    y = np.zeros((cfg.nz, ni))
    for sp, share in {'H2': 0.8, 'He': 0.15, 'H2O': 0.02, 'CO': 0.02, 'CO2': 0.01}.items():
        y[:, spec_list.index(sp)] = share * np.geomspace(1e19, 1e12, cfg.nz)
    cross = {sp: 10 ** rng.uniform(-27, -21, BINS.size) for sp in ('H2O', 'CO', 'CO2')}
    warm = {sp: cross[sp] * np.linspace(5, 50, cfg.nz)[:, None] for sp in by_temperature}
    rayleigh = {'H2': 1e-25 * (100 / BINS) ** 4, 'He': 1e-26 * (100 / BINS) ** 4}
    dz = np.linspace(1e6, 3e7, cfg.nz)
    var = _light(
        cfg, y, dz, photo_sp=photo, ion_sp=ion, cross=cross, cross_T=warm, cross_scat=rayleigh
    )

    def depth(sections):
        return sum(y[:, [spec_list.index(sp)]] * dz[:, None] * x for sp, x in sections.items())

    scattered = depth(rayleigh)
    cold = scattered + depth({sp: cross[sp] for sp in {*photo, *ion}})
    total = scattered + depth({sp: (cross | warm)[sp] for sp in {*photo, *ion}})
    albedo = 1 - (2 * var.zeta_p - 1) ** 2
    np.testing.assert_allclose(-np.diff(var.tau, axis=0), total, rtol=1e-9)
    np.testing.assert_allclose(albedo, scattered / total, rtol=0, atol=1e-12)
    assert 0 < albedo.min() < 0.05 and 0.3 < albedo.max() < 1
    assert not by_temperature or np.abs(albedo - scattered / cold).max() > 0.1


def _scattering(absorbed, scattered, angle, parts=1):
    """Light in layers with the given optical depths, with the star at `angle` [degrees].

    `absorbed` and `scattered` have 1 row per layer and 1 value per bin of `BINS`; `parts` divides
    each layer into equal thinner ones. `compute_flux` runs 1 time.

    Returns
    -------
    SimpleNamespace
        Per layer and bin [cm-2 s-1 nm-1]: the actinic flux `flux`, the photons `used` with it, and
        those `absorbed`: the net flux at the top of the layer less the one at its bottom.
        `entering` is the light at the top of the column, per cm2 of the surface. Per edge and bin
        [erg cm-2 s-1 nm-1]: the scattered light `up` and `down`, and the direct `beam`.
    """
    cfg = Config()
    cfg.nz, cfg.sl_angle = len(absorbed) * parts, np.deg2rad(angle)
    cfg.scat_sp, cfg.T_cross_sp = ['H2'], ['H2O']
    y = np.zeros((cfg.nz, ni))
    y[:, spec_list.index('H2')] = np.repeat(scattered.max(axis=1), parts)
    y[:, spec_list.index('H2O')] = 1.0
    share = scattered.max(axis=0) / scattered.max()
    np.testing.assert_allclose(scattered, scattered.max(axis=1, keepdims=True) * share)
    warm = np.repeat(absorbed, parts, axis=0)
    var = _light(
        cfg,
        y,
        np.full(cfg.nz, 1 / parts),
        photo_sp=['H2O'],
        cross_T={'H2O': warm},
        cross_scat={'H2': share},
    )
    photons = BINS / hc
    beam = np.cos(cfg.sl_angle) * var.sflux
    net = (beam + var.dflux_d - var.dflux_u) * photons
    return SimpleNamespace(
        flux=var.aflux,
        used=var.aflux * warm / parts,
        absorbed=np.diff(net, axis=0),
        entering=beam[-1] * photons,
        up=var.dflux_u,
        down=var.dflux_d,
        beam=beam,
    )


def _cases():
    """Optical depths of 30 layers for absorption and for scattering, from the bottom to the top."""
    thin = np.geomspace(1e4, 1e-6, 30)[:, None] * np.ones(BINS.size)
    colour = np.geomspace(0.01, 1.0, BINS.size)
    wet = np.where(np.arange(30) < 24, 1e4, 1.0)[:, None]  # a dry gas on a wet one
    cloud = np.where(abs(np.arange(30) - 20) < 3, 20.0, 1e-3)[:, None]
    return {
        'constant composition': (0.05 * thin, 0.95 * thin * colour),
        'dry gas on a wet one': (1e-4 * wet * thin, 1e-2 * thin * colour),
        'cloud that scatters': (1e-2 * thin, cloud * colour),
    }


@pytest.mark.physics_invariant
@pytest.mark.parametrize('angle', [0.0, 48.0, 80.0])
@pytest.mark.parametrize('g', [0.0, -0.3, 0.8])
def test_1_call_solves_the_scattered_light_of_the_whole_column(g, angle, monkeypatch):
    """1 call gives the light at the edges that 1 dense linear system for the column gives.

    The system comes from the 2-stream equations, not from their solution in the code. U and D are
    the scattered light up and down, B the direct beam, t the optical depth downwards, w the
    albedo, g the asymmetry factor and e the Eddington coefficient:

        d(U + D)/dt = ((1 - w g) (U - D) + w g B) / e
        d(U - D)/dt = (1 - w) (U + D) / e - w B / mu
        dB/dt = -B / mu

    A matrix exponential takes (U, D, B) from the top of a layer to its bottom.
    """
    monkeypatch.setattr(op, 'ag0', g)
    # no layer is within 0.5 % of (1 - w) (1 - w g) (mu / e)^2 = 1, where round-off errors grow
    rng = np.random.default_rng(114)
    colour = np.geomspace(1e-3, 1.0, BINS.size)
    scattered = rng.uniform(0.05, 1.5, (40, 1)) * colour[::-1]
    absorbed = 10 ** rng.uniform(-4, 0, (40, 1)) * colour
    c = _scattering(absorbed, scattered, angle)
    nz, mu, e = 40, np.cos(np.deg2rad(angle)), Config().edd
    sums = np.array([[1, 1, 0], [1, -1, 0], [0, 0, 1]])  # U + D, U - D and B
    for k in range(BINS.size):
        system, known = np.eye(3 * (nz + 1)), np.zeros(3 * (nz + 1))
        for j in range(nz):
            depth = absorbed[j, k] + scattered[j, k]
            w = scattered[j, k] / depth
            slope = [
                [0, (1 - w * g) / e, w * g / e],
                [(1 - w) / e, 0, -w / mu],
                [0, 0, -1 / mu],
            ]
            layer = np.linalg.solve(sums, expm(depth * np.array(slope)) @ sums)
            system[3 * j : 3 * j + 3, 3 * j + 3 : 3 * j + 6] = -layer
        system[3 * nz] = np.eye(3 * (nz + 1))[0]  # U = 0 at the bottom; D = 0 and B at the top
        known[-1] = c.beam[-1, k]
        up, down, beam = np.linalg.solve(system, known).reshape(-1, 3).T
        np.testing.assert_allclose(c.up[:, k], up, rtol=1e-10, atol=1e-14 * known[-1])
        np.testing.assert_allclose(c.down[:, k], down, rtol=1e-10, atol=1e-14 * known[-1])
        np.testing.assert_allclose(c.beam[:, k], beam, rtol=1e-10, atol=1e-14 * known[-1])
    np.testing.assert_allclose(c.used, c.absorbed, rtol=1e-10, atol=1e-12 * c.entering.max())
    assert np.any(c.up[-1] > 0.7 * c.beam[-1])  # so light changes its direction many times


@pytest.mark.physics_invariant
@pytest.mark.parametrize('angle', [0.0, 48.0, 80.0])
@pytest.mark.parametrize('case', _cases())
def test_a_layer_that_scatters_uses_the_photons_it_absorbs(case, angle):
    """The gas uses the net flux that a layer keeps, whatever the share of scattered light."""
    c = _scattering(*_cases()[case], angle)
    np.testing.assert_allclose(c.used, c.absorbed, rtol=1e-10, atol=1e-12 * c.entering.max())
    total = c.used.sum(axis=0)
    np.testing.assert_allclose(total, c.absorbed.sum(axis=0), rtol=1e-10)
    assert np.all(total < c.entering)
    assert np.all(c.flux >= 0)  # 0 only where a depth of 1e4 leaves no light


@pytest.mark.physics_invariant
@pytest.mark.parametrize('angle', [0.0, 48.0, 80.0])
def test_the_light_of_a_layer_is_the_mean_of_its_parts(angle):
    """A thick layer has the mean light of 20 thinner ones, also with a mix of both processes."""
    rng = np.random.default_rng(4)
    absorbed = 10 ** rng.uniform(-3, 0.7, (5, BINS.size))
    scattered = rng.uniform(0.1, 3, (5, 1)) * np.geomspace(1e-3, 1, BINS.size)
    whole, parts = (_scattering(absorbed, scattered, angle, n) for n in (1, 20))
    mean = parts.flux.reshape(5, 20, -1).mean(axis=1)
    np.testing.assert_allclose(whole.flux, mean, rtol=1e-8)
    assert (absorbed + scattered).max() > 4


@pytest.mark.physics_invariant
@pytest.mark.parametrize('angle', [0.0, 60.0, 80.0])
def test_the_light_has_no_jump_when_the_absorption_goes_to_0(angle):
    """The light changes by less than 1 % between depths that differ by 1.5 times or less.

    In 1 case the optical depth of a layer goes to 0, in the other its absorption.
    """
    small = np.geomspace(1e-17, 1e-3, BINS.size)
    for absorbed, scattered in ((0.5 * small, 0.5 * small), (small, 0 * small + 0.3)):
        c = _scattering(np.tile(absorbed, (3, 1)), np.tile(scattered, (3, 1)), angle)
        light = c.flux / c.entering
        assert np.abs(np.diff(light, axis=1) / light[:, 1:]).max() < 0.01
        np.testing.assert_allclose(light[:, 0], light[:, 1], rtol=1e-6)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('angle', [0.0, 60.0])
def test_an_empty_layer_between_2_clouds_has_the_light_at_its_edges(angle):
    """A layer without gas that absorbs or scatters has the same light at its top and bottom."""
    depth = np.array([[1.0], [0.0], [1.0]]) * np.geomspace(1e-3, 3.0, BINS.size)
    c = _scattering(0.1 * depth, depth, angle)
    edges = (c.up + c.down) / Config().edd + c.beam / np.cos(np.deg2rad(angle))
    np.testing.assert_allclose(edges[1], edges[2], rtol=1e-12)
    np.testing.assert_allclose(c.flux[1], edges[1] * BINS / hc, rtol=1e-12)
    assert np.any(c.up[1] > 0.1 * c.beam[1])


@pytest.mark.physics_invariant
@pytest.mark.parametrize('star', [0.0, 1e-13, 1.0])
def test_the_light_stays_the_same_when_the_gas_does(star):
    """A second call gives the same light, so its change is 0.

    With `star` = 1 all bins are bright at the top. In the 2 other cases no layer gets
    `flux_atol` = 1 photon cm-2 s-1 nm-1: the light at the top is 0, or 0.005 to 0.5 of it.
    """
    cfg = Config()
    cfg.nz, cfg.scat_sp, cfg.T_cross_sp = 30, ['H2'], []
    y, dz, _ = _column(cfg.nz)
    cross = {'H2O': np.full(BINS.size, 1e-20)}
    scatter = {'H2': np.full(BINS.size, 1e-24)}
    var = _light(cfg, y, dz, 2, star * STAR, photo_sp=['H2O'], cross=cross, cross_scat=scatter)
    assert var.aflux_change == 0
    assert np.all(var.aflux >= 0)
    assert (
        (var.aflux[-1] > cfg.flux_atol).all()
        == (var.aflux.max() > cfg.flux_atol)
        == (star == 1)
    )
    assert (var.aflux[-1] > 0).all() == (star > 0)


@pytest.mark.physics_invariant
def test_a_missing_value_in_the_star_light_is_never_steady():
    """A NaN in 1 wavelength bin gives a change that is below no limit."""
    cfg = Config()
    cfg.nz, cfg.scat_sp, cfg.T_cross_sp = 30, [], []
    y, dz, _ = _column(cfg.nz)
    star = np.where(BINS == BINS[5], np.nan, STAR)
    var = _light(cfg, y, dz, 2, star, photo_sp=['H2O'], cross={'H2O': np.zeros(BINS.size)})
    assert np.isfinite(np.delete(var.aflux, 5, axis=1)).all()
    assert not var.aflux_change < np.inf
