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


def _light(cfg, y, dz, star=STAR, **gases):
    """Optical depth and fluxes of a column with the densities `y` [cm-3] and heights `dz` [cm].

    `gases` has the gases that light splits (`photo_sp`) or ionises (`ion_sp`), and the cross
    sections [cm2] `cross`, `cross_T` (one row per layer) and `cross_scat`. `star` is the light at
    the top [erg cm-2 s-1 nm-1].
    """
    no_gases = {'photo_sp': [], 'ion_sp': [], 'cross': {}, 'cross_T': {}, 'cross_scat': {}}
    flux = {name: np.zeros((cfg.nz + 1, BINS.size)) for name in ('tau', 'dflux_u', 'dflux_d')}
    var = SimpleNamespace(
        y=y,
        ymix=y / y.sum(axis=1, keepdims=True),
        bins=BINS,
        aflux=np.zeros((cfg.nz, BINS.size)),
        **flux,
        **(no_gases | gases),
    )
    op.Ros2(cfg).compute_tau(var, SimpleNamespace(dz=dz))
    return _shine(cfg, var, star)


def _shine(cfg, var, star):
    """Compute the light in the column `var` again, with the light `star` at its top."""
    var.sflux_top = star
    op.Ros2(cfg).compute_flux(var, None)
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
        right.plot(number, 100 * mean, ':', number, np.full(number.shape, 100.0), '-')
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

    def depth(sections, gases):
        return sum(y[:, [spec_list.index(sp)]] * dz[:, None] * sections[sp] for sp in gases)

    scattered = depth(rayleigh, rayleigh)
    cold = scattered + depth(cross, {*photo, *ion})
    total = scattered + depth(cross | warm, {*photo, *ion})
    albedo = 1 - (2 * var.zeta_p - 1) ** 2
    np.testing.assert_allclose(-np.diff(var.tau, axis=0), total, rtol=1e-9)
    np.testing.assert_allclose(albedo, scattered / total, rtol=0, atol=1e-12)
    assert 0 < albedo.min() < 0.05 and 0.3 < albedo.max() < 1
    assert not by_temperature or np.abs(albedo - scattered / cold).max() > 0.1


def _scattering(absorbed, scattered, angle, parts=1):
    """Light in layers with the given optical depths, with the star at `angle` [degrees].

    `absorbed` and `scattered` have 1 row per layer and 1 value per bin of `BINS`; `parts` divides
    each layer into equal thinner ones.

    Returns
    -------
    SimpleNamespace
        Per layer and bin, in units of the photons that enter the column per cm2 of the surface:
        the actinic flux `flux`, the photons `used` with it, and those `kept`: the net flux at the
        top of the layer less the one at its bottom. Per edge and bin, in the same units: the
        scattered light `up` and `down`, and the direct `beam`. `zeta_p` is (1 + sqrt(1 - w)) / 2
        with the albedo w.
    """
    cfg = Config()
    cfg.nz, cfg.sl_angle = len(absorbed) * parts, np.deg2rad(angle)
    cfg.scat_sp, cfg.T_cross_sp = ['H2'], ['H2O']
    y = np.zeros((cfg.nz, ni))
    peak = scattered.max(axis=1)
    y[:, spec_list.index('H2')] = np.repeat(peak, parts)
    y[:, spec_list.index('H2O')] = 1.0
    share = scattered.max(axis=0) / (scattered.max() or 1.0)
    np.testing.assert_allclose(scattered, peak[:, None] * share)
    warm = np.repeat(absorbed, parts, axis=0)
    var = _light(
        cfg,
        y,
        np.full(cfg.nz, 1 / parts),
        photo_sp=['H2O'],
        cross_T={'H2O': warm},
        cross_scat={'H2': share},
    )
    mu = np.cos(cfg.sl_angle)
    entering = mu * STAR
    beam, up, down = mu * var.sflux / entering, var.dflux_u / entering, var.dflux_d / entering
    flux = var.aflux * hc / BINS / entering
    return SimpleNamespace(
        flux=flux,
        used=flux * warm / parts,
        kept=np.diff(beam + down - up, axis=0),
        up=up,
        down=down,
        beam=beam,
        zeta_p=var.zeta_p,
    )


def _dense(absorbed, scattered, angle, g):
    """Light in the layers of `_scattering` from 1 linear system for each bin.

    The system comes from the 2-stream equations, not from their solution in the code. U and D are
    the scattered light up and down, B the direct beam, I the sum of the light up to the optical
    depth t from the top, w the albedo, g the asymmetry factor, e the Eddington coefficient:

        d(U + D)/dt = ((1 - w g) (U - D) + w g B) / e
        d(U - D)/dt = (1 - w) (U + D) / e - w B / mu
        dB/dt = -B / mu
        dI/dt = (U + D) / e + B / mu

    A matrix exponential takes (U, D, B, I) from the top of a layer to its bottom.

    Returns
    -------
    tuple
        `up`, `down`, `beam` and `flux` as in `_scattering`.
    """
    nz, mu, e = len(absorbed), np.cos(np.deg2rad(angle)), Config().edd
    sums = np.array([[1, 1, 0, 0], [1, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])  # U + D, U - D
    edges, flux = np.zeros((3, nz + 1, BINS.size)), np.zeros((nz, BINS.size))
    for k in range(BINS.size):
        depth = absorbed[:, k] + scattered[:, k]
        w = np.minimum(scattered[:, k] / depth, 1 - 1e-8)  # the largest albedo of the code
        share = np.maximum(absorbed[:, k] / depth, 1e-8)  # 1 - w without a loss of digits
        slope = np.zeros((nz, 4, 4))
        slope[:, 0, 1], slope[:, 0, 2] = (1 - w * g) / e, w * g / e
        slope[:, 1, 0], slope[:, 1, 2] = share / e, -w / mu
        slope[:, 2:, 2] = -1 / mu, 1 / mu
        slope[:, 3, 0] = 1 / e
        layer = np.linalg.solve(sums, expm(depth[:, None, None] * slope) @ sums)
        system, known = np.eye(3 * (nz + 1)), np.zeros(3 * (nz + 1))
        for j in range(nz):
            system[3 * j : 3 * j + 3, 3 * j + 3 : 3 * j + 6] = -layer[j, :3, :3]
        system[-3, [0, -3]] = 1, 0  # U = 0 at the bottom; D = 0 and B = 1 at the top
        known[-1] = 1
        light = np.linalg.solve(system, known).reshape(-1, 3)
        edges[..., k] = light.T
        flux[:, k] = np.einsum('ji,ji->j', layer[:, 3, :3], light[1:]) / depth
    return *edges, flux


def _columns(angle):
    """Optical depths of 40 layers for absorption and for scattering.

    With `equal decay` the beam and the scattered light of each layer fade at the same rate:
    (1 - w) (mu / e)^2 = 1 for the albedo w. More than 60 degrees from the vertical no star does
    this, and `equal decay` has w = 0.5 there.
    """
    rng = np.random.default_rng(3)
    ones, colour = np.ones((40, BINS.size)), np.geomspace(1e-3, 1.0, BINS.size)
    layers = rng.uniform(0.05, 1.5, (40, 1))
    fade = (Config().edd / np.cos(np.deg2rad(angle))) ** 2 if angle <= 60 else 0.5
    thin = np.geomspace(1e-14, 1e-4, BINS.size) * ones
    wet = np.where(np.arange(40) < 12, 2.0, 0.01)[:, None]  # a dry gas on a wet one
    cloud = np.where(abs(np.arange(40) - 25) < 2, 1.0, 0.01)[:, None]
    return {
        'both': (10 ** rng.uniform(-4, 0, (40, 1)) * colour, layers * colour[::-1]),
        'equal decay': (fade * layers * ones, (1 - fade) * layers * ones),
        'no scattering': (layers * colour, 0.0 * ones),
        'hardly any scattering': (layers / 3 * ones, layers * 1e-3 * colour**9),
        'hardly any absorption': (1e-17 * colour**-5 * ones, 0.3 * ones),
        'thin layers': (2e-8 * thin, thin),
        'cloud': (wet * ones, cloud * ones),
    }


def _cases():
    """Optical depths of 30 layers for absorption and for scattering, from the bottom to the top."""
    thin = np.geomspace(1e4, 1e-6, 30)[:, None] * np.ones(BINS.size)
    colour = np.geomspace(0.01, 1.0, BINS.size)
    wet = np.where(np.arange(30) < 8, 1e4, 1.0)[:, None]  # depth 39 in the first wet layer
    cloud = np.where(abs(np.arange(30) - 20) < 3, 20.0, 1e-3)[:, None]
    return [
        pytest.param(0.05 * thin, 0.95 * thin * colour, id='constant composition'),
        pytest.param(1e-4 * wet * thin, 1e-2 * thin * colour, id='dry gas on a wet one'),
        pytest.param(1e-2 * thin, cloud * colour, id='cloud that scatters'),
    ]


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize('angle', [0.0, 48.0, 60.0, 80.0])
@pytest.mark.parametrize(
    'case, g', [('both', -0.3), ('both', 0.8), *((case, 0.0) for case in _columns(0.0))]
)
def test_1_call_solves_the_scattered_light_of_the_whole_column(case, g, angle, monkeypatch):
    """1 call gives the light of 1 dense linear system, at the edges and as the mean of a layer."""
    monkeypatch.setattr(op, 'ag0', g)
    absorbed, scattered = _columns(angle)[case]
    c = _scattering(absorbed, scattered, angle)
    *edges, flux = _dense(absorbed, scattered, angle, g)
    for light, exact in zip((c.up, c.down, c.beam), edges, strict=True):
        # 1e-13 of the brightest edge of the bin, and 1e-16 for the noise of the linear system
        scale = np.abs(exact).max(axis=0) + 1e-3
        np.testing.assert_allclose(light / scale, exact / scale, rtol=1e-10, atol=1e-13)
    np.testing.assert_allclose(c.flux, flux, rtol=1e-10)
    assert g > 0 or min(c.up.min(), c.down.min()) >= 0
    assert case != 'both' or np.any(c.up[-1] > 0.7)  # light changes its direction many times


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize('nz', [1, 40])
def test_a_thick_cloud_that_absorbs_hardly_any_light(nz):
    """A beam at 60 degrees gives the same light as light that already comes from all sides.

    There mu is equal to the Eddington coefficient, so the 2-stream equations need no beam. With
    the absorbed share a, r = sqrt(a), and x = 2 r t for the optical depth t from the bottom, the
    light up is (1 - a) sinh(x) / d and all light down is ((1 + a) sinh(x) + 2 r cosh(x)) / d. Here
    d is the value of the last bracket at the top of the cloud.
    """
    depth, share = np.geomspace(1, 1e5, BINS.size), np.geomspace(1e-6, 2e-8, BINS.size)
    ones, r = np.ones((nz, BINS.size)), np.sqrt(share)
    c = _scattering(share * depth / nz * ones, (1 - share) * depth / nz * ones, 60.0)
    top = 2 * r * depth
    d = (1 + share) * np.sinh(top) + 2 * r * np.cosh(top)
    np.testing.assert_allclose(c.up[-1], (1 - share) * np.sinh(top) / d, rtol=1e-10)
    np.testing.assert_allclose(c.down[0] + c.beam[0], 2 * r / d, rtol=1e-10)
    # the mean of sinh(x) and cosh(x) over a layer is the value in its middle times `bend`
    middle, half = top / nz * (np.arange(nz)[:, None] + 0.5), top / nz / 2
    bend = np.sinh(half) / half
    mean = 4 * bend * (np.sinh(middle) + r * np.cosh(middle)) / d
    np.testing.assert_allclose(c.flux, mean, rtol=1e-10)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_light_around_a_cloud(validation_plot):
    """A cloud over a wet gas sends light back up, and the wet layers use what comes through."""
    absorbed, scattered = _columns(60.0)['cloud']
    c = _scattering(absorbed, scattered, 60.0)
    up, down, beam, flux = _dense(absorbed, scattered, 60.0, 0.0)
    for light, exact in ((c.up, up), (c.down, down), (c.beam, beam), (c.used, absorbed * flux)):
        np.testing.assert_allclose(light, exact, rtol=1e-10, atol=1e-14)
    edges = (up + down) / Config().edd + beam / np.cos(np.deg2rad(60.0))
    mean = absorbed * (edges[1:] + edges[:-1]) / 2
    assert up[-1, 0] > 0.3 and mean[:, 0].sum() > 1.05 * c.used[:, 0].sum()

    def figure():
        import matplotlib.pyplot as plt

        fig, (left, right) = plt.subplots(1, 2, figsize=(7.0, 4.0), layout='constrained')
        top, middle = np.arange(41), np.arange(40) + 0.5
        for name, exact, light in (
            ('direct beam', beam, c.beam),
            ('scattered down', down, c.down),
            ('scattered up', up, c.up),
        ):
            (line,) = left.plot(100 * exact[:, 0], top, label=name)
            left.plot(100 * light[::4, 0], top[::4], 'o', mfc='none', color=line.get_color())
        right.plot(100 * mean[:, 0], middle, ':C3', label='mean of the 2 edges')
        right.plot(100 * absorbed[:, 0] * flux[:, 0], middle, 'C4', label='linear system')
        right.plot(100 * c.used[2::3, 0], middle[2::3], 'oC4', mfc='none', label='VULCAN')
        left.set(xlabel='Light at an edge [%]', ylabel='Layer')
        right.set(xlabel='Light used [%]')
        for ax in (left, right):
            ax.axhspan(24, 27, alpha=0.2, lw=0)
            ax.set(ylim=(0, 40), yticks=[0, 20, 40])
            ax.minorticks_off()
        fig.legend(loc='outside upper center', ncol=3)
        return fig

    validation_plot(figure, 'scattered_light')


@pytest.mark.physics_invariant
@pytest.mark.parametrize('angle', [0.0, 48.0, 80.0])
@pytest.mark.parametrize('absorbed, scattered', _cases())
def test_a_layer_that_scatters_uses_the_photons_it_absorbs(absorbed, scattered, angle):
    """The gas uses the net flux that a layer keeps, whatever the share of scattered light."""
    c = _scattering(absorbed, scattered, angle)
    np.testing.assert_allclose(c.used, c.kept, rtol=1e-10, atol=1e-12)
    total = c.used.sum(axis=0)
    np.testing.assert_allclose(total, c.kept.sum(axis=0), rtol=1e-10)
    assert np.all(total < 1)
    assert np.all(c.flux >= 0)  # 0 only where a depth of 1e4 leaves no light
    edges = (c.up + c.down) / Config().edd + c.beam / np.cos(np.deg2rad(angle))
    mean = absorbed * (edges[1:] + edges[:-1]) / 2
    lit = c.kept > 1e-3
    assert np.any(mean[lit] > 1.9 * c.kept[lit])  # so the mean of the edges would not do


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
@pytest.mark.parametrize('angle', [0.0, 60.0])
def test_an_empty_layer_between_2_clouds_has_the_light_at_its_edges(angle):
    """A layer without gas that absorbs or scatters has the same light at its top and bottom."""
    depth = np.array([[1.0], [0.0], [1.0]]) * np.geomspace(1e-3, 3.0, BINS.size)
    c = _scattering(0.1 * depth, depth, angle)
    edges = (c.up + c.down) / Config().edd + c.beam / np.cos(np.deg2rad(angle))
    np.testing.assert_allclose(edges[1], edges[2], rtol=1e-12)
    np.testing.assert_allclose(c.flux[1], edges[1], rtol=1e-12)
    assert np.all(c.zeta_p[1] == 1)  # an albedo of 0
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
    var = _light(cfg, y, dz, star * STAR, photo_sp=['H2O'], cross=cross, cross_scat=scatter)
    assert _shine(cfg, var, star * STAR).aflux_change == 0
    assert np.all(var.aflux >= 0)
    assert (
        (var.aflux[-1] > cfg.flux_atol).all()
        == (var.aflux.max() > cfg.flux_atol)
        == (star == 1)
    )
    assert (var.aflux[-1] > 0).all() == (star > 0)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('fall, rise, change', [(5.0, 0.5, 4.0), (1.5, 0.1, 0.9)])
def test_the_change_of_the_light_is_the_largest_one_of_the_bright_bins(fall, rise, change):
    """The last light counts only in the change, and only where there is light above `flux_atol`.

    The column is clear, so each layer gets the light of the star, which grows from bin to bin.
    The top layer had `fall` times its new light in the first bin above `flux_atol`, and the lowest
    layer had `rise` times its new light in another. The 2 bins with less light had 100 times as
    much.
    """
    cfg = Config()
    cfg.nz, cfg.scat_sp, cfg.T_cross_sp = 3, [], []
    var = _light(cfg, np.ones((3, ni)), np.ones(3))
    light = STAR * BINS / hc  # [photons cm-2 s-1 nm-1]
    np.testing.assert_allclose(var.aflux, np.tile(light, (3, 1)), rtol=1e-12)
    cfg.flux_atol = var.aflux[0, 1]
    now = var.aflux.copy()
    var.aflux[2, 2] *= fall
    var.aflux[0, 20] *= rise
    var.aflux[1, :2] *= 100
    var.dflux_u[:] = var.dflux_d[:] = 1.0  # light that an earlier call left
    _shine(cfg, var, STAR)
    np.testing.assert_array_equal(var.aflux, now)
    assert var.aflux_change == pytest.approx(change, rel=1e-12)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('before, now', [(np.nan, np.nan), (np.nan, 0.0), (0.0, np.nan)])
def test_a_missing_value_in_the_star_light_is_never_steady(before, now):
    """A NaN in 1 wavelength bin, now or in the last call, gives a change that is NaN."""
    cfg = Config()
    cfg.nz, cfg.scat_sp, cfg.T_cross_sp = 30, [], []
    y, dz, _ = _column(cfg.nz)
    cross = {'H2O': np.zeros(BINS.size)}
    first, second = (np.where(BINS == BINS[5], x, STAR) for x in (before, now))
    var = _shine(cfg, _light(cfg, y, dz, first, photo_sp=['H2O'], cross=cross), second)
    assert np.isfinite(np.delete(var.aflux, 5, axis=1)).all()
    assert np.isnan(var.aflux_change)
