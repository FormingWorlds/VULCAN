"""Light in the layers: the photons that the gas uses and the share of light that is scattered."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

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
    the top [erg cm-2 s-1 nm-1]. Each of the `calls` of `compute_flux` follows the scattered light
    1 time down and 1 time up through the column.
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
        (['CO2', 'H2O'], ['CO', 'CO2'], ['CO', 'CO2']),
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


@pytest.mark.physics_invariant
@pytest.mark.parametrize('nz, calls, excess', [(30, 400, 0.0902), (100, 900, 0.0079)])
def test_scattered_light_gives_too_many_photons_in_thick_layers(nz, calls, excess):
    """In a column that scatters 95 % of the light the photons used exceed those absorbed.

    The diffuse flux in a layer is the mean of its 2 edges, so the excess falls with the square of
    the number of layers. The light absorbed is the net flux that enters at the top, less the one
    that leaves at the bottom.
    """
    cfg = Config()
    cfg.nz, cfg.sl_angle, cfg.scat_sp, cfg.T_cross_sp = nz, 0.0, ['H2'], []
    y, dz, _ = _column(nz)
    water, hydrogen = np.full(BINS.size, 1.5e-20), np.full(BINS.size, 2.85e-22)  # [cm2]
    var = _light(
        cfg, y, dz, calls, photo_sp=['H2O'], cross={'H2O': water}, cross_scat={'H2': hydrogen}
    )
    used = (var.aflux[:, 0] * water[0] * y[:, spec_list.index('H2O')] * dz).sum()
    net = (var.sflux + var.dflux_d - var.dflux_u)[:, 0] * BINS[0] / hc
    assert used / (net[-1] - net[0]) == pytest.approx(1 + excess, abs=2e-4)
    assert net[-1] < 0.6 * var.sflux[-1, 0] * BINS[0] / hc  # a good part leaves at the top


@pytest.mark.physics_invariant
@pytest.mark.parametrize('star', [0.0, 1e-13])
def test_a_column_with_hardly_any_light_does_not_stop_the_run(star):
    """No layer gets `flux_atol` = 1 photon cm-2 s-1 nm-1, so the light counts as constant.

    The light at the top is 0, or 0.005 to 0.5 photons cm-2 s-1 nm-1.
    """
    cfg = Config()
    cfg.nz, cfg.scat_sp, cfg.T_cross_sp = 30, ['H2'], []
    y, dz, _ = _column(cfg.nz)
    cross = {'H2O': np.full(BINS.size, 1e-20)}
    scatter = {'H2': np.full(BINS.size, 1e-24)}
    var = _light(cfg, y, dz, 2, star * STAR, photo_sp=['H2O'], cross=cross, cross_scat=scatter)
    assert var.aflux_change == 0
    assert np.all(var.aflux >= 0) and var.aflux.max() < cfg.flux_atol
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
