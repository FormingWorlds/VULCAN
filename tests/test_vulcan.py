"""Unit tests for vulcan.vulcan: the checks on the settings before a run starts."""

from __future__ import annotations

import copy
import math
from types import SimpleNamespace

import numpy as np
import pytest

from vulcan import Config, run_vulcan
from vulcan.climate import ClimateUpdate
from vulcan.vulcan import check_climate_config, check_condensation_config, check_growth_step

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]


@pytest.mark.parametrize('name', ['rtol', 'loss_eps'])
def test_step_tolerances_are_checked_before_the_network(name):
    """Only finite positive numbers can reach network generation."""
    hypothesis = pytest.importorskip('hypothesis')
    from hypothesis import strategies as st

    @hypothesis.given(
        value=st.one_of(
            st.booleans(),
            st.none(),
            st.text(),
            st.integers(),
            st.floats(),
            st.sampled_from([0, -1, math.nan, math.inf, -math.inf, 1e-300, 1e300]),
        )
    )
    def check(value):
        """Check one value before the network changes."""
        cfg = Config()
        setattr(cfg, name, value)
        valid = type(value) in (float, int) and 0 < value < math.inf

        def network(cfg):
            """Stop before the chemistry files change."""
            raise StopIteration(name)

        with pytest.MonkeyPatch.context() as patch:
            patch.setattr('vulcan.vulcan.make_all', network)
            with pytest.raises(StopIteration if valid else ValueError, match=name):
                run_vulcan(cfg)

    check()


def _hook(pco, tco, species, ymix):
    return ClimateUpdate(p=pco, tmp=tco)


def test_check_climate_config_accepts_the_defaults_and_a_coupled_setup():
    """The default config (no coupling) and Kzz from a climate hook are both valid."""
    cfg = Config()
    check_climate_config(cfg)
    cfg.Kzz_prof = 'climate'
    check_climate_config(cfg, climate=_hook)
    cfg.agni_call_frq = 50
    check_climate_config(cfg)
    assert cfg.T_cross_sp == []


@pytest.mark.parametrize(
    'settings, with_hook, match',
    [
        (dict(Kzz_prof='climate'), False, 'needs a climate hook'),
        (dict(T_cross_sp=['H2O']), True, 'T_cross_sp'),
        (dict(fix_species=['H2O_l_s']), True, 'fix_species'),
        (dict(agni_T_rtol=0.0), False, 'agni_T_rtol'),
        (dict(agni_max_calls=0), False, 'agni_max_calls'),
    ],
    ids=[
        'kzz-without-climate',
        'temperature-dependent-cross-sections',
        'fixed-species',
        'zero-rtol',
        'no-calls',
    ],
)
def test_check_climate_config_refuses_settings_that_cannot_work(settings, with_hook, match):
    """Each unusable setting is refused with a message that names it."""
    cfg = Config()
    for key, val in settings.items():
        setattr(cfg, key, val)
    with pytest.raises(ValueError, match=match):
        check_climate_config(cfg, climate=_hook if with_hook else None)
    assert cfg.agni_call_frq == 0  # the check changes no setting


FALLING = dict(use_settling=True, use_moldiff=False, non_gas_sp=['H2O_l_s'])
CONDENSING = dict(use_condense=True, condense_sp=['H2O'], stop_conden_time=-1.0)


@pytest.mark.parametrize(
    'settings, match',
    [
        (FALLING, 'use_settling = True needs use_moldiff = True'),
        (dict(CONDENSING, condense_sp=['S8'], use_relax=['S8']), "use_relax has 'S8'"),
        (dict(CONDENSING, use_relax=['H2O_l_s']), "use_relax has 'H2O_l_s'"),
        (dict(CONDENSING, use_relax=['H2O', 'NH3']), "use_relax has 'NH3'"),
        (
            dict(CONDENSING, use_relax=['H2O'], use_moldiff=False),
            'use_relax needs use_moldiff = True',
        ),
        (
            dict(CONDENSING, fix_species=['H2O', 'CO'], fix_species_from_coldtrap_lev=True),
            "fix_species has 'CO'",
        ),
    ],
    ids=[
        'settling-without-diffusion',
        'relaxed-S8',
        'relaxed-ice',
        'relaxed-without-saturation',
        'relaxed-without-diffusion',
        'fixed-without-saturation',
    ],
)
def test_a_run_with_unusable_condensation_settings_keeps_the_old_output(
    tmp_path, monkeypatch, settings, match
):
    """The refusal names the setting and comes before the network and the old results change."""
    monkeypatch.setattr('vulcan.vulcan.make_all', lambda cfg: pytest.fail('network was made'))
    cfg = Config()
    cfg.output_dir, cfg.plot_dir = f'{tmp_path}/', f'{tmp_path}/plot/'
    for key, val in settings.items():
        setattr(cfg, key, val)
    old = tmp_path / 'old.vul'
    old.write_text('result')
    with pytest.raises(ValueError, match=match):
        run_vulcan(cfg)
    assert old.read_text() == 'result'


@pytest.mark.parametrize(
    'settings',
    [
        {},
        dict(FALLING, use_moldiff=True),
        dict(FALLING, use_settling=False),
        dict(FALLING, non_gas_sp=[]),
        dict(use_relax=['S8'], fix_species=['CO'], fix_species_from_coldtrap_lev=True),
        dict(CONDENSING, condense_sp=['H2O', 'NH3'], use_relax=['H2O', 'NH3']),
        dict(CONDENSING, fix_species=['CO'], use_moldiff=False),
        dict(
            CONDENSING,
            non_gas_sp=['H2O_l_s'],
            fix_species=['H2O', 'H2O_l_s'],
            fix_species_from_coldtrap_lev=True,
        ),
    ],
    ids=[
        'defaults',
        'settling-with-diffusion',
        'no-settling',
        'no-particles',
        'no-condensation',
        'relaxed-gases',
        'whole-column',
        'gas-and-its-condensate',
    ],
)
def test_condensation_settings_that_can_work_are_accepted(settings):
    """Only a combination that cannot work is refused, and the check changes no setting."""
    cfg = Config()
    for key, val in settings.items():
        setattr(cfg, key, val)
    before = copy.deepcopy(vars(cfg))
    assert check_condensation_config(cfg) is None
    assert vars(cfg) == before


SPECIES = ['H2', 'H2O', 'S8', 'S8_l_s', 'H2O_l_s']
WEAK = (1e4, 5e4, 1e4, 1e4, 1e9)  # [cm2 s-1]
STRONG = (1e12,) * 5


def _cloudy_column(kzz=WEAK, trap=None, falling=True, warmer=1.0):
    """
    What `check_growth_step` reads of a column with 6 layers: H2O and S8 condense.

    The trap of H2O is layer 3 and that of S8 layer 1, unless `trap` names 1 layer for both.
    Drops of H2O fall through the 5 pairs of layers from the ground up in 2e5, 2e5, 1e6, 2e6 and
    50 s, and those of S8 in 1e5, 2e5, 2e6, 2e6 and 50 s. `warmer` multiplies the saturation
    pressures, and `sat_mix` is at most 1, as `build_atm.saturation_mixing_ratio` makes it.
    """
    ratio = {
        'H2O': [1, 0.1, 1e-2, 1e-4, 2e-4, 5e-4],
        'S8': [1e-3, 1e-7, 1e-6, 1e-5, 1e-4, 0.1],
    }
    if trap is not None:
        ratio = dict.fromkeys(ratio, np.where(np.arange(6) == trap, 1e-6, 1e-3))
    dzi = np.array([2e5, 2e5, 2e6, 2e6, 1e5])
    vs = np.zeros((5, len(SPECIES)))
    if falling:
        vs[:, SPECIES.index('H2O_l_s')] = -dzi / [2e5, 2e5, 1e6, 2e6, 50]
        vs[:, SPECIES.index('S8_l_s')] = -dzi / [1e5, 2e5, 2e6, 2e6, 50]
    var = SimpleNamespace(Rf={0: 'H2O  ->\tH2O_l_s', 2: 'S8 -> S8_l_s'}, conden_re_list=[0, 2])
    pco = np.geomspace(1e6, 1e4, 6)  # [dyn cm-2]
    sat_p = {sp: warmer * np.array(x) * pco for sp, x in ratio.items()}
    sat_mix = {sp: np.minimum(1.0, x / pco) for sp, x in sat_p.items()}
    return var, SimpleNamespace(
        sat_mix=sat_mix, sat_p=sat_p, pco=pco, dzi=dzi, vs=vs, Kzz=np.array(kzz)
    )


@pytest.fixture
def growth_warnings(caplog, monkeypatch):
    """Call `check_growth_step` with settings and a column; the warnings, `dt_max` unchanged."""
    monkeypatch.setattr('vulcan.chem_funs.spec_list', SPECIES)

    def warnings(settings, column):
        cfg = Config()
        for key, val in (CONDENSING | settings).items():
            setattr(cfg, key, val)
        before = cfg.dt_max
        caplog.clear()
        check_growth_step(cfg, *column)
        assert cfg.dt_max == before
        return [r.getMessage() for r in caplog.records if r.levelname == 'WARNING']

    return warnings


BOTH = dict(condense_sp=['S8', 'H2O'])


@pytest.mark.parametrize(
    'settings, gases',
    [
        ({}, 'H2O'),
        (BOTH, 'H2O, S8'),
        (BOTH | dict(use_relax=['H2O']), 'S8'),
        (dict(use_relax=['H2O']), None),
        (dict(condense_sp=['H2S']), None),
        (dict(use_condense=False), None),
    ],
    ids=['growth', 'two', 'one-relaxed', 'relaxed', 'no-reaction', 'no-condensation'],
)
def test_growth_rates_give_one_warning_where_eddies_hold_the_drops_up(
    growth_warnings, settings, gases
):
    """The warning names each gas with a growth rate, `dt_max` and the page.

    Where the drops fall fast through the cold trap, no run writes it, whatever `dt_max` is.
    """
    assert not growth_warnings(settings, _cloudy_column(WEAK))
    text = growth_warnings(settings | dict(dt_max=2.5e4), _cloudy_column(STRONG))
    assert len(text) == (gases is not None)
    if gases:
        assert text[0].startswith(f'{gases} can have a wrong amount above its cold trap')
        assert '(now 2.5e+04 s)' in text[0] and 'docs/Explanations/condensation.md' in text[0]


@pytest.mark.parametrize(
    'column, warns',
    [
        (dict(kzz=(1e4, 5e4, 1.329e6, 1e4, 1e4)), False),
        (dict(kzz=(1e4, 5e4, 1.337e6, 1e4, 1e4)), True),
        (dict(kzz=(1e4, 5e4, 1e4, 6.645e5, 1e4)), False),
        (dict(kzz=(1e4, 5e4, 1e4, 6.689e5, 1e4)), True),
        (dict(kzz=(1e12, 1e12, 1e4, 1e4, 1e12)), False),
        (dict(kzz=(1e12, 1e12, 1e12, 1e12, 0), trap=5), False),
        (dict(kzz=(0, 1e12, 1e12, 1e12, 1e12), trap=0), False),
        (dict(kzz=(0, 0, 0, 0, 1e12), trap=5), True),
        (dict(kzz=(1e12, 0, 0, 0, 0), trap=0), True),
        (dict(falling=False), True),
        (dict(kzz=(0, 0, 0, 0, 0)), False),
        (dict(kzz=(1e4, 5e4, 1.337e6, 1e4, 1e4), warmer=1e5), True),
    ],
    ids=[
        'below-the-trap-3.01',
        'below-the-trap-2.99',
        'above-the-trap-3.01',
        'above-the-trap-2.99',
        'far-from-the-trap',
        'trap-at-the-top',
        'trap-at-the-ground',
        'mixing-of-a-trap-at-the-top',
        'mixing-of-a-trap-at-the-ground',
        'no-settling',
        'no-eddies',
        'saturation-above-the-gas-pressure',
    ],
)
def test_eddies_must_mix_the_cold_trap_slower_than_the_drops_fall(
    growth_warnings, column, warns
):
    """No warning if mixing takes 3 times as long as the fall, at each edge of the cold trap.

    Relaxation has no such limit.
    """
    assert len(growth_warnings({}, _cloudy_column(**column))) == warns
    assert not growth_warnings(dict(use_relax=['H2O']), _cloudy_column(**column))


@pytest.mark.parametrize('kzz, gases', [(8.9e4, None), (1.5e5, 'S8'), (1.5e6, 'S8')])
def test_each_gas_has_the_fall_of_its_own_drops(growth_warnings, kzz, gases):
    """Drops of S8 fall through its trap in half the time of those of H2O."""
    text = growth_warnings(BOTH, _cloudy_column(kzz=(kzz, 5e4, 1e4, 1e4, 1e9)))
    assert len(text) == (gases is not None)
    assert not gases or text[0].startswith(f'{gases} can have')
