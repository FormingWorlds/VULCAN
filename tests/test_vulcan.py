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


# s, the drops of `_cloudy_column` fall through the cold trap of the gas in this time
FALL = {'H2O': 1e6, 'S8': 1e5}
SPECIES = ['H2', 'H2O', 'S8', 'S8_l_s', 'H2O_l_s']


def _cloudy_column(trap=None, kzz=(1e4, 5e4, 1e4, 1e4, 1e9), falling=True):
    """
    What `check_growth_step` reads of a column with 6 layers: H2O and S8 condense.

    The trap of H2O is layer 3 and that of S8 layer 1, unless `trap` names 1 layer for both. From
    the ground up, eddies mix the 5 pairs of layers in 4e6, 8e5, 4e8, 4e8 and 10 s. Drops of H2O
    fall through them in 2e5, 2e5, 1e6, 2e6 and 50 s, and those of S8 in 1e5, 2e5, 2e6, 2e6 and
    50 s.
    """
    sat_mix = {
        'H2O': [1, 0.1, 1e-2, 1e-4, 2e-4, 5e-4],
        'S8': [1e-3, 1e-7, 1e-6, 1e-5, 1e-4, 0.1],
    }
    if trap is not None:
        sat_mix = dict.fromkeys(sat_mix, np.where(np.arange(6) == trap, 1e-6, 1e-3))
    dzi = np.array([2e5, 2e5, 2e6, 2e6, 1e5])
    vs = np.zeros((5, len(SPECIES)))
    if falling:
        vs[:, SPECIES.index('H2O_l_s')] = -dzi / [2e5, 2e5, 1e6, 2e6, 50]
        vs[:, SPECIES.index('S8_l_s')] = -dzi / [1e5, 2e5, 2e6, 2e6, 50]
    var = SimpleNamespace(Rf={0: 'H2O -> H2O_l_s', 2: 'S8 -> S8_l_s'}, conden_re_list=[0, 2])
    sat_mix = {sp: np.array(x) for sp, x in sat_mix.items()}
    return var, SimpleNamespace(sat_mix=sat_mix, dzi=dzi, vs=vs, Kzz=np.array(kzz))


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
        ({}, 'H2O: at most 1e+06 s'),
        (dict(dt_max=1.01 * FALL['H2O']), 'H2O: at most 1e+06 s'),
        (dict(dt_max=FALL['H2O']), None),
        (dict(use_relax=['H2O']), None),
        (BOTH | dict(use_relax=['H2O']), 'S8: at most 1e+05 s'),
        (BOTH, 'H2O: at most 1e+06 s, S8: at most 1e+05 s'),
        (BOTH | dict(dt_max=FALL['H2O']), 'S8: at most 1e+05 s'),
        (BOTH | dict(dt_max=FALL['S8']), None),
        (dict(condense_sp=['H2S']), None),
        (dict(use_condense=False), None),
    ],
    ids=[
        'growth',
        'just-above',
        'at-the-limit',
        'relaxed',
        'one-relaxed',
        'two',
        'long-for-one',
        'short-for-both',
        'no-reaction',
        'no-condensation',
    ],
)
def test_long_steps_with_growth_rates_give_one_warning(growth_warnings, settings, gases):
    """The warning names `dt_max` and, for each gas without relaxation, the fall time at its trap."""
    text = growth_warnings(settings, _cloudy_column())
    assert len(text) == (gases is not None)
    if gases:
        dt_max = (CONDENSING | settings).get('dt_max', Config().dt_max)
        assert text[0].startswith(f'dt_max = {dt_max:.2g} s is too long')
        assert f'({gases})' in text[0]


@pytest.mark.parametrize('trap, fall', [(0, 2e5), (5, 50)], ids=['bottom', 'top'])
def test_a_cold_trap_at_the_end_of_the_column_has_one_side(growth_warnings, trap, fall):
    """Drops fall out of the lowest and into the highest layer; the time of this pair counts."""
    column = _cloudy_column(trap, kzz=(1e4, 5e4, 1e4, 1e4, 1e4))
    assert not growth_warnings(dict(dt_max=0.99 * fall), column)
    text = growth_warnings(dict(dt_max=1.01 * fall), column)
    assert len(text) == 1 and f'H2O: at most {fall:.2g} s' in text[0]


@pytest.mark.parametrize(
    'column, warns',
    [
        (dict(kzz=(1e4, 5e4, 1.3e6, 1e4, 1e4)), False),
        (dict(kzz=(1e4, 5e4, 1.4e6, 1e4, 1e4)), True),
        (dict(kzz=(1e4, 5e4, 1e4, 1.4e6, 1e4)), True),
        (dict(falling=False), True),
        (dict(kzz=(0, 0, 0, 0, 0)), False),
    ],
    ids=['3.1-times', '2.9-times', 'above-the-trap', 'no-settling', 'no-eddies'],
)
def test_no_step_is_good_when_eddies_hold_the_drops_up(growth_warnings, column, warns):
    """Eddies must need more than 3 times as long as the falling drops to pass the cold trap."""
    text = growth_warnings(dict(dt_max=1.0), _cloudy_column(**column))
    assert len(text) == warns
    if warns:
        assert '(H2O: no step known to be good)' in text[0]
