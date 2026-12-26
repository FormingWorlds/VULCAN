"""Unit tests for vulcan.vulcan: the checks on the settings before a run starts."""

from __future__ import annotations

import copy
import math
from fractions import Fraction

import pytest

pytest.importorskip('hypothesis')
from hypothesis import example, given  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

from vulcan import Config, run_vulcan  # noqa: E402
from vulcan.climate import ClimateUpdate  # noqa: E402
from vulcan.vulcan import check_climate_config, check_condensation_config  # noqa: E402

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]


@pytest.mark.parametrize(
    'name, top', [('rtol', math.inf), ('loss_eps', math.inf), ('st_factor', 1)]
)
@given(
    value=st.one_of(
        st.booleans(),
        st.none(),
        st.text(),
        st.integers(),
        st.floats(),
        st.floats(0, 1),
        st.sampled_from([0, 1, 1.0, -1, math.nan, math.inf, -math.inf, 1e-300, 1e300]),
        st.fractions(0, 1),
    )
)
@example(value=Fraction(10**18 - 1, 10**18))  # below 1, but 1.0 as a float
def test_numerical_settings_are_checked_before_the_network(name, top, value):
    """Only numbers above 0 and below the limit as a float can reach network generation."""
    cfg = Config()
    setattr(cfg, name, value)
    valid = type(value) in (float, int, Fraction) and 0 < float(value) < top

    def network(cfg):
        """Stop before the chemistry files change."""
        raise StopIteration(name)

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr('vulcan.vulcan.make_all', network)
        with pytest.raises((StopIteration, ValueError), match=name) as end:
            run_vulcan(cfg)
    assert end.type is (StopIteration if valid else ValueError)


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
