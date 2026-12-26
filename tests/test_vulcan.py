"""Unit tests for vulcan.vulcan: the checks on the settings before a run starts."""

from __future__ import annotations

import copy
import logging

import numpy as np
import pytest

from vulcan import Config
from vulcan.climate import ClimateUpdate
from vulcan.vulcan import check_climate_config, check_condensation_config, run_vulcan

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]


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


@pytest.mark.parametrize(
    'topflux, escape, named',
    [
        (False, ['H'], 'H'),
        (False, ['H', 'CO'], 'H, CO'),
        (False, np.array(['H', 'CO']), 'H, CO'),
        (True, np.array(['H', 'CO']), None),
        (True, ['H'], None),
        (False, [], None),
        (False, np.array([]), None),
    ],
)
def test_escape_that_the_transport_does_not_apply_is_named_in_the_log(
    topflux, escape, named, monkeypatch, caplog
):
    """`diff_esc` acts only with `use_topflux`; a run without it warns that no gas escapes."""

    def stop(cfg):
        raise InterruptedError('network')

    monkeypatch.setattr('vulcan.vulcan.make_all', stop)
    monkeypatch.setattr(logging.getLogger('fwl'), 'propagate', True)
    cfg = Config()
    cfg.use_topflux, cfg.diff_esc = topflux, escape
    with caplog.at_level(logging.DEBUG, logger='fwl'), pytest.raises(InterruptedError):
        run_vulcan(cfg)
    notes = [(r.levelno, r.getMessage()) for r in caplog.records if r.levelno > logging.DEBUG]
    text = f'No diffusion-limited escape of {named}: it needs use_topflux = True'
    assert notes == ([] if named is None else [(logging.WARNING, text)])
    assert cfg.use_topflux is topflux
