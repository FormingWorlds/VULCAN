"""One step of a whole run, from the FastChem start to the output files."""

from __future__ import annotations

import logging
import os
import pickle
import sys

import netCDF4
import numpy as np
import pytest

from vulcan import Config, agni, op, run_vulcan
from vulcan import vulcan as vulcan_main
from vulcan.chem_funs import spec_list
from vulcan.climate import ClimateUpdate

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

H2O = spec_list.index('H2O')


def test_a_run_of_one_step_writes_the_same_state_to_both_output_files(tmp_path, monkeypatch):
    """`run_vulcan` stops at the step limit and writes the state as NetCDF and as pickle.

    The written mixing ratios are the ones that the only call of the solver returns.
    """
    mixing_ratios, one_step = [], op.Ros2.one_step

    def recorded_step(solver, var, atm, para):
        before = var.ymix.copy()
        result = one_step(solver, var, atm, para)
        mixing_ratios.append((before, var.ymix.copy()))
        return result

    monkeypatch.setattr(op.Ros2, 'one_step', recorded_step)
    cfg = Config()
    cfg.nz = 10
    cfg.output_dir = str(tmp_path) + '/'
    cfg.plot_dir = str(tmp_path / 'plot') + '/'
    cfg.plot_TP = cfg.use_live_plot = cfg.use_plot_end = cfg.use_plot_evo = False
    cfg.save_type = ['netcdf', 'pickle']
    cfg.count_max = 0  # the loop ends when the step count is above this
    run_vulcan(cfg, make_network=False)

    with open(tmp_path / f'{cfg.out_name}.pkl', 'rb') as hdl:
        run = pickle.load(hdl)
    assert run['parameter']['count'] == 1
    assert run['parameter']['end_case'] == 3  # step limit
    assert len(mixing_ratios) == 1
    x_before, x = mixing_ratios[0]
    assert np.all(np.any(x != x_before, axis=1))
    np.testing.assert_allclose(x.sum(axis=1), 1.0, rtol=1e-12)
    np.testing.assert_array_equal(run['variable']['ymix'], x)
    with netCDF4.Dataset(tmp_path / f'{cfg.out_name}.nc') as ds:
        assert ds.steps == 1
        masked = {name: int(np.ma.count_masked(ds[name][:])) for name in ds.variables}
        assert {name: n for name, n in masked.items() if n} == {'Kzz': 2, 'vz': 2}  # the ends
        var, atm = run['variable'], run['atm']
        state = {
            'x_gas': x,
            'N_gas': var['y'],
            'N_gas_ini': var['y_ini'],
            'number_density_total': atm['n_0'],
            'tmp': atm['Tco'],
            'p': atm['pco'],
        }
        assert state.keys() <= masked.keys()
        for name, values in state.items():
            np.testing.assert_array_equal(ds[name][:], values, err_msg=name)


def test_a_run_holds_the_water_of_a_cloud(tmp_path, caplog):
    """`run_vulcan` keeps the start ratios of the cloud layers and reports the water below them."""
    cfg = Config()
    cfg.nz = 10
    cfg.output_dir, cfg.plot_dir = f'{tmp_path}/', f'{tmp_path}/plot/'
    cfg.plot_TP = cfg.use_live_plot = cfg.use_plot_end = cfg.use_plot_evo = False
    cfg.save_type = ['pickle']
    cfg.count_max, cfg.dttry = 2, 1e5
    layers = cfg.P_b * (cfg.P_t / cfg.P_b) ** (np.arange(cfg.nz) / (cfg.nz - 1))
    cfg.hold_water_clouds = [(1.01 * layers[7], 0.99 * layers[8])]
    caplog.set_level('INFO', logger='fwl')
    run_vulcan(cfg, make_network=False)

    with open(tmp_path / f'{cfg.out_name}.pkl', 'rb') as hdl:
        run = pickle.load(hdl)
    assert run['parameter']['count'] == 3
    water, start = run['variable']['ymix'][:, H2O], run['variable']['y_ini']
    start = start[:, H2O] / start.sum(axis=1)
    np.testing.assert_allclose(water[7:9], start[7:9], rtol=1e-8)  # free: 2e-7 and 5e-7 less
    assert water[9] > 10 * start[9]
    assert 'Water held in 2 layers' in caplog.text


def test_a_cloud_that_cannot_be_held_keeps_the_old_results(tmp_path):
    """The run stops for a cloud outside the column before it empties the output folder."""
    cfg = Config()
    cfg.nz = 10
    cfg.output_dir, cfg.plot_dir = f'{tmp_path}/', f'{tmp_path}/plot/'
    cfg.plot_TP = False
    cfg.hold_water_clouds = [(1e14, 1e13)]
    old = tmp_path / 'old.vul'
    old.write_text('result')
    with pytest.raises(ValueError, match='covers no layer'):
        run_vulcan(cfg, make_network=False)
    assert old.read_text() == 'result'


def _short(tmp_path, **settings):
    """Config of a run of 1 step on 10 layers that writes a pickle and no plots."""
    cfg = Config()
    cfg.nz, cfg.count_max, cfg.save_type = 10, 0, ['pickle']
    cfg.output_dir, cfg.plot_dir = f'{tmp_path}/', f'{tmp_path}/plot/'
    cfg.plot_TP = cfg.use_live_plot = cfg.use_plot_end = cfg.use_plot_evo = False
    for key, value in settings.items():
        assert hasattr(cfg, key), key
        setattr(cfg, key, value)
    return cfg


def _result(cfg):
    """The state that a run has written."""
    with open(f'{cfg.output_dir}{cfg.out_name}.pkl', 'rb') as hdl:
        return pickle.load(hdl)


def _water_pressures(temperature):
    """Saturation pressures [Pa] over ice and liquid at temperature [K].

    Murphy and Koop (2005), Eqs. (7) and (10), https://doi.org/10.1256/qj.04.94.
    """
    t = temperature
    ice = 9.550426 - 5723.265 / t + 3.53068 * np.log(t) - 0.00728332 * t
    liquid = (
        54.842763
        - 6763.22 / t
        - 4.210 * np.log(t)
        + 0.000367 * t
        + np.tanh(0.0415 * (t - 218.8))
        * (53.878 - 1331.22 / t - 9.44523 * np.log(t) + 0.014025 * t)
    )
    return np.exp(ice), np.exp(liquid)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_a_cold_column_starts_with_the_water_of_its_cold_trap(tmp_path, validation_plot):
    """At 190 K water starts at saturation, 0.0324 Pa over ice, and H + C2H4 has its cold limit.

    Reference: Murphy and Koop (2005), https://doi.org/10.1256/qj.04.94, Eq. (7) for ice. The
    column is isothermal, so the saturation ratio is smallest at the bottom, where the pressure
    is highest: this layer is the trap, and all layers above it have its ratio. VULCAN gives 3.7 %
    more, supercooled water would give 2.0 times as much.
    """
    cfg = _short(
        tmp_path,
        atm_type='isothermal',
        Tiso=190.0,
        use_photo=False,
        ini_mix='const_mix',
        const_mix={'H2': 0.985, 'H2O': 0.01, 'CH4': 0.005},
        use_condense=True,
        condense_sp=['H2O'],
        humidity=1.0,
        use_ini_cold_trap=True,
        use_lowT_limit_rates=True,
    )
    run_vulcan(cfg, make_network=False)
    result = _result(cfg)
    var, atm = result['variable'], result['atm']
    over_ice, over_liquid = _water_pressures(190.0)
    tolerance = 0.05
    assert not np.isclose(over_liquid, over_ice, rtol=tolerance, atol=0)
    # Half a unit in the last decimal place of the quoted ratio.
    assert over_liquid / over_ice == pytest.approx(2.0, abs=0.05)
    start = var['y_ini'][:, H2O] / var['y_ini'].sum(axis=1)
    np.testing.assert_allclose(start, 10 * over_ice / atm['pco'][0], rtol=tolerance)
    (number,) = [i for i, r in var['Rf'].items() if r == 'H + C2H4 + M -> C2H5 + M']
    # Regression value for the cold rate [cm6 s-1], also in the dense lower layers.
    np.testing.assert_allclose(var['k'][number], 3.7e-30, rtol=1e-3)

    def figure():
        """Show the pressure at the trap on the saturation curves and on a linear scale."""
        import matplotlib.pyplot as plt

        fig, (curves, trap) = plt.subplots(
            1, 2, figsize=(7.4, 3.8), width_ratios=[1.2, 1], layout='constrained'
        )
        temperature = np.linspace(160, 230, 36)
        ice, liquid = _water_pressures(temperature)
        pressure = start[0] * atm['pco'][0] / 10  # dyn cm-2 to Pa
        curves.semilogy(temperature, ice, color='C0')
        curves.semilogy(temperature, liquid, '--', color='C1')
        curves.semilogy(190, pressure, 'o', color='C2')
        curves.minorticks_off()
        curves.set(xlabel='Temperature [K]', ylabel='Water vapour pressure [Pa]')
        trap.axhspan(over_ice * (1 - tolerance), over_ice * (1 + tolerance), alpha=0.2)
        trap.plot(0, over_ice, 's', color='C0')
        trap.plot(1, pressure, 'o', color='C2')
        trap.plot(2, over_liquid, '^', color='C1')
        trap.set(
            xticks=[0, 1, 2],
            xticklabels=['Ice', 'VULCAN', 'Liquid'],
            xlim=(-0.5, 2.5),
            ylim=(0, 0.07),
            xlabel='At 190 K',
            ylabel='Water vapour pressure [Pa]',
        )
        fig.canvas.draw()
        for ax in fig.axes:
            for label in (ax.xaxis.label, ax.yaxis.label):
                assert not label.get_window_extent().overlaps(ax.get_window_extent())
        assert curves.get_window_extent().x1 < trap.yaxis.label.get_window_extent().x0
        names = [tick.get_window_extent() for tick in trap.get_xticklabels()]
        assert names[0].x1 < names[1].x0 and names[1].x1 < names[2].x0
        return fig

    validation_plot(figure, 'water_cold_trap')


@pytest.mark.parametrize('fails', [False, True])
def test_a_run_starts_its_own_climate_model_and_ends_it(tmp_path, monkeypatch, fails):
    """With `agni_call_frq > 0` AGNI sets the temperature before step 1, and is closed at the end.

    AGNI is closed also when it fails, because its memory belongs to Julia.
    """
    calls = []
    one_step = op.Ros2.one_step

    def step(self, *args):
        calls.append('step')
        return one_step(self, *args)

    monkeypatch.setattr(op.Ros2, 'one_step', step)

    class Climate:
        def __init__(self, cfg, atm, var):
            calls.append('start')

        def __call__(self, pco, tco, species, ymix):
            calls.append('call')
            if fails:
                raise RuntimeError('AGNI did not converge')
            return ClimateUpdate(p=pco, tmp=np.full(pco.size, 1234.0))

        def close(self):
            calls.append('close')

    monkeypatch.setattr(agni, 'AgniClimate', Climate)
    cfg = _short(tmp_path, agni_call_frq=10, use_photo=False)
    if fails:
        with pytest.raises(RuntimeError, match='did not converge'):
            run_vulcan(cfg, make_network=False)
        assert not os.path.exists(f'{cfg.output_dir}{cfg.out_name}.pkl')
    else:
        run_vulcan(cfg, make_network=False)
        np.testing.assert_allclose(_result(cfg)['atm']['Tco'], 1234.0, rtol=1e-12)
    assert calls == ['start', 'call', *([] if fails else ['step']), 'close']


@pytest.mark.parametrize('flag', [[], ['-n']], ids=['new-network', 'old-network'])
def test_the_command_line_runs_the_default_config(tmp_path, monkeypatch, flag):
    """`vulcan` makes the network unless it gets `-n`, and logs into the output folder."""
    runs = []
    monkeypatch.setattr(vulcan_main, 'run_vulcan', lambda cfg, network: runs.append(network))
    monkeypatch.setattr(vulcan_main, 'Config', lambda: _short(tmp_path / 'new'))
    monkeypatch.setattr(sys, 'argv', ['vulcan', *flag])
    monkeypatch.setattr(sys, 'excepthook', sys.excepthook)
    logger = logging.getLogger('fwl')
    handlers, level = logger.handlers[:], logger.level
    try:
        vulcan_main.run_cli()
    finally:
        for handler in logger.handlers:
            if handler not in handlers:
                handler.close()
        logger.handlers[:] = handlers
        logger.setLevel(level)
    assert runs == [not flag]
    assert os.path.isfile(tmp_path / 'new' / 'vulcan.log')
