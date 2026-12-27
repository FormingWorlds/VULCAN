"""One step of a whole run, from the FastChem start to the output files."""

from __future__ import annotations

import pickle

import netCDF4
import numpy as np
import pytest

from vulcan import Config, op, run_vulcan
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


def test_a_run_checks_the_growth_steps_with_the_mixing_of_the_climate(tmp_path, monkeypatch):
    """`run_vulcan` calls `check_growth_step` after the first climate update has set `Kzz`."""

    def climate(pco, Tco, species, ymix):
        return ClimateUpdate(p=pco, tmp=Tco, p_kzz=pco, kzz=np.full(10, 3e8))

    def stop(cfg, var, atm):
        assert atm.dzi.shape == (9,) and np.all(atm.dzi > 0)
        np.testing.assert_allclose(atm.Kzz, 3e8, rtol=1e-12)
        assert var.conden_re_list == []  # the default network has no condensation
        raise InterruptedError('checked')

    def run(*args, **kwargs):
        raise AssertionError('the steps started without the check')

    monkeypatch.setattr('vulcan.vulcan.check_growth_step', stop)
    monkeypatch.setattr('vulcan.op.Integration.__call__', run)
    cfg = Config()
    cfg.nz, cfg.Kzz_prof = 10, 'climate'
    cfg.output_dir, cfg.plot_dir = f'{tmp_path}/', f'{tmp_path}/plot/'
    cfg.plot_TP = False
    with pytest.raises(InterruptedError, match='checked'):
        run_vulcan(cfg, make_network=False, climate=climate)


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
