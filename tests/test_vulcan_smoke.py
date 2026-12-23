"""One step of a whole run, from the FastChem start to the output files."""

from __future__ import annotations

import pickle

import netCDF4
import numpy as np
import pytest

from vulcan import Config, op, run_vulcan

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]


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
        for name, values in (('x_gas', x), ('N_gas', run['variable']['y'])):
            assert not np.ma.is_masked(ds[name][:]), name  # an unwritten cell is masked
            np.testing.assert_array_equal(ds[name][:], values)
