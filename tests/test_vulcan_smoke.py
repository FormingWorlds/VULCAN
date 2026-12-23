"""One step of a whole run, from the FastChem start to the output files."""

from __future__ import annotations

import pickle

import netCDF4
import numpy as np
import pytest

from vulcan import Config, run_vulcan

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]


def test_a_run_of_one_step_writes_the_same_state_to_both_output_files(tmp_path):
    """`run_vulcan` stops at the step limit and writes the state as NetCDF and as pickle."""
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
    np.testing.assert_allclose(run['variable']['ymix'].sum(axis=1), 1.0, rtol=1e-12)
    with netCDF4.Dataset(tmp_path / f'{cfg.out_name}.nc') as ds:
        assert ds.steps == 1
        np.testing.assert_array_equal(ds['x_gas'][:], run['variable']['ymix'])
        np.testing.assert_array_equal(ds['N_gas'][:], run['variable']['y'])
