"""AGNI on a VULCAN grid and its saturation pressures; skipped when Julia or AGNI is missing.

The tier is slow because the first call to Julia compiles AGNI.
"""

from __future__ import annotations

import importlib.util
import os
import subprocess
import sys

import numpy as np
import pytest

from vulcan import Config, agni, build_atm, store
from vulcan.chem_funs import spec_list
from vulcan.climate import regrid_kzz, regrid_temperature
from vulcan.paths import VULCAN_DIR
from vulcan.saturation import TABLES, saturation_pressure

pytestmark = [pytest.mark.slow, pytest.mark.timeout(3600)]


def _agni_available() -> bool:
    """juliacall is installed and AGNI is in VULCAN/AGNI; checked without starting Julia."""
    if importlib.util.find_spec('juliacall') is None:
        return False
    return os.path.isfile(os.path.join(agni.paths.AGNI_DIR, 'agni.jl'))


def _julia_starts() -> bool:
    """Julia starts through juliacall, tried in a subprocess.

    A Julia runtime that fails to load ends the whole Python process, which no skip in
    this process could catch.
    """
    cmd = [sys.executable, '-c', 'from juliacall import Main; Main.seval("1")']
    try:
        return subprocess.run(cmd, capture_output=True, timeout=600).returncode == 0
    except subprocess.TimeoutExpired:
        return False


@pytest.mark.skipif(not _agni_available(), reason='needs juliacall and AGNI in VULCAN/AGNI')
def test_agni_climate_keeps_the_temperature_and_returns_a_positive_kzz(tmp_path):
    """With `solve_rce = False` AGNI returns VULCAN's temperature and a finite, positive Kzz.

    This sets up a grey-gas AGNI atmosphere on a 10-layer VULCAN grid, so it checks that the
    calls to AGNI match its present interface. The temperature is linear in ln p, so the layers
    and interfaces of AGNI must have it exactly at their own pressures; reading VULCAN's dyn cm-2
    as Pa would shift it by 40 K x ln 10 = 92 K. Both grids must also have the same ends.
    """
    if not _julia_starts():
        pytest.skip('Julia does not start through juliacall in this environment')
    cfg = Config()
    cfg.nz = 10
    cfg.ini_mix = 'const_mix'
    cfg.output_dir = str(tmp_path) + '/'
    cfg.plot_dir = str(tmp_path / 'plot') + '/'
    cfg.plot_TP = False
    cfg.use_live_plot = False
    cfg.use_photo = False
    cfg.agni_nlev = 20
    cfg.save_type = ['pickle']
    os.makedirs(cfg.output_dir, exist_ok=True)

    var, atm = store.Variables(cfg), store.AtmData(cfg)
    make_atm = build_atm.Atm(cfg)
    atm = make_atm.f_pico(atm)
    atm = make_atm.load_TPK(atm)
    atm.Tco = 1500.0 + 40.0 * np.log(atm.pco / atm.pco[0])  # 1500 K at the bottom, cooler above
    var = build_atm.InitialAbun(cfg).ini_y(var, atm)
    var.ymix = var.y / var.y.sum(axis=1, keepdims=True)

    climate = agni.AgniClimate(cfg, atm, var)
    try:
        update = climate(atm.pco.copy(), atm.Tco.copy(), list(spec_list), var.ymix.copy())
        # pressures [Pa] and temperatures [K] of the layers and of the interfaces of AGNI
        grids = [
            [np.array(getattr(climate.atmos, x), dtype=float) for x in names]
            for names in (('p', 'tmp'), ('pl', 'tmpl'))
        ]
        # the energy solver accepts every keyword VULCAN passes (no MethodError) and leaves a
        # physical profile, whether or not it converges from this start
        solved = agni._solve_energy(climate.atmos, cfg)
        t_solved = np.asarray(climate.atmos.tmp, dtype=float)
    finally:
        climate.close()
    assert solved in (True, False)
    assert np.all(np.isfinite(t_solved))
    assert np.all(t_solved > 0)

    for p_agni, t_agni in grids:
        p_agni *= 10.0  # [Pa] to [dyn cm-2]
        inside = (p_agni < atm.pco[0]) & (p_agni > atm.pco[-1])
        assert inside.sum() >= 10
        expected = 1500.0 + 40.0 * np.log(p_agni / atm.pco[0])
        np.testing.assert_allclose(t_agni[inside], expected[inside], rtol=1e-9)
    p_ends = [grids[1][0].max(), grids[1][0].min()]
    np.testing.assert_allclose(p_ends, atm.pico[[0, -1]], rtol=1e-6)
    np.testing.assert_array_equal(regrid_temperature(update, atm.pco), atm.Tco)
    kzz = regrid_kzz(update, atm.pico[1:-1])
    assert np.all(np.isfinite(kzz))
    assert np.all(kzz > 0)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.skipif('AGNI_SATURATION' not in os.environ, reason='needs AGNI_SATURATION')
def test_the_saturation_tables_hold_the_values_of_agni(tmp_path):
    """`tools/saturation_tables.jl` gives the stored tables again, within 0.1 % in each row.

    VULCAN has the pressures of AGNI also at 200 temperatures per gas between the rows.
    `AGNI_SATURATION` is the folder of a git checkout of AGNI with its thermodynamics data, and
    `AGNI_PROJECT` the folder of the installed packages (default: the same folder).
    """
    agni_folder = os.environ['AGNI_SATURATION']
    project = os.environ.get('AGNI_PROJECT', agni_folder)
    script = os.path.join(VULCAN_DIR, 'tools', 'saturation_tables.jl')
    command = ['julia', '--startup-file=no', f'--project={project}', script]
    subprocess.run([*command, agni_folder, str(tmp_path)], check=True, timeout=1800)
    between = tmp_path / 'agni_saturation.csv'
    assert {p.stem for p in tmp_path.iterdir()} == {*TABLES, between.stem}
    samples = [line.split(',') for line in between.read_text().splitlines()[2:]]
    for gas in TABLES:
        stored = os.path.join(VULCAN_DIR, 'thermo', 'saturation', f'{gas}.csv')
        new, old = (
            np.loadtxt(file, delimiter=',', skiprows=6).T
            for file in (tmp_path / f'{gas}.csv', stored)
        )
        np.testing.assert_allclose(new[0], old[0], rtol=1e-7)  # temperature [K]
        np.testing.assert_allclose(10 ** (new[1] - old[1]), 1.0, rtol=1e-3, err_msg=gas)
        np.testing.assert_allclose(new[2], old[2], rtol=1e-3, err_msg=gas)  # heat [J kg-1]
        t, p = np.array([row[1:] for row in samples if row[0] == gas], dtype=float).T
        assert len(t) == 200
        np.testing.assert_allclose(saturation_pressure(gas, t), 10 * p, rtol=1e-3, err_msg=gas)
