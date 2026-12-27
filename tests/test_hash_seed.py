"""Results do not depend on the string hash seed, which Python draws anew for each process."""

from __future__ import annotations

import os
import subprocess
import sys

import numpy as np
import pytest

import vulcan

pytestmark = [pytest.mark.integration, pytest.mark.timeout(300)]

# Builds the photochemistry of the default model on a small grid, as run_vulcan does, and
# saves tau, the fluxes and the photolysis rates of the first evaluation
_PHOTO_SCRIPT = """
import sys
import numpy as np
from vulcan import Config, build_atm, op, store

out_dir, save_to = sys.argv[1], sys.argv[2]
cfg = Config()
cfg.nz = 10
cfg.ini_mix = 'const_mix'
cfg.output_dir = out_dir + '/out/'
cfg.plot_dir = out_dir + '/out/plot/'
cfg.plot_TP = False
cfg.use_photo = True
var, atm = store.Variables(cfg), store.AtmData(cfg)
make_atm = build_atm.Atm(cfg)
output = op.Output(cfg)
atm = make_atm.f_pico(atm)
atm = make_atm.load_TPK(atm)
make_atm.mol_diff(atm)
rate = op.ReadRate(cfg)
var = rate.read_rate(var, atm)
var = rate.rev_rate(var, atm)
var = rate.remove_rate(var)
ini = build_atm.InitialAbun(cfg)
var = ini.ini_y(var, atm)
var = ini.ele_sum(var)
atm = make_atm.f_mu_dz(var, atm, output)
solver = op.Ros2(cfg)
rate.make_bins_read_cross(var, atm)
make_atm.read_sflux(var, atm)
solver.compute_tau(var, atm)
flux_reads = []


class ReadOrder(dict):
    def __getitem__(self, key):
        flux_reads.append(key)
        return super().__getitem__(key)


cross, var.cross = var.cross, ReadOrder(var.cross)
solver.compute_flux(var, atm)
var.cross = cross
solver.compute_J(var, atm)
J = {f'J_{sp}_{bn}': v for (sp, bn), v in var.J_sp.items()}
np.savez(save_to, tau=var.tau, aflux=var.aflux, sflux=var.sflux, photo_sp=np.array(list(var.photo_sp)), ion_sp=np.array(list(var.ion_sp), dtype=str), flux_reads=np.array(flux_reads), **J)
"""


@pytest.mark.physics_invariant
def test_photo_rates_do_not_depend_on_the_string_hash_seed(tmp_path):
    """Processes with different string hash seeds give bitwise equal tau, fluxes and J.

    Python seeds the hash of a string per process, so a loop over a set of species names
    runs in a different order in each process, and a floating-point sum in that loop rounds
    differently. A run must not depend on that seed: the optical depth, the actinic flux and
    the photolysis rates of the first evaluation are compared bit for bit for seeds 0 to 7,
    with the order of the photo species. Several seeds can give the same order by chance, so
    the test also requires compute_flux to read the absorbers in `photo_sp` order.
    """
    # the child imports the vulcan under test
    src = os.path.dirname(os.path.dirname(vulcan.__file__))
    path = os.pathsep.join(filter(None, (src, os.environ.get('PYTHONPATH'))))
    results = []
    for seed in map(str, range(8)):
        save_to = tmp_path / f'seed{seed}.npz'
        env = dict(os.environ, PYTHONHASHSEED=seed, PYTHONPATH=path)
        run = subprocess.run(
            [sys.executable, '-c', _PHOTO_SCRIPT, str(tmp_path / f'run{seed}'), str(save_to)],
            env=env,
            capture_output=True,
            text=True,
        )
        assert run.returncode == 0, run.stderr
        results.append(np.load(save_to))
    a = results[0]
    assert len(a['photo_sp']) >= 3  # an order needs several species to matter
    assert list(a['flux_reads']) == list(a['photo_sp'])  # compute_flux absorbers in list order
    assert np.all(a['tau'][:-1] > 0.0)  # every layer below the top absorbs
    for seed, b in enumerate(results[1:], start=1):
        assert sorted(a.files) == sorted(b.files)
        for key in a.files:
            assert np.array_equal(a[key], b[key]), (
                f'{key} differs between hash seeds 0 and {seed}'
            )


_CHEM_FUNS_SCRIPT = """
import shutil
import sys

from vulcan import Config
from vulcan.make_chem_funs import make_chemdf, make_Gibbs, read_network
from vulcan.paths import GIBBS_FILE

work, save_to = sys.argv[1:]
cfg = Config()
cfg.network = shutil.copy(cfg.network, work)  # read_network renumbers its file in place
re_table, _, _ = read_network(cfg)
make_chemdf(re_table, save_to)
make_Gibbs(re_table, GIBBS_FILE, save_to)
"""


def test_generated_rate_functions_do_not_depend_on_the_string_hash_seed(tmp_path):
    """The rate and equilibrium-constant code generated for `chem_funs.py` is byte-equal for hash seeds 0 to 3."""
    src = os.path.dirname(os.path.dirname(vulcan.__file__))
    path = os.pathsep.join(filter(None, (src, os.environ.get('PYTHONPATH'))))
    texts = []
    for seed in map(str, range(4)):
        save_to = tmp_path / f'chem_funs_{seed}.py'
        env = dict(os.environ, PYTHONHASHSEED=seed, PYTHONPATH=path)
        run = subprocess.run(
            [sys.executable, '-c', _CHEM_FUNS_SCRIPT, str(tmp_path), str(save_to)],
            env=env,
            capture_output=True,
            text=True,
        )
        assert run.returncode == 0, run.stderr
        texts.append(save_to.read_bytes())
    assert len(texts[0]) > 10000
    for seed, text in enumerate(texts[1:], start=1):
        assert text == texts[0], f'generated code differs between hash seeds 0 and {seed}'
