"""Tests of the chemical networks in `thermo/` as `make_chem_funs` and `ReadRate` use them."""

from __future__ import annotations

import importlib.util
import shutil
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import N_A

from vulcan import Config, op, store
from vulcan.make_chem_funs import make_chemdf, make_Gibbs, read_network
from vulcan.paths import THERMO_DIR
from vulcan.phy_const import kb

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

NETWORKS = sorted(path.name for path in Path(THERMO_DIR).glob('*network*.txt'))
# the networks that `atmos_chem.vulcan.network` of PROTEUS can select
PROTEUS_NETWORKS = [
    'CHO_photo_network.txt',
    'CHO_thermo_network.txt',
    'NCHO_photo_network.txt',
    'NCHO_thermo_network.txt',
    'SNCHO_photo_network.txt',
]
HNCO_LOSS = 'HNCO + M -> H + NCO + M'
CH2CN_ADDITION = 'CH2CN + H + M -> CH3CN + M'
P_STANDARD = 1e6  # standard pressure of the Gibbs energies, 1 bar in dyn cm-2


def _networks_with(reaction):
    """Names of the network files that list `reaction`, with or without M as a product."""
    left = reaction.split('->')[0].strip()
    return [n for n in NETWORKS if f'[ {left} ->' in Path(THERMO_DIR, n).read_text()]


def _reactions(network, tmp_path):
    """Reaction table of a copy of `network`, as {number: (reactants, products)}."""
    cfg = Config()
    cfg.network = str(shutil.copy(Path(THERMO_DIR, network), tmp_path))
    table, _, _ = read_network(cfg)  # renumbers the file in place
    lines = [line for line in table.splitlines() if line.strip()][1:]
    return table, {
        int(label[2:]): tuple(side.split() for side in reaction.split('->'))
        for label, reaction in zip(lines[::2], lines[1::2])
    }


def _compile(table, tmp_path):
    """Import the rate functions and equilibrium constants of a reaction table."""
    target = tmp_path / 'chem_funs.py'
    make_chemdf(table, target)
    make_Gibbs(table, '', target)
    spec = importlib.util.spec_from_file_location('vulcan._network_under_test', target)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _read_rates(network, tco, density, tmp_path):
    """The `Variables` that `ReadRate` fills from a copy of `network` on a T [K], M [cm-3] grid."""
    cfg = Config()
    cfg.network = str(shutil.copy(Path(THERMO_DIR, network), tmp_path))
    read_network(cfg)
    cfg.nz = len(tco)
    var, atm = store.Variables(cfg), store.AtmData(cfg)
    atm.Tco, atm.M = np.asarray(tco), np.asarray(density)
    return op.ReadRate(cfg).read_rate(var, atm)


def _forward_rate(reaction, var):
    """Forward rate coefficient of `reaction`, which the network must list once."""
    numbers = [i for i, name in var.Rf.items() if name == reaction]
    assert len(numbers) == 1, reaction
    return var.k[numbers[0]]


@pytest.mark.physics_invariant
@pytest.mark.parametrize('network', NETWORKS)
def test_third_body_is_a_reactant_and_a_product(network, tmp_path):
    """A collision partner M that enters a reaction also leaves it.

    With M on one side only, the forward rate or the reverse rate lacks the factor [M].
    """
    _, reactions = _reactions(network, tmp_path)
    assert len(reactions) > 100
    one_sided = [r for r in reactions.values() if ('M' in r[0]) != ('M' in r[1])]
    assert one_sided == []


@pytest.mark.physics_invariant
@pytest.mark.parametrize('network', PROTEUS_NETWORKS)
def test_net_rates_vanish_at_chemical_equilibrium(network, tmp_path):
    """Each reversible reaction is balanced at the equilibrium composition.

    The densities n_i = P_0 / (k_B T) exp(-g_i / RT), with the Gibbs energies g_i, solve the
    equilibrium of every reaction. The reverse coefficient is k / K, so the forward and the
    reverse term of each rate function must be equal. A term without its factor [M] is off by
    a factor 1e19 here.
    """
    table, reactions = _reactions(network, tmp_path)
    chem = _compile(table, tmp_path)
    density = 1e19  # [cm-3]
    first_irreversible = _read_rates(network, [1000.0], [density], tmp_path).stop_rev_indx
    assert first_irreversible > 300
    for temperature in (800.0, 2500.0):
        n = {
            sp: P_STANDARD / (kb * temperature) * np.exp(-chem.gibbs_sp(sp, temperature))
            for sp in chem.spec_list
        }
        for j in range(1, first_irreversible, 2):
            rate = getattr(chem, f'v_{j}')
            args = [n[sp] for sp in rate.__code__.co_varnames[2 : rate.__code__.co_argcount]]
            forward = rate({j: 1.0, j + 1: 0.0}, density, *args)
            net = rate({j: 1.0, j + 1: 1 / chem.Gibbs(j, temperature)}, density, *args)
            assert forward > 0, reactions[j]
            assert abs(net) < 1e-9 * forward, (reactions[j], temperature)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize('network', _networks_with(HNCO_LOSS))
def test_hnco_dissociation_follows_the_shock_tube_rate(network, tmp_path):
    """HNCO + M -> H + NCO + M has the measured second-order rate.

    Reference: Wu et al. (1990), J. Phys. Chem. 94, 3344, https://doi.org/10.1021/j100371a028,
    k = 10^17.0 exp(-56400 / T) cm3 mol-1 s-1 for HNCO + Ar -> H + NCO + Ar at 2120 to 2570 K.
    """
    tco = np.array([2120.0, 2570.0])
    rate = _forward_rate(HNCO_LOSS, _read_rates(network, tco, [1e18, 1e18], tmp_path))
    np.testing.assert_allclose(rate, 1e17 / N_A * np.exp(-56400 / tco), rtol=5e-3)
    assert rate[1] > 50 * rate[0]  # the bond energy sets the rise with temperature


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize('network', _networks_with(CH2CN_ADDITION))
def test_ch2cn_hydrogen_addition_follows_the_kinetics_network(network, tmp_path):
    """CH2CN + H + M -> CH3CN + M is third order at low density and second order at high.

    Reference: the KINETICS network of Tsai et al. (2023), Nature 617, 483, archived at
    https://doi.org/10.5281/zenodo.7539038: k_0 = 1e-29 cm6 s-1, k_inf = 1e-10 cm3 s-1. The
    two limits meet at [M] = k_inf / k_0 = 1e19 cm-3, where the rate is half of each.
    """
    density = np.array([1e13, 1e19, 1e25])
    var = _read_rates(network, [1000.0] * 3, density, tmp_path)
    rate = _forward_rate(CH2CN_ADDITION, var)
    np.testing.assert_allclose(rate[:2], [1e-29, 0.5e-29], rtol=1e-5)
    assert rate[2] * density[2] == pytest.approx(1e-10, rel=1e-5)
