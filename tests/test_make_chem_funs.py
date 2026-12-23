"""Tests of the chemical networks in `thermo/` as `make_chem_funs` and `ReadRate` use them."""

from __future__ import annotations

import importlib.util
import inspect
import re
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

THERMO = Path(THERMO_DIR)
NETWORKS = sorted(path.name for path in THERMO.glob('*network*.txt'))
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


def _sides(reaction):
    """Reactants and products of `A + B -> C + D`, as 2 tuples of species names."""
    return tuple(tuple(s for s in side.split() if s != '+') for side in reaction.split('->'))


def _networks_with(reaction):
    """Names of the network files that list `reaction`, with or without M as a product."""

    def without_product_m(text):
        reactants, products = _sides(text)
        return reactants, [s for s in products if s != 'M']

    return [
        name
        for name in NETWORKS
        for listed in re.findall(r'^[^#[]*\[(.*->.*)\]', (THERMO / name).read_text(), re.M)
        if without_product_m(listed) == without_product_m(reaction)
    ]


def _reactions(network, tmp_path):
    """Reaction table of a copy of `network`, as text and as {number: (reactants, products)}."""
    cfg = Config()
    cfg.network = str(shutil.copy(THERMO / network, tmp_path))
    table, _, _ = read_network(cfg)  # renumbers the file in place
    lines = [line for line in table.splitlines() if line.strip()][1:]
    return table, {int(label[2:]): _sides(r) for label, r in zip(lines[::2], lines[1::2])}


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
    """`ReadRate`, with what it reads from a copy of `network` on a T [K], M [cm-3] grid."""
    cfg = Config()
    cfg.network = str(shutil.copy(THERMO / network, tmp_path))
    read_network(cfg)
    cfg.nz = len(tco)
    var, atm = store.Variables(cfg), store.AtmData(cfg)
    atm.Tco, atm.M = tco, density
    reader = op.ReadRate(cfg)
    return reader, reader.read_rate(var, atm), atm


def _forward_rate(reaction, var):
    """Forward rate coefficient of `reaction`, which the network must list once and reverse."""
    numbers = [i for i, name in var.Rf.items() if name == reaction]
    assert len(numbers) == 1, reaction
    assert numbers[0] < var.stop_rev_indx, 'listed after `# reverse stops`'
    return var.k[numbers[0]]


@pytest.mark.physics_invariant
@pytest.mark.parametrize('network', NETWORKS)
def test_third_body_is_a_reactant_and_a_product(network, tmp_path):
    """Each collision partner M that enters a reaction also leaves it.

    With M on one side only, the forward rate or the reverse rate lacks the factor [M].
    """
    _, reactions = _reactions(network, tmp_path)
    assert len(reactions) > 100
    one_sided = [r for r in reactions.values() if r[0].count('M') != r[1].count('M')]
    assert one_sided == []


@pytest.mark.physics_invariant
@pytest.mark.parametrize('network', PROTEUS_NETWORKS)
def test_each_reaction_changes_its_own_species(network, tmp_path):
    """dn/dt of every species is its stoichiometric number times mass action, one reaction a layer.

    Layer i - 1 has only reaction i switched on, with the coefficient i. `chemdf` gives the
    tendencies of the solver and `df` the expressions from which its Jacobian is derived.
    """
    table, reactions = _reactions(network, tmp_path)
    chem = _compile(table, tmp_path)
    nr, density = chem.nr, 3.0
    n = np.random.default_rng(1).uniform(1.0, 2.0, (nr, chem.ni))
    k = {i: i * (np.arange(1, nr + 1) == i) for i in range(1, nr + 1)}
    expected = np.zeros((nr, chem.ni))
    for j, (reactants, products) in reactions.items():
        for i, used, made in ((j, reactants, products), (j + 1, products, reactants)):
            layer = dict(zip(chem.spec_list, n[i - 1]), M=density)
            rate = i * np.prod([layer[sp] for sp in used])
            for species, sign in ((used, -1), (made, 1)):
                for sp in species:
                    if sp != 'M':
                        expected[i - 1, chem.spec_list.index(sp)] += sign * rate
    unchanged = np.flatnonzero(~expected.any(axis=1)) + 1
    assert [reactions[j] for j in unchanged[::2]] == [(('He',), ('He',))]  # a placeholder
    np.testing.assert_allclose(chem.chemdf(n, density, k), expected, rtol=1e-11, atol=1e-9)
    np.testing.assert_allclose(
        np.transpose(chem.df(n.T, density, k)), expected, rtol=1e-11, atol=1e-9
    )


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize('network', PROTEUS_NETWORKS)
def test_net_rates_vanish_at_chemical_equilibrium(network, tmp_path, request, monkeypatch):
    """Each reversible reaction is balanced at the equilibrium composition.

    Reference: mass action and detailed balance. The densities n_i = P_0 / (k_B T) exp(-g_i / RT),
    with the Gibbs energies g_i, solve the equilibrium of every reaction. The forward term is mass
    action with a coefficient that differs between reactions and layers. With k / K from `rev_rate`
    as the reverse coefficient, the reverse term is equal to it.
    """
    table, reactions = _reactions(network, tmp_path)
    chem = _compile(table, tmp_path)
    monkeypatch.setattr(op, 'Gibbs', chem.Gibbs)
    monkeypatch.setattr(op, 'nr', chem.nr)
    temperature, density = np.array([800.0, 2500.0]), np.array([1e19, 3e19])  # [K], [cm-3]
    reader, var, atm = _read_rates(network, temperature, density, tmp_path)
    layer_factor = np.array([1.0, 2.0])
    var.k = {j: j * layer_factor for j in range(1, chem.nr + 1)}
    k = reader.rev_rate(var, atm).k
    n = {
        sp: P_STANDARD / (kb * temperature) * np.exp(-chem.gibbs_sp(sp, temperature))
        for sp in chem.spec_list
    }
    n['M'] = density

    numbers = np.arange(1, var.stop_rev_indx, 2)
    assert len(numbers) > 150
    forward, reverse, mass_action = [], [], []
    for j in numbers:
        rate = getattr(chem, f'v_{j}')
        args = [n[sp] for sp in inspect.getfullargspec(rate).args[2:]]
        forward.append(rate({j: k[j], j + 1: 0.0}, density, *args))
        reverse.append(-rate({j: 0.0, j + 1: k[j + 1]}, density, *args))
        mass_action.append(k[j] * np.prod([n[sp] for sp in reactions[j][0]], axis=0))
        # the rate functions, on the layers in reverse order
        k_forward, k_reverse = (
            var.k_fun[i](temperature[::-1], density[::-1]) for i in (j, j + 1)
        )
        k_expected = k_forward * (k[j + 1] / k[j])[::-1]
        np.testing.assert_allclose(k_reverse, k_expected, rtol=1e-12, equal_nan=False)
    assert np.min(forward) > 0
    np.testing.assert_allclose(forward, mass_action, rtol=1e-12)
    ratio = np.divide(reverse, forward)
    balanced = (np.abs(ratio - 1) <= 1e-11).all(axis=1)  # False for NaN
    assert [reactions[j] for j in numbers[~balanced]] == []
    # discrimination: a product side without [M] leaves almost the whole forward term
    three_body = np.array(['M' in reactions[j][0] for j in numbers])
    assert np.max(ratio[three_body] / density) < 0.01

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        x, y = (np.array(rates)[three_body, 1] for rates in (forward, reverse))  # at 2500 K
        ax.loglog([x.min(), x.max()], [x.min(), x.max()], '--', color='C3', label='equal rates')
        ax.loglog(x, y, 'o', ms=4, mfc='none', label='network file')
        ax.loglog(np.sort(x), np.sort(y) / density[1], ':', label='product M removed')
        ax.minorticks_off()
        ax.set_xlabel(r'Forward rate [cm$^{-3}$ s$^{-1}$]')
        ax.set_ylabel(r'Reverse rate [cm$^{-3}$ s$^{-1}$]')
        fig.legend(*ax.get_legend_handles_labels(), loc='outside upper center', ncols=3)
        return fig

    if network == 'SNCHO_photo_network.txt':
        request.getfixturevalue('validation_plot')(figure, 'chemical_rates_detailed_balance')


def test_networks_keep_the_two_compared_reactions():
    """The number of network files that list each reaction compared below."""
    assert len(_networks_with(HNCO_LOSS)) == 13
    assert len(_networks_with(CH2CN_ADDITION)) == 11


@pytest.mark.physics_invariant
def test_forward_rate_reaches_both_density_limits(tmp_path):
    """CH3 + CH3 + M -> C2H6 + M has the low- and high-density Arrhenius rates of its line.

    Every temperature exponent and activation temperature of this reaction is non-zero, so a
    wrong sign or a swap of two columns changes at least one of the two limits. The stored rate
    `k` and the rate functions `k_fun` and `kinf_fun`, made on another grid, have both limits.
    """
    tco = np.array([500.0, 1000.0, 2000.0])
    thin, dense = np.full(3, 1e10), np.full(3, 1e30)  # [M] in cm-3
    low = 3.5e-7 * tco**-7.0 * np.exp(-1390.0 / tco)  # [cm6 s-1]
    high = 1.58e-9 * tco**-0.54 * np.exp(-68.6 / tco)  # [cm3 s-1]
    network = 'SNCHO_photo_network.txt'
    _, var, _ = _read_rates(network, np.full(3, 700.0), np.full(3, 1e20), tmp_path)
    i = next(i for i, name in var.Rf.items() if name == 'CH3 + CH3 + M -> C2H6 + M')
    np.testing.assert_allclose(var.kinf_fun[i](tco), high, rtol=1e-12)
    for density, expected in ((thin, low), (dense, high / dense)):
        np.testing.assert_allclose(var.k_fun[i](tco, density), expected, rtol=1e-5)
        _, stored, _ = _read_rates(network, tco, density, tmp_path)
        np.testing.assert_allclose(stored.k[i], expected, rtol=1e-5)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize('network', _networks_with(HNCO_LOSS))
def test_hnco_dissociation_follows_the_shock_tube_rate(network, tmp_path, request):
    """HNCO + M -> H + NCO + M has the measured second-order rate.

    Reference: Wu et al. (1990), J. Phys. Chem. 94, 3344, https://doi.org/10.1021/j100371a028,
    k = 10^17.0 exp(-56400 / T) cm3 mol-1 s-1 for HNCO + Ar -> H + NCO + Ar at 2120 to 2570 K.
    """
    tco = np.linspace(2120.0, 2570.0, 7)
    _, var, _ = _read_rates(network, tco, np.full(7, 1e18), tmp_path)
    rate = _forward_rate(HNCO_LOSS, var)
    fit = 1e17 / N_A * np.exp(-56400 / tco)
    np.testing.assert_allclose(rate, fit, rtol=5e-3)
    # discrimination: the rate per mole, not converted to molecules, is N_A times larger
    assert rate[0] < 1e-18 and rate[-1] > 100 * rate[0]

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        ax.semilogy(tco, rate, '-', label='VULCAN network file')
        ax.semilogy(tco, fit, 'o', mfc='none', label='Wu et al. (1990), fit')
        ax.set_xlabel('Temperature [K]')
        ax.set_ylabel(r'Rate coefficient [cm$^3$ s$^{-1}$]')
        ax.legend(loc='upper left')
        return fig

    if network == 'SNCHO_photo_network.txt':
        request.getfixturevalue('validation_plot')(figure, 'chemical_rates_hnco_dissociation')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize('network', _networks_with(CH2CN_ADDITION))
def test_ch2cn_hydrogen_addition_follows_kinetics(network, tmp_path, request):
    """CH2CN + H + M -> CH3CN + M is third order at low density and second order at high.

    Reference: the KINETICS network of Tsai et al. (2023), Nature 617, 483, archived at
    https://doi.org/10.5281/zenodo.7539038, gives both limits, without a temperature dependence.
    Between them, VULCAN uses the Lindemann form k_0 [M] / (1 + k_0 [M] / k_inf).
    """
    k_0, k_inf = 1e-29, 1e-10  # [cm6 s-1], [cm3 s-1]
    density = np.logspace(13, 25, 7)  # [M] in cm-3; the limits meet at 1e19
    tco = np.repeat([1000.0, 500.0, 2000.0], 7)
    _, var, _ = _read_rates(network, tco, np.tile(density, 3), tmp_path)
    second_order = _forward_rate(CH2CN_ADDITION, var).reshape(3, 7) * density
    lindemann = k_0 * density / (1 + k_0 * density / k_inf)
    np.testing.assert_allclose(second_order, np.tile(lindemann, (3, 1)), rtol=1e-6)
    # discrimination: with the limits exchanged, the rate does not change with the density
    assert second_order[0, -1] > 1e5 * second_order[0, 0]

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        ax.loglog(density, second_order[0], 'o', mfc='none', label='VULCAN network file')
        ax.loglog(density[:4], k_0 * density[:4], '--', label=r'KINETICS, $k_0\,[M]$')
        ax.loglog(density[2:], np.full(5, k_inf), ':', label=r'KINETICS, $k_\infty$')
        ax.set_xticks([1e13, 1e16, 1e19, 1e22, 1e25])
        ax.set_yticks([1e-16, 1e-13, 1e-10])
        ax.minorticks_off()
        ax.set_xlabel(r'Total number density $[M]$ [cm$^{-3}$]')
        ax.set_ylabel(r'Rate coefficient times $[M]$ [cm$^3$ s$^{-1}$]')
        ax.legend(loc='lower right')
        return fig

    if network == 'SNCHO_photo_network.txt':
        request.getfixturevalue('validation_plot')(figure, 'chemical_rates_ch2cn_addition')
