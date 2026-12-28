"""Tests of the chemical networks in `thermo/` as `make_chem_funs` and `ReadRate` use them."""

from __future__ import annotations

import importlib.util
import inspect
import re
import shutil
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import N_A, R, atomic_mass, c, h, k

from vulcan import Config, op, store
from vulcan.make_chem_funs import make_chemdf, make_Gibbs, read_network
from vulcan.paths import FASTCHEM_DIR, THERMO_DIR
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
    'SNCHO_photo_network_2025.txt',
]
LISTED = re.compile(r'^[^#[\n]*\[([^]\n]*->[^]\n]*)\]', re.M)  # a reaction in a network file
HNCO_LOSS = 'HNCO + M -> H + NCO + M'
CH_LOSS = 'CH + M -> C + H + M'
CH_FORMATION = 'C + H + M -> CH + M'
CH2CN_ADDITION = 'CH2CN + H + M -> CH3CN + M'
P_STANDARD = 1e6  # standard pressure of the Gibbs energies, 1 bar in dyn cm-2
# mass [u] and levels (2 J + 1, energy [cm-1]) of the atoms, from the NIST Atomic Spectra Database
# (https://physics.nist.gov/asd); an excited atom has only the levels that its file covers
_C = [(1, 0.0), (3, 16.417), (5, 43.413), (5, 10192.657), (1, 21648.030), (5, 33735.121)]
_N_2D = [(6, 19224.464), (4, 19233.177)]
_O_1 = [(5, 15867.862), (1, 33792.583)]  # 1D and 1S
ATOMS = {
    'H': (1.008, [(2, 0.0)]),
    'C': (12.011, _C),
    'N': (14.007, [(4, 0.0), *_N_2D, (2, 28838.920), (4, 28839.306)]),
    'N_2D': (14.007, _N_2D),
    'O': (15.999, [(5, 0.0), (3, 158.265), (1, 226.977), *_O_1]),
    'O_1': (15.999, _O_1),
    'S': (32.06, [(5, 0.0), (3, 396.056), (1, 573.596), (5, 9238.609), (1, 22179.954)]),
}
# heat of formation at 298.15 K and its uncertainty [kJ mol-1]: CODATA key values, Cox et al. (1989)
FORMATION = {
    'H': (217.998, 0.006),
    'C': (716.68, 0.45),
    'N': (472.68, 0.40),
    'O': (249.18, 0.10),
    'S': (277.17, 0.15),
}


def _sides(reaction):
    """Reactants and products of `A + B -> C + D`, as 2 sorted tuples of species names."""
    return tuple(
        tuple(sorted(s for s in side.split() if s != '+')) for side in reaction.split('->')
    )


def _networks_with(reaction):
    """Names of the network files with `reaction`, with or without M as a product, 1 per line."""

    def without_product_m(text):
        reactants, products = _sides(text)
        return reactants, [s for s in products if s != 'M']

    target = without_product_m(reaction)
    return [
        name
        for name in NETWORKS
        for listed in LISTED.findall((THERMO / name).read_text())
        if without_product_m(listed) == target
    ]


def _reactions(network, tmp_path):
    """Reaction table of a copy of `network`, as text and as {number: (reactants, products)}.

    The table must hold the reactions of the file in their order.
    """
    cfg = Config()
    cfg.network = str(shutil.copy(THERMO / network, tmp_path))
    table, _, _ = read_network(cfg)  # renumbers the file in place
    lines = [line for line in table.splitlines() if line.strip()][1:]
    reactions = {int(label[2:]): _sides(r) for label, r in zip(lines[::2], lines[1::2])}
    listed = LISTED.findall((THERMO / network).read_text())
    assert list(reactions.values()) == [_sides(reaction) for reaction in listed]
    return table, reactions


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
    target = _sides(reaction)
    numbers = [i for i, name in var.Rf.items() if _sides(name) == target]
    assert len(numbers) == 1, reaction
    assert numbers[0] < var.stop_rev_indx, 'no reverse rate'
    return var.k[numbers[0]]


def _rate(reaction, network, tco, density, tmp_path, monkeypatch):
    """Rate coefficient of `reaction`, which the network lists in this or the other direction.

    The rate has the shape to which T [K] and [M] [cm-3] broadcast.
    """
    tco, density = np.broadcast_arrays(tco, density)
    chem = _compile(_reactions(network, tmp_path)[0], tmp_path)
    monkeypatch.setattr(op, 'Gibbs', chem.Gibbs)
    monkeypatch.setattr(op, 'nr', chem.nr)
    reader, var, atm = _read_rates(network, tco.ravel(), density.ravel(), tmp_path)
    var = reader.rev_rate(var, atm)
    listed = {i: _sides(name) for i, name in var.Rf.items() if i < var.stop_rev_indx}
    left, right = _sides(reaction)
    (number,) = [i for i, sides in listed.items() if sides == (left, right)] + [
        i + 1 for i, sides in listed.items() if sides == (right, left)
    ]
    return var.k[number].reshape(tco.shape)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('network', NETWORKS)
def test_third_body_is_a_reactant_and_a_product(network):
    """A three-body reaction has one collision partner M on each side, any other reaction none.

    With M on one side only, the forward rate or the reverse rate lacks the factor [M]. All
    three-body reactions stand before `# reverse stops`, or they would have no reverse rate.
    """
    text = (THERMO / network).read_text()
    headers = r'^# (3-body|special|condensation|radiative|photo|ionisation)'
    first, *others = re.split(headers, text, flags=re.M)
    assert len(LISTED.findall(first)) > 100
    for header, section in zip(['two-body', *others[::2]], [first, *others[1::2]]):
        number = int(header in ('3-body', 'special'))
        sides = [_sides(reaction) for reaction in LISTED.findall(section)]
        assert [r for r in sides if [side.count('M') for side in r] != [number, number]] == []
    _, marker, irreversible = text.partition('# reverse stops')
    assert marker
    assert [r for r in LISTED.findall(irreversible) if 'M' in _sides(r)[0]] == []


@pytest.mark.physics_invariant
@pytest.mark.parametrize('network', PROTEUS_NETWORKS)
def test_each_reaction_changes_its_own_species(network, tmp_path):
    """dn/dt of every species is its stoichiometric number times mass action, one reaction a layer.

    Layer i - 1 has only reaction i switched on, with the coefficient i. `chemdf` gives the
    tendencies of the solver and `df` the expressions from which its Jacobian is derived.
    """
    table, reactions = _reactions(network, tmp_path)
    chem = _compile(table, tmp_path)
    nr, random = chem.nr, np.random.default_rng(1)
    n, density = random.uniform(1.0, 2.0, (nr, chem.ni)), random.uniform(3.0, 4.0, nr)
    k = dict(enumerate(np.diag(np.arange(1, nr + 1)), start=1))
    expected = np.zeros_like(n)
    for j, (reactants, products) in reactions.items():
        for i, used, made in ((j, reactants, products), (j + 1, products, reactants)):
            layer = dict(zip(chem.spec_list, n[i - 1]), M=density[i - 1])
            rate = i * np.prod([layer[sp] for sp in used])
            for sp in {*used, *made} - {'M'}:
                net = made.count(sp) - used.count(sp)
                expected[i - 1, chem.spec_list.index(sp)] = net * rate
    unchanged = np.flatnonzero(~expected.any(axis=1)) + 1
    assert [reactions[j] for j in unchanged[::2]] == [(('He',), ('He',))]  # a placeholder
    np.testing.assert_allclose(chem.chemdf(n, density, k), expected, rtol=1e-11, atol=1e-9)
    np.testing.assert_allclose(
        np.transpose(chem.df(n.T, density, k)), expected, rtol=1e-11, atol=1e-9
    )


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.filterwarnings('error::RuntimeWarning')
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
    stored = var.k
    made_up = {j: j * np.array([1.0, 2.0]) for j in range(1, chem.nr, 2)}
    var.k = {j: coefficient.copy() for j, coefficient in made_up.items()}
    k = reader.rev_rate(var, atm).k
    assert sorted(k) == list(range(1, chem.nr + 1))
    reversible = (THERMO / network).read_text().partition('# reverse stops')[0]
    assert var.stop_rev_indx == 2 * len(LISTED.findall(reversible)) + 1
    np.testing.assert_array_equal(
        [k[i] for i in range(var.stop_rev_indx + 1, chem.nr + 1, 2)], 0
    )
    numbers = np.arange(1, var.stop_rev_indx, 2)
    assert len(numbers) > 150
    n = {
        sp: P_STANDARD / (kb * temperature) * np.exp(-chem.gibbs_sp(sp, temperature))
        for sp in {sp for j in numbers for side in reactions[j] for sp in side} - {'M'}
    }
    n['M'] = density

    forward, reverse, mass_action = [], [], []
    for j in numbers:
        rate = getattr(chem, f'v_{j}')
        args = [n[sp] for sp in inspect.getfullargspec(rate).args[2:]]
        forward.append(rate({j: k[j], j + 1: 0.0}, density, *args))
        reverse.append(-rate({j: 0.0, j + 1: k[j + 1]}, density, *args))
        mass_action.append(made_up[j] * np.prod([n[sp] for sp in reactions[j][0]], axis=0))
        reversed_grid = temperature[::-1], density[::-1]
        k_forward, k_reverse = (var.k_fun[i](*reversed_grid) for i in (j, j + 1))
        assert np.isfinite([k_forward, k_reverse, stored[j]]).all()
        k_expected = k_forward * (k[j + 1] / k[j])[::-1]
        np.testing.assert_allclose(k_reverse, k_expected, rtol=1e-12)
        # never take the rate of OH + CH3 + M from `k_fun`: it lacks the broadening factor
        if var.Rf[j] != 'OH + CH3 + M -> CH3OH + M':
            np.testing.assert_allclose(k_forward, stored[j][::-1], rtol=1e-12)
    assert np.min(forward) > 0
    np.testing.assert_allclose(forward, mass_action, rtol=1e-12)
    ratio = np.divide(reverse, forward)
    balanced = (np.abs(ratio - 1) <= 1e-11).all(axis=1)  # False for NaN
    assert [reactions[j] for j in numbers[~balanced]] == []
    three_body = np.array(['M' in reactions[j][0] for j in numbers])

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


def test_networks_keep_the_compared_reactions():
    """The number of network files that list each reaction compared below."""
    assert len(_networks_with(HNCO_LOSS)) == 13
    assert len(_networks_with(CH_FORMATION)) == 15
    assert _networks_with(CH_LOSS) == []
    assert len(_networks_with(CH2CN_ADDITION)) == 11


# reactions that a file lists twice; VULCAN then adds the 2 rates
LISTED_TWICE = {
    # an old collection with several fits, or a fit of each direction, for one reaction
    'CRAHCNO_network_old.txt': [
        'CH + H2 -> CH2 + H',
        'CH2 + H2 -> CH3 + H',
        'CH3 + H2 -> CH4 + H',
        'CN + CH -> HCN + C',
        'CN + CN + M -> NCCN + M',
        'HCN + H -> HCN + H',
        'NH + CH -> HCN + H',
        'NH3 + O -> NH2 + OH',
        'O + CH4 -> OH + CH3',
        'O + H2 -> OH + H',
        'O + HCN -> NCO + H',
        'OH + CH2 -> H2O + CH',
        'OH + CN -> HCN + O',
    ],
    # 2 sources for the same rate, 2016HIC/LOI70-75 and KIDA
    'SNCHO_photo_network_C3.txt': ['C2H2 + C -> C3 + H2'],
    # each line is written twice, with the same rate
    'TiSNCHO_photo_network.txt': [
        'TiO + M -> Ti + O + M',
        'TiO2 + M -> Ti + O2 + M',
        'VO + M -> V + O + M',
    ],
}


def _listed_twice(text):
    """Reversible reactions that stand twice in a network, in the same or the other direction.

    As in `op.ReadRate`, the last line that starts with `# reverse stops` ends them.
    """
    *_, end = re.finditer('^# reverse stops', text, re.M)
    listed = LISTED.findall(text[: end.start()])
    first, twice = set(), []
    for reaction in listed:
        sides = frozenset(_sides(reaction))
        if sides in first:
            twice.append(' '.join(reaction.split()))
        first.add(sides)
    return twice


@pytest.mark.parametrize('network', NETWORKS)
def test_no_network_lists_a_reversible_reaction_twice(network):
    """VULCAN computes the reverse of each reaction, so a second entry counts its rate twice."""
    text = (THERMO / network).read_text()
    known = LISTED_TWICE.get(network, [])
    assert sorted(_listed_twice(text)) == known
    # the first reaction once more, just above the last marker: every line between them is read
    first, end = LISTED.search(text), text.rindex('\n# reverse stops')
    added = f'{text[:end]}\n{first.group()}{text[end:]}'
    assert sorted(_listed_twice(added)) == sorted([*known, ' '.join(first[1].split())])


@pytest.mark.parametrize(
    'line', ['CS2 + H -> SH + CS', 'H + CS2 -> CS + SH', 'CS + SH -> H + CS2']
)
def test_a_second_entry_of_a_reaction_is_found(line):
    """Each way to write the CS2 reaction of the 2025 network a second time is found."""
    text = (THERMO / 'SNCHO_photo_network_2025.txt').read_text()
    added = text.replace('# 3-body', f'[ {line} ]  1E-11 0. 0.\n# 3-body', 1)
    assert _listed_twice(added) == [line]
    assert _listed_twice(f'{text}\n[ {line} ]  1E-11 0. 0.\n') == []  # it has no reverse there


def test_only_the_last_marker_ends_the_reversible_reactions():
    """A repeated reaction between 2 `# reverse stops` lines counts, one below the last does not."""
    text = '[ A -> B ]\n# reverse stops\n[ B -> A ]\n# reverse stops\n[ A -> B ]\n'
    assert _listed_twice(text) == ['B -> A']
    assert _listed_twice(text + '# reverse stops\n') == ['B -> A', 'A -> B']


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


def _gibbs_over_rt(species, temperature):
    """G / (R T) of a species from the coefficients of its NASA-9 file, temperature in K."""
    a = np.loadtxt(THERMO / 'NASA9' / f'{species}.txt').ravel()
    a = a[:10] if temperature < 1000 else a[10:]
    n = np.arange(1, 5)
    powers = temperature**n
    h = -a[0] / temperature**2 + a[1] * np.log(temperature) / temperature + a[2]
    h += np.sum(a[3:7] * powers / (n + 1)) + a[8] / temperature
    s = -a[0] / temperature**2 / 2 - a[1] / temperature + a[2] * np.log(temperature)
    s += np.sum(a[3:7] * powers / n) + a[9]
    return h - s


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_n_and_cs_react_with_the_published_rate(tmp_path, monkeypatch):
    """The 2025 network gives N + CS -> S + CN the rate of reaction 7456 of UMIST Rate22.

    That rate is 3.80e-11 (T / 300 K)^0.5 exp(-1160 K / T) cm3 s-1 (Millar et al. (2024),
    A&A 682, A109, https://doi.org/10.1051/0004-6361/202346908), an estimate and no measurement.
    The reverse rate is the forward rate over the equilibrium constant. The reaction releases
    35.5 kJ/mol (Ruscic and Bross (2024), Active Thermochemical Tables 1.202,
    https://doi.org/10.17038/CSE/2440256), so the reverse is slow; an entry S + CN -> N + CS
    without a barrier would make N + CS faster than collisions allow, about 1e-10 cm3 s-1.
    """
    network = 'SNCHO_photo_network_2025.txt'
    assert _networks_with('N + CS -> S + CN') == [network]
    assert network not in _networks_with('S + CN -> N + CS')
    chem = _compile(_reactions(network, tmp_path)[0], tmp_path)
    monkeypatch.setattr(op, 'Gibbs', chem.Gibbs)
    monkeypatch.setattr(op, 'nr', chem.nr)
    temperature = np.array([200.0, 300.0, 2000.0])  # K
    reader, var, atm = _read_rates(network, temperature, np.full(3, 1e19), tmp_path)
    var = reader.rev_rate(var, atm)
    forward = _forward_rate('N + CS -> S + CN', var)
    # the file has 3 digits of the prefactor; without the barrier 300 K gives 3.8e-11
    np.testing.assert_allclose(forward, [9.394e-14, 7.953e-13, 5.493e-11], rtol=3e-3)

    j = next(i for i, name in var.Rf.items() if _sides(name) == _sides('N + CS -> S + CN'))
    g = {sp: [_gibbs_over_rt(sp, t) for t in temperature] for sp in ('N', 'CS', 'S', 'CN')}
    log_k = np.array(g['N']) + g['CS'] - g['S'] - g['CN']
    np.testing.assert_allclose(var.k[j + 1], forward / np.exp(log_k), rtol=1e-9)
    heat = R * (log_k[0] - log_k[1]) / (1 / 200.0 - 1 / 300.0)  # J/mol, van 't Hoff
    assert heat == pytest.approx(35.5e3, abs=1e3)
    assert np.all(var.k[j + 1] < 0.1 * forward) and np.all(forward < 1e-10)


def _level_sums(atom, temperature):
    """cp / R, S / R and H / R [K] of an ideal gas of `atom` at 1 bar, from its energy levels.

    H counts from the lowest level of the neutral atom at 0 K; `temperature` in K.
    """
    mass, levels = ATOMS[atom]
    weight, energy = np.array(levels).T
    energy = 100 * h * c / k * energy  # cm-1 to K
    share = weight * np.exp((energy[0] - energy) / temperature[:, None])
    q = share.sum(axis=1)
    mean, square = share @ energy / q, share @ energy**2 / q
    states = (2 * np.pi * mass * atomic_mass * k * temperature / h**2) ** 1.5  # [m-3]
    s = 2.5 + np.log(q * states * k * temperature / 1e5) + (mean - energy[0]) / temperature
    return 2.5 + (square - mean**2) / temperature**2, s, 2.5 * temperature + mean


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_atoms_have_the_heat_data_of_their_energy_levels(tmp_path, validation_plot):
    """Heat capacity, entropy and enthalpy of each atom are those of its energy levels.

    The levels are those of the NIST Atomic Spectra Database. For N(2D), cp / R = 5/2 leaves out
    the 12.5 K between its 2 levels: 3.7e-4 at 200 K and 1.7e-4 at 298 K. The heats of formation
    at 298.15 K are the CODATA key values,
    https://www.codata.info/resources/databases/key1.html; those of N(2D) and O(1D) follow from
    the levels.
    """
    chem = _compile(_reactions('SNCHO_photo_network_2025.txt', tmp_path)[0], tmp_path)
    # K; the first one is the reference of the enthalpies; 2 ranges of a file meet at 1000 K
    t = np.array([298.15, 200.0, 999.9, 1000.0, 3000.0])

    def of_file(atom, temperature):
        low, high = chem.nasa9[atom, 'low'], chem.nasa9[atom, 'high']
        return [
            np.where(temperature < 1000, f(temperature, low), f(temperature, high)) * factor
            for f, factor in ((chem.cp_R, 1), (chem.s_R, 1), (chem.h_RT, temperature))
        ]

    deviation, h_file, h_levels = {}, {}, {}  # h: H / R [K]
    for atom in ATOMS:
        cp, s, heat = of_file(atom, t)
        np.testing.assert_allclose(chem.cp_R_sp(atom, t), cp, rtol=1e-14)
        np.testing.assert_allclose(chem.gibbs_sp(atom, t), heat / t - s, rtol=1e-12)
        cp_levels, s_levels, heat_levels = _level_sums(atom, t)
        h_file[atom], h_levels[atom] = heat, heat_levels
        warmed, warmed_levels = heat[1:] - heat[0], heat_levels[1:] - heat_levels[0]
        deviation[atom] = [
            np.max(np.abs(cp / cp_levels - 1)),
            np.max(np.abs(s / s_levels - 1)),
            np.abs(warmed[-1] / warmed_levels[-1] - 1),
        ]
        limit = np.array([4e-4 if atom == 'N_2D' else 2e-4, 1e-4, 1e-4])
        assert np.all(deviation[atom] < limit), (atom, deviation[atom])
        np.testing.assert_allclose(warmed, warmed_levels, rtol=5e-4)
        assert np.all(cp < 3)  # a molecule that rotates has at least 7/2
    for atom, (formation, uncertainty) in FORMATION.items():
        assert R * h_file[atom][0] / 1e3 == pytest.approx(formation, abs=uncertainty), atom
    for excited, atom, rtol in (('N_2D', 'N', 1e-4), ('O_1', 'O', 5e-4)):
        excitation = h_file[excited] - h_file[atom]
        np.testing.assert_allclose(excitation, h_levels[excited] - h_levels[atom], rtol=rtol)

    def figure():
        import matplotlib.pyplot as plt

        fig, (left, right) = plt.subplots(1, 2, figsize=(8.4, 4.0), layout='constrained')
        grid = np.linspace(200, 3000, 29)
        for atom, name, color in (('N_2D', 'N($^2$D)', 'C1'), ('N', 'N', 'C0')):
            left.plot(grid, R * _level_sums(atom, grid)[1], color=color, label=name)
            left.plot(grid[::4], R * of_file(atom, grid[::4])[1], 'o', mfc='none', color=color)
        left.set_xticks([1000, 2000, 3000])
        left.set_xlabel('Temperature [K]')
        left.set_ylabel(r'Entropy [J mol$^{-1}$ K$^{-1}$]')
        names = [atom.replace('_2D', '($^2$D)').replace('_1', '($^1$D)') for atom in ATOMS]
        parts = ('heat capacity', 'entropy', 'warming')
        for marker, part, values in zip('osx', parts, np.transpose([*deviation.values()])):
            right.plot(1e4 * values, names, marker, mfc='none', label=part)
        right.invert_yaxis()
        right.set_xlim(-0.1, 6.0)
        right.set_xticks([0, 2, 4])
        right.set_xlabel(r'Deviation [$10^{-4}$]')
        left.legend(loc='lower right')
        right.legend(loc='upper right')
        fig.canvas.draw()
        for ax in (left, right):
            box = ax.get_legend().get_window_extent()
            for line in ax.lines:
                assert not box.count_contains(ax.transData.transform(line.get_xydata()))
        return fig

    validation_plot(figure, 'chemical_rates_atom_heat_data')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_collisions_leave_the_thermal_share_of_excited_nitrogen(tmp_path, monkeypatch):
    """N(2D) + M -> N + M and its reverse balance at n(2D) / n(4S) = 10/4 exp(-E / kT).

    E is the mean energy of the 2 levels of N(2D) in the NIST Atomic Spectra Database. The data of
    a molecule give a share that is 1.6e3 times larger at 300 K and 8.5e3 times at 2000 K.
    """
    network = 'SNCHO_photo_network_2025.txt'
    chem = _compile(_reactions(network, tmp_path)[0], tmp_path)
    monkeypatch.setattr(op, 'Gibbs', chem.Gibbs)
    monkeypatch.setattr(op, 'nr', chem.nr)
    t = np.array([300.0, 1000.0, 2000.0])  # K
    reader, var, atm = _read_rates(network, t, np.full(3, 1e19), tmp_path)
    var = reader.rev_rate(var, atm)
    (j,) = [i for i, name in var.Rf.items() if name == 'N_2D + M -> N + M']
    weight, energy = np.array(_N_2D).T
    mean = 100 * h * c / k * np.average(energy, weights=weight)  # [K]
    share = 10 / 4 * np.exp(-mean / t)
    assert np.all(np.isfinite(var.k[j]) & (var.k[j] > 0))
    np.testing.assert_allclose(var.k[j + 1] / var.k[j], share, rtol=1e-3)
    unweighted = 10 / 4 * np.exp(-100 * h * c / k * np.mean(energy) / t)
    assert abs(unweighted[0] / share[0] - 1) > 4e-3


@pytest.mark.physics_invariant
@pytest.mark.parametrize('table', ['SNCHOPTi', 'SNCHOTi', 'SNCHOTi_ion'])
def test_fastchem_has_the_heat_data_of_excited_nitrogen(table):
    """The equilibrium at the start of a run and the reverse rates use the same N(2D)."""
    path = Path(FASTCHEM_DIR) / 'input' / f'nasa9_logK_{table}.dat'
    lines = path.read_text().splitlines()
    (row,) = [i for i, line in enumerate(lines) if line.startswith('N_2D ')]
    assert lines[row].partition('#')[0].split() == ['N_2D', ':', 'N', '1']  # 1 atom of N
    values = np.array(lines[row + 1].split(), dtype=float)
    stored = np.loadtxt(THERMO / 'NASA9' / 'N_2D.txt').ravel()
    np.testing.assert_array_equal(values, stored)
    np.testing.assert_allclose(values[2], 5 / 2, rtol=1e-12)  # cp / R of an atom


# measured second-order rate A exp(-E / T) of a break-up: A [cm3 mol-1 s-1], E [K], range [K],
# largest relative difference of the network
SHOCK_TUBE = {
    HNCO_LOSS: (1e17, 56400.0, (2120.0, 2570.0), 5e-3, 'Wu et al. (1990)', 'hnco'),
    CH_LOSS: (1.9e14, 33700.0, (2500.0, 3800.0), 0.25, 'Dean & Hanson (1992)', 'ch'),
}
# in either direction, so that a file with the break-up runs the tests below and fails them
CH_NETWORKS = _networks_with(CH_FORMATION) + _networks_with(CH_LOSS)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize(
    ('reaction', 'network'),
    [(HNCO_LOSS, name) for name in _networks_with(HNCO_LOSS)]
    + [(CH_LOSS, name) for name in CH_NETWORKS],
)
def test_a_break_up_follows_the_shock_tube_rate(
    reaction, network, tmp_path, request, monkeypatch
):
    """The break-ups of HNCO and CH follow the fits of `SHOCK_TUBE`, with 1 rate at 3 densities.

    References: Wu et al. (1990), J. Phys. Chem. 94, 3344, https://doi.org/10.1021/j100371a028,
    reaction 2 in argon; Dean and Hanson (1992), Int. J. Chem. Kinet. 24, 517,
    https://doi.org/10.1002/kin.550240602, abstract and Table I, reaction 7, in argon at 0.5 to
    1.3 atm. The files list the fit of HNCO and extend it to 500 K. They list the opposite
    reaction of CH, whose rate was chosen to give the fit at 3150 K, the 4th temperature here.
    """
    prefactor, barrier, (coldest, hottest), tolerance, source, short = SHOCK_TUBE[reaction]
    measured = np.linspace(coldest, hottest, 7)
    tco = np.r_[measured, 500.0, 1000.0] if reaction == HNCO_LOSS else measured
    fit = prefactor / N_A * np.exp(-barrier / tco)
    density = np.array([[1e12], [1e18], [1e22]])  # [M] in cm-3
    *thinner, rate = _rate(reaction, network, tco, density, tmp_path, monkeypatch)
    np.testing.assert_allclose(rate, fit, rtol=tolerance)
    np.testing.assert_allclose(rate[3], fit[3], rtol=5e-3)
    np.testing.assert_allclose(thinner, [rate, rate], rtol=1e-12)
    rate, fit = rate[: measured.size], fit[: measured.size]
    limited = rate / (1 + rate * 1e22 / 1e-12)  # with a limit of 1e-12 s-1
    assert np.all(limited < 1e-3 * fit)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        ax.semilogy(measured, rate, '-', label='VULCAN network file')
        ax.semilogy(measured, fit, 'o', mfc='none', label=f'{source}, fit')
        if reaction == CH_LOSS:
            low, high = (1 - tolerance) * fit, (1 + tolerance) * fit
            band = f'{100 * tolerance:.0f} % around the fit'
            ax.fill_between(measured, low, high, alpha=0.2, color='C1', label=band)
        ax.set_xlabel('Temperature [K]')
        ax.set_ylabel(r'Rate coefficient [cm$^3$ s$^{-1}$]')
        ax.legend(loc='upper left')
        return fig

    if network == 'SNCHO_photo_network.txt':
        request.getfixturevalue('validation_plot')(
            figure, f'chemical_rates_{short}_dissociation'
        )


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.filterwarnings('ignore::RuntimeWarning')  # K of other bonds at 100 K
@pytest.mark.parametrize('network', CH_NETWORKS)
def test_c_and_h_join_more_slowly_than_they_collide(network, tmp_path, request, monkeypatch):
    """C + H + M -> CH + M falls as 1 / T and stays below the rate of collisions, 100 to 4000 K.

    The rate coefficient times [M] is the one of C + H as 2 bodies. It must stay below
    2e-9 cm3 s-1, the largest rate coefficient that Agundez (2025), Sect. 2.1.1,
    https://doi.org/10.48550/arXiv.2506.11658, allows for 2 neutral gases. The 1 / T is a
    choice; the reverse of the fit in `SHOCK_TUBE` gives the size at 3150 K.
    """
    limit = 2e-9  # [cm3 s-1]
    pressure = np.array([[1e6], [1e3], [1e-1]])  # [dyn cm-2]
    tco = np.geomspace(100.0, 4000.0, 25)
    density = pressure / kb / tco
    rate = _rate(CH_FORMATION, network, tco, density, tmp_path, monkeypatch)
    joined = rate * density
    assert np.all((joined > 0) & (joined < limit))

    def reverse_of_fit(tco):
        """Fit of the break-up times n_CH / (n_C n_H) at equilibrium [cm6 s-1]."""
        g = {sp: np.array([_gibbs_over_rt(sp, t) for t in tco]) for sp in ('C', 'H', 'CH')}
        prefactor, barrier = SHOCK_TUBE[CH_LOSS][:2]
        fit = prefactor / N_A * np.exp(-barrier / tco)
        return fit * np.exp(g['C'] + g['H'] - g['CH']) * kb * tco / P_STANDARD

    middle = np.array([3150.0])  # of the measured range
    expected = np.broadcast_to(reverse_of_fit(middle) * middle / tco, rate.shape)
    np.testing.assert_allclose(rate, expected, rtol=5e-3)
    # below 230 K the reverse of the fit exceeds the limit, even at 1e-7 bar
    fit = reverse_of_fit(tco)
    assert (fit * density)[:, (tco > 200) & (tco < 230)].min() > limit

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        ax.loglog(tco, joined[0], '-', color='C0', label='VULCAN network file')
        ax.loglog(tco, fit * density[0], '--', color='C1', label='reverse of the fit')
        ax.axhline(limit, ls=':', color='C3', label='limit of collisions')
        ax.set_ylim(1e-15, 1e-3)
        ax.set_xticks([100, 300, 1000, 3000], ['100', '300', '1000', '3000'])
        ax.set_xlabel('Temperature [K]')
        ax.set_ylabel(r'$k\,[M]$ at 1 bar [cm$^3$ s$^{-1}$]')
        legend = ax.legend(loc='upper right')
        fig.canvas.draw()
        for line in ax.get_lines():
            path = line.get_transform().transform_path(line.get_path())
            assert not path.intersects_bbox(legend.get_window_extent(), filled=False)
        return fig

    if network == 'SNCHO_photo_network.txt':
        request.getfixturevalue('validation_plot')(figure, 'chemical_rates_ch_formation')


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
    density_grid, tco = np.meshgrid(density, [1000.0, 500.0, 2000.0])
    _, var, _ = _read_rates(network, tco.ravel(), density_grid.ravel(), tmp_path)
    second_order = _forward_rate(CH2CN_ADDITION, var).reshape(tco.shape) * density
    lindemann = k_0 * density / (1 + k_0 * density / k_inf)
    np.testing.assert_allclose(second_order, np.broadcast_to(lindemann, tco.shape), rtol=1e-6)
    np.testing.assert_allclose(second_order[:, 0], k_0 * density[0], rtol=1e-5)
    np.testing.assert_allclose(second_order[:, -1], k_inf, rtol=1e-5)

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


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_cs2_loss_follows_the_shock_tube_rate(tmp_path, validation_plot, monkeypatch):
    """The 2025 network destroys CS2 with H within a factor of 2 of the measured rate.

    The ratio of the 2 rates also changes by at most 20 %, the uncertainty of the measurement,
    over its temperature range.

    Reference: Woiki and Roth (1996), Israel J. Chem. 36, 279, Eq. 4 on p. 283,
    https://doi.org/10.1002/ijch.199600039, k = 1.4 10^15 exp(-9250 / T) cm3 mol-1 s-1 for
    CS2 + H -> SH + CS at 1170 to 1810 K, with an uncertainty of about 20 %. The 2025 file lists
    SH + CS -> CS2 + H, so its rate of the measured direction is the reverse rate, from the Gibbs
    energies. The older file lists the measured direction, 44 to 62 times too slow.
    """
    tco = np.linspace(1170.0, 1810.0, 7)
    fit = 1.4e15 / N_A * np.exp(-9250 / tco)  # [cm3 s-1]
    density = np.full(7, 1e18)  # [M] in cm-3

    table, reactions = _reactions('SNCHO_photo_network_2025.txt', tmp_path)
    chem = _compile(table, tmp_path)
    monkeypatch.setattr(op, 'Gibbs', chem.Gibbs)
    monkeypatch.setattr(op, 'nr', chem.nr)
    reader, var, atm = _read_rates('SNCHO_photo_network_2025.txt', tco, density, tmp_path)
    (number,) = [j for j, r in reactions.items() if r == _sides('SH + CS -> CS2 + H')]
    rate = reader.rev_rate(var, atm).k[number + 1]
    _, var, _ = _read_rates('SNCHO_photo_network.txt', tco, density, tmp_path)
    older = _forward_rate('CS2 + H -> SH + CS', var)
    ratio = rate / fit
    assert np.all((ratio > 0.5) & (ratio < 2))
    assert ratio.max() < 1.2 * ratio.min()
    assert np.all((older > fit / 65) & (older < fit / 40))

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2), layout='constrained')
        ax.fill_between(tco, fit / 2, fit * 2, alpha=0.2, color='C1', label='factor of 2')
        ax.errorbar(
            tco,
            fit,
            0.2 * fit,
            fmt='o',
            ms=2.5,
            capsize=4,
            color='C1',
            label='Woiki & Roth (1996), fit',
        )
        ax.semilogy(tco, rate, '-', color='C0', label='2025 network')
        ax.semilogy(tco, older, '--', color='C3', label='older network')
        ax.set_xlabel('Temperature [K]')
        ax.set_ylabel(r'Rate coefficient [cm$^3$ s$^{-1}$]')
        legend = fig.legend(loc='outside upper center', ncols=2)
        fig.canvas.draw()
        assert not legend.get_window_extent().overlaps(ax.get_window_extent())
        return fig

    validation_plot(figure, 'chemical_rates_cs2_loss')
