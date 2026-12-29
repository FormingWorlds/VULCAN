"""Tests of the chemical networks in `thermo/` as `make_chem_funs` and `ReadRate` use them."""

from __future__ import annotations

import importlib.util
import inspect
import re
import shutil
from collections import Counter
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import N_A, R, atomic_mass, c, calorie, h, k

from vulcan import Config, op, store
from vulcan.make_chem_funs import make_chemdf, make_Gibbs, read_network
from vulcan.paths import FASTCHEM_DIR, THERMO_DIR
from vulcan.phy_const import kb

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

THERMO = Path(THERMO_DIR)
NETWORKS = sorted(path.name for path in THERMO.glob('*network*.txt'))
# with the network of Venus in `thermo/Test_networks/`, which `ReadRate` cannot read
ALL_NETWORKS = sorted(p.relative_to(THERMO).as_posix() for p in THERMO.rglob('*network*.txt'))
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


def _both_rates(network, tco, tmp_path, monkeypatch):
    """Rate coefficients of the reactions of `network` as listed and reversed, at T [K].

    The keys are the `_sides` of a reaction. The density is 1e18 cm-3 in every layer.
    """
    table, reactions = _reactions(network, tmp_path)
    chem = _compile(table, tmp_path)
    monkeypatch.setattr(op, 'Gibbs', chem.Gibbs)
    monkeypatch.setattr(op, 'nr', chem.nr)
    reader, var, atm = _read_rates(network, tco, np.full(len(tco), 1e18), tmp_path)
    k = reader.rev_rate(var, atm).k
    rates = Counter()  # a reaction with 2 lines, or listed both ways, has the sum of its rates
    for number, sides in reactions.items():
        rates[sides] += k[number]
        rates[sides[::-1]] += k[number + 1]
    return dict(rates)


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


def _atoms(species):
    """Number of atoms of each element in a species, from its name, such as `CH2_1` or `HNCO`."""
    formula = species.partition('_')[0]
    assert re.fullmatch(r'([A-Z][a-z]?\d*)+', formula), species
    atoms = Counter()
    for element, number in re.findall(r'([A-Z][a-z]?)(\d*)', formula):
        atoms[element] += int(number or 1)
    return atoms


@pytest.mark.physics_invariant
@pytest.mark.parametrize('network', ALL_NETWORKS)
def test_each_reaction_keeps_its_atoms(network):
    """Both sides of each reaction, photolysis included, hold the same atoms."""

    def atoms(side):
        return sum((_atoms(s) for s in side if s not in ('M', 'hv')), Counter())

    listed = LISTED.findall((THERMO / network).read_text())
    assert len(listed) > 100
    pairs = ((r, *map(atoms, _sides(r))) for r in listed)
    assert [r for r, left, right in pairs if left != right] == []


# species of 2 networks that `all_compose.txt` lacks, so that VULCAN cannot run these networks
WITHOUT_COMPOSITION = {
    'PHO_full_photo_network.txt': set(
        'H2POH H3PO4 HOPO HOPO2 HPO HPOH P P2 P2H P2H2 P2H4 P2O P2O2 P2O3 P4 P4O6 PH PH2 PH3 '
        'PO PO2 PO3'.split()
    ),
    'SNCHO_DMS_photo_network_Tsai2024.txt': {'CH3S2CH3', 'CH3SCH2', 'CH3SCH3', 'CH3SO'},
}
# relative tolerance of masses in `all_compose.txt` that are off; ammonia ice has the mass of NH2
INEXACT_MASS = dict.fromkeys(['COS', 'CS', 'CS2', 'H2SO4', 'H2SO4_l', 'HCS'], 3e-3)
INEXACT_MASS['NH3_l_s'] = 0.06
# IUPAC abridged standard atomic weights 2021 [g/mol], https://doi.org/10.1515/pac-2019-0603
ATOMIC_WEIGHT = {'H': 1.008, 'He': 4.0026, 'C': 12.011, 'N': 14.007, 'O': 15.999, 'S': 32.06}


@pytest.mark.physics_invariant
@pytest.mark.parametrize('network', ALL_NETWORKS)
def test_the_composition_table_agrees_with_the_species_names(network):
    """`all_compose.txt` has the atoms of each species of a network, and its mass within 0.02 %.

    `INEXACT_MASS` lists 7 species with a wider tolerance. The atoms have their atomic weights.
    """
    header, *rows = (THERMO / 'all_compose.txt').read_text().splitlines()
    elements = header.split()[1:-2]
    # VULCAN takes the first row of a species
    fields = [row.split() for row in reversed(rows) if row.strip()]
    table = {name: [float(x) for x in numbers] for name, *numbers in fields}
    weight = {element: table[element][-1] for element in ATOMIC_WEIGHT}
    assert weight == pytest.approx(ATOMIC_WEIGHT, rel=2e-4)
    listed = LISTED.findall((THERMO / network).read_text())
    species = {s for r in listed for side in _sides(r) for s in side} - {'M', 'hv'}
    assert species - set(table) == WITHOUT_COMPOSITION.get(network, set())
    for name in species & set(table):
        *numbers, charge, mass = table[name]
        atoms = _atoms(name)
        assert dict(zip(elements, numbers)) == {e: atoms[e] for e in elements}, name
        assert charge == 0
        single = sum(n * table[element][-1] for element, n in atoms.items())
        assert mass == pytest.approx(single, rel=INEXACT_MASS.get(name, 2e-4)), name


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
    # the channels to cyclic and to linear C3H, which are 1 species in this file
    'SNCHO_photo_network_C3.txt': ['C2H2 + C -> C3H + H'],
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


def _listed_rates(network, reaction, temperature):
    """A T^n exp(-E / T) [cm3 s-1] of each line of a file with a two-body reaction."""
    rates = []
    for line in (THERMO / network).read_text().splitlines():
        listed = LISTED.match(line)
        if listed and _sides(listed[1]) == _sides(reaction):
            factor, power, barrier = map(float, line[listed.end() :].split()[:3])
            rates.append(factor * temperature**power * np.exp(-barrier / temperature))
    return rates


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'reaction, n_files, tolerance, temperature, published',
    [
        # Wang et al. (1991), p. 157, 300 to 3500 K, https://doi.org/10.1002/kin.550230206
        (
            'CN + CO2 -> CO + NCO',
            15,
            0.01,
            [300.0, 1000.0, 3500.0],
            lambda t: [6.07e-18 * t**2.16 * np.exp(-13530 / t)],
        ),
        # fit to 298 to 3460 K in the NIST Kinetics Database, record 2004LU/WU8271-8278
        (
            'S + O2 -> SO + O',
            8,
            0.01,
            [298.0, 1000.0, 3460.0],
            lambda t: [1.50e-13 * (t / 298) ** 2.11 * np.exp(6070 / (R * t))],
        ),
        # Perry & Melius (1985), p. 644, 300 to 2400 K, https://doi.org/10.1016/S0082-0784(85)80553-1
        (
            'HCN + O -> NCO + H',
            15,
            0.02,
            [300.0, 1000.0, 2400.0],
            lambda t: [3.3e-16 * t**1.47 * np.exp(-7500 * calorie / (R * t))],
        ),
        (
            'HCN + O -> CO + NH',
            15,
            0.02,
            [300.0, 1000.0, 2400.0],
            lambda t: [9.0e-16 * t**1.21 * np.exp(-7600 * calorie / (R * t))],
        ),
        # Hickson et al. (2016), p. 11 of arXiv:1607.01175, channels 1a and 1b, then 1c
        (
            'C2H2 + C -> C3H + H',
            1,
            0.01,
            [52.0, 150.0, 296.0],
            lambda t: [1.2e-10 * (t / 298) ** -0.18, 1.2e-11 * (t / 298) ** 1.08],
        ),
        (
            'C2H2 + C -> C3 + H2',
            1,
            0.01,
            [52.0, 150.0, 296.0],
            lambda t: [1.7e-10 * (t / 298) ** -0.08],
        ),
    ],
)
def test_every_network_lists_the_published_rate(
    reaction, n_files, tolerance, temperature, published
):
    """Each file with a reaction gives its published rates; `CRAHCNO` networks have their own.

    `published` has 1 rate per line of the file. The files round the barriers of HCN + O to
    10 K, which is 1.6 % of the rate at 300 K, so these 2 reactions have a tolerance of 2 %.
    """
    temperature = np.array(temperature)
    files = [name for name in ALL_NETWORKS if 'CRAHCNO' not in name]
    listed = {name: _listed_rates(name, reaction, temperature) for name in files}
    listed = {name: rates for name, rates in listed.items() if rates}
    assert len(listed) == n_files
    expected = published(temperature)
    for name, rates in listed.items():
        np.testing.assert_allclose(rates, expected, rtol=tolerance, err_msg=name)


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


# gases whose row in nasa9_2002_E.txt has another name than their file; X_p and X_m are X+ and X-
TABLE_NAMES = dict(
    names.split('=')
    for names in """
    C2H2=C2H2,acetylene C2H3=C2H3,vinyl C2H4O=C2H4O,ethylen-o C2H5CHO=C3H6O,propanal
    C2H6CO=C3H6O,acetone C3H3=C3H3,2-propynl C3H4=C3H4,allene C3H5=C3H5,allyl
    C3H6=C3H6,propylene C3H7=C3H7,n-propyl C3H7_1=C3H7,n-propyl C3H7_2=C3H7,i-propyl
    C4H10=C4H10,n-butane C4H2=C4H2,butadiyne C4H6=C4H6,butadiene C4H8=C4H8,isobutene
    C4H9=C4H9,i-butyl C4H9_1=C4H9,n-butyl C4H9_2=C4H9,t-butyl C6H5=C6H5,phenyl
    CH2CCH2=C3H4,allene CH2CO=CH2CO,ketene CH2Cl=CH2CL CH3C2H=C3H4,propyne
    CH3CCH=C3H4,propyne CH3CHO=CH3CHO,ethanal CH3CO=CH3CO,acetyl CH4O2=CH3OOH CHCl=CHCL
    CO2H=COOH Cl=CL H2CCO=CH2CO,ketene H2CO=HCHO,formaldehy HC2N=HCCN HCl=HCL HOCI=HOCL
    HOCl=HOCL HONO=HNO2 HONO2=HNO3 HS=SH NCCN=C2N2 NS=SN SCl=SCL SO2Cl2=SO2CL2 e=e-
    """.split()
)
# files that differ from the table of 2002: start of the row that the file repeats, in
# new_nasa9.TXT (Burcat) or nasa9_2002_E.txt, and what differs (H: heat of formation at 298 K;
# calculated: quantum chemistry; ATcT: Active Thermochemical Tables)
KNOWN_DIFFERENCES = {
    'C2H5CHO': ('C3H6O Propionaldehyde', 'calculated entropy, 12 J/(mol K) lower'),
    'C2H6CO': ('C3H6O Acetone', 'H = -214.8 for -217.1 kJ/mol, ATcT'),
    'C2O': ('C2N2              Gurvich', 'FAULT: data of C2N2'),
    'C3H3': ('C3H3  Propargyl', 'H = 351.5 for 331.8 kJ/mol, ATcT'),
    'C3H7_1': ('C3H7,n-propyl     Radical. Ruscic', 'H = 101.3 for 100.5 kJ/mol, calculated'),
    'C4': ('C4  triplet', 'H = 1059.7 for 1033.9 kJ/mol, calculated'),
    'C4H2': ('C4H2  1,3-Butadiyne', 'H = 460.4 for 450.0 kJ/mol, ATcT'),
    'C4H6': ('C4H6  1,3-butadiene', 'calculated entropy, 15 J/(mol K) higher'),
    'C4H8': ('C4H8  Isobuten', 'calculated entropy, 6 J/(mol K) lower'),
    'C4H9': ('C4H9   ISOBUTYL', 'H = 73.8 for 57.3 kJ/mol, calculated'),
    'C4H9_1': ('C4H9  n-butyl', 'H = 81.8 for 66.5 kJ/mol, calculated'),
    'C4H9_2': ('t-C4H9  t-Butyl', 'H = 55.0 for 51.7 kJ/mol, calculated'),
    'CH3CN': ('CH3CN Methyl-Cyanid', 'H = 74.0 for 66.4 kJ/mol, source given as Melius'),
    'CO2H': ('HOCO trans', 'H = -184.8 for -213.0 kJ/mol, ATcT'),
    'CO2_p': ('CO2+ quartet', 'FAULT: data of an excited state, 389 kJ/mol higher'),
    'HCOOH': ('CH2O2  HCOOH syn', 'only the syn shape of the molecule'),
    'HNO3': ('HNO3 NITRIC ACID', 'FAULT: the range 50 to 200 K stands first'),
    'HONO': ('HONO trans', 'only the trans shape; the table has cis and trans'),
    'NH2OH': ('NH2OH  cis', 'H = -25.2 for -50.0 kJ/mol, ATcT'),
    'P4': ('P4  tetrahedral', 'H = 74.9 for 58.9 kJ/mol, calculated'),
    'PH2': ('PH2  Phosphino', 'H = 135.5 for 119.6 kJ/mol, calculated'),
    'PH3': ('PH3 Phosphine', 'H = 11.8 for 5.4 kJ/mol, calculated'),
    'PN': (None, 'FAULT: the first number of the table without its minus sign'),
    'PO2': ('PO2                G3B3', 'H = -283.5 for -281.5 kJ/mol, calculated'),
    'PS': ('PS        Denis', 'H = 159.8 for 150.4 kJ/mol'),
    'VN': (None, 'H = 524.5 for 523.0 kJ/mol; the file names Tsuji (1973)'),
}
UNREADABLE = ('C5', 'CH3Cl')  # 2 numbers of a line touch, so the model cannot read the file
# G / (R T) minus that of the table at `TABLE_T`, for the known differences without a source row
TABLE_T = np.array([500.0, 1000.0, 2000.0, 6000.0])  # [K]
NO_SOURCE_ROW = {
    'PN': (-0.204, 0.0, 0.0, 0.0),
    'VN': (0.429, 0.212, 0.108, 0.035),
}
# files whose 2 ranges do not meet at 1000 K, with the relative jump of cp, S and H; the ranges
# of graphite and liquid water meet at another temperature
JUMPS = {
    'C_graphite': (-0.3489, -0.0429, -0.0790),
    'H2O_l_s': (-0.9643, -0.9717, -0.9748),
    'HNO3': (-0.9834, -0.7358, -1.1034),
    'PN': (-0.0234, 0.0017, 0.0044),
    'TiH': (-0.9835, -0.2619, -0.1454),
    'VN': (-0.0087, 0.0, 0.0),
}
# entropy of NaOH [J mol-1 K-1] at T [K] and 1 bar, Gurvich et al. (1996), Table 3-22
NAOH_ENTROPY = {
    200: 210.715,
    298.15: 228.975,
    500: 254.821,
    1000: 291.575,
    2000: 330.791,
    3000: 354.952,
}


def _species_files():
    """Low and high range (10 numbers each) of every species file, as `make_Gibbs` reads them."""
    files = {p.stem: p for p in (THERMO / 'NASA9').glob('*.txt') if p.stem != 'nasa9_2002_E'}
    for species in UNREADABLE:
        with pytest.raises(ValueError, match='number of columns'):
            np.loadtxt(files.pop(species))
    return {name: np.loadtxt(p).ravel()[:20].reshape(2, 10) for name, p in files.items()}


def _table_rows(table):
    """Rows of a NASA-9 table: {first line of the row: [(bounds [K], 10 numbers as text), ...]}.

    The header of a range lists the powers of T of its numbers. Most rows have -2 to 4; the
    numbers of a row with fewer powers go to the places of these powers, and the rest are 0.
    """
    lines = (THERMO / 'NASA9' / table).read_text().splitlines()
    header = re.compile(r' *([\d.]+) +([\d.]+) *([1-7])((?: +(?:-[12]|[0-4])\.0){8})')
    headers = {i: match for i, line in enumerate(lines) if (match := header.match(line))}
    rows = {}
    for i, match in headers.items():
        start, end, count, powers = match.groups()
        if i - 3 not in headers:
            ranges = rows[lines[i - 2]] = []
        text = lines[i + 1].ljust(80) + lines[i + 2].ljust(80)
        values = [text[j : j + 16].strip() or '0' for j in range(0, 160, 16)]
        numbers = ['0'] * 7 + values[7:]
        for power, value in zip(powers.split()[: int(count)], values):
            numbers[int(float(power)) + 2] = value
        ranges.append(((float(start), float(end)), numbers))
    return rows


def _around_1000_k(row):
    """Numbers of the range that ends at 1000 K and of the one that starts there."""
    (low,) = [numbers for (_, end), numbers in row if end == 1000]
    (high,) = [numbers for (start, _), numbers in row if start == 1000]
    return np.array([low, high], dtype=float)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_species_files_agree_with_the_table_of_2002(tmp_path, validation_plot):
    """Entropy and Gibbs energy of each gas are those of the table of McBride et al. (2002).

    The table is `thermo/NASA9/nasa9_2002_E.txt` (NASA/TP-2002-211556). The limits are
    0.5 J mol-1 K-1 for S at 298.15 K and 0.1 for G / (R T) at `TABLE_T`, a change of about
    10 % in exp(-G / RT), the factor of a gas in an equilibrium constant. `KNOWN_DIFFERENCES` lists every
    file outside them. Both ranges of such a file repeat the row of its source, or its difference
    in G / (R T) is that of `NO_SOURCE_ROW`. The entropy of NaOH is that of Gurvich et al. (1996), J. Phys. Chem. Ref. Data 25, 1211,
    https://doi.org/10.1063/1.555982; the row of NaOH in `new_nasa9.TXT` is far from it.
    """
    chem = _compile(_reactions('CHO_thermo_network.txt', tmp_path)[0], tmp_path)
    files = _species_files()
    rows = _table_rows('nasa9_2002_E.txt')
    table = {head.split()[0]: row for head, row in rows.items()}
    assert len(table) > 2000 and set(TABLE_NAMES) <= set(files)
    n_compared, difference = 0, {}  # difference: G / (R T) of the file minus the table
    for species, (low, high) in files.items():
        name = re.sub('_m$', '-', re.sub('_p$', '+', species))
        name = TABLE_NAMES.get(species, name)
        if name not in table:
            assert species not in TABLE_NAMES, name
            continue
        n_compared += 1
        table_low, table_high = _around_1000_k(table[name])
        entropy = R * (chem.s_R(298.15, low) - chem.s_R(298.15, table_low))
        gibbs = chem.g_RT(TABLE_T, low, high) - chem.g_RT(TABLE_T, table_low, table_high)
        if abs(entropy) > 0.5 or np.any(np.abs(gibbs) > 0.1):
            difference[species] = gibbs
    assert n_compared >= 196
    assert set(difference) == set(KNOWN_DIFFERENCES)
    no_source = {species for species, (row, _) in KNOWN_DIFFERENCES.items() if row is None}
    assert no_source == set(NO_SOURCE_ROW)

    rows |= _table_rows('new_nasa9.TXT')
    for species, (source, reason) in KNOWN_DIFFERENCES.items():
        if source is None:
            expected = NO_SOURCE_ROW[species]
            np.testing.assert_allclose(difference[species], expected, atol=2e-3, err_msg=reason)
            continue
        (row,) = [rows[head] for head in rows if head.startswith(source)]
        expected = _around_1000_k(row)
        if species == 'HNO3':  # the model reads the ranges 50 to 200 K and 200 to 1000 K
            expected = np.array([numbers for _, numbers in row[:2]], dtype=float)
        np.testing.assert_allclose(files[species], expected, rtol=1e-6, err_msg=species)

    def naoh(temperature, ranges):
        low, high = (chem.s_R(temperature, numbers) for numbers in ranges)
        return R * np.where(temperature < 1000, low, high)

    published = np.array([*NAOH_ENTROPY.items()]).T
    np.testing.assert_allclose(
        naoh(published[0], files['NaOH']), published[1], atol=0.02, rtol=0
    )
    (burcat,) = [rows[head] for head in rows if head.startswith('NaOH  gas')]
    assert np.all(naoh(published[0], _around_1000_k(burcat)) - published[1] > 15)

    def figure():
        import matplotlib.pyplot as plt

        fig, (left, right) = plt.subplots(1, 2, figsize=(8.4, 4.0), layout='constrained')
        grid = np.union1d(np.linspace(200, 3000, 29), published[0])
        left.plot(grid, naoh(grid, files['NaOH']), label='species file')
        left.plot(*published, 'o', mfc='none', label='Gurvich et al.')
        left.set_xticks([1000, 2000, 3000])
        left.set_xlabel('Temperature [K]')
        left.set_ylabel(r'Entropy of NaOH [J mol$^{-1}$ K$^{-1}$]')
        left.legend(loc='lower right')
        reactions = [
            r for name in NETWORKS for r in LISTED.findall((THERMO / name).read_text())
        ]
        used = {species for r in reactions for side in _sides(r) for species in side}
        shown = sorted(used & set(difference), key=lambda species: -difference[species][0])
        for i, marker in enumerate('osD'):
            values = [np.exp(-difference[species][i]) for species in shown]
            right.semilogx(values, shown, marker, mfc='none', label=f'{TABLE_T[i]:.0f} K')
        right.axvspan(np.exp(-0.1), np.exp(0.1), alpha=0.3, color='C7')
        right.set_xlabel('Gibbs factor, file / table')
        right.set_xticks([0.01, 0.1, 1], ['0.01', '0.1', '1'], minor=False)
        right.minorticks_off()
        right.legend(loc='upper left')
        fig.canvas.draw()
        for ax in (left, right):
            box = ax.get_legend().get_window_extent()
            for line in ax.lines:
                assert not box.count_contains(ax.transData.transform(line.get_xydata()))
        return fig

    validation_plot(figure, 'chemical_rates_species_heat_data')


@pytest.mark.physics_invariant
def test_two_ranges_of_a_species_file_meet_at_1000_k(tmp_path):
    """Heat capacity, entropy and enthalpy of a gas have no jump above 0.5 % at 1000 K.

    A jump shows that 1 of the 2 ranges is wrong, or that the file has other ranges than the
    model expects. `JUMPS` names the files that have one, with its size.
    """
    chem = _compile(_reactions('CHO_thermo_network.txt', tmp_path)[0], tmp_path)
    files = _species_files()
    jumps = {}
    for species, ranges in files.items():
        low, high = ([f(1000.0, a) for f in (chem.cp_R, chem.s_R, chem.h_RT)] for a in ranges)
        jumps[species] = np.array(high) / low - 1
    assert len(jumps) > 290
    outside = {species for species, jump in jumps.items() if not np.all(abs(jump) < 5e-3)}
    assert outside == set(JUMPS)
    np.testing.assert_allclose(
        [jumps[species] for species in JUMPS], [*JUMPS.values()], atol=1e-3
    )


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


def _label_and_legend(fig, ax, ylabel=r'Rate coefficient [cm$^3$ s$^{-1}$]'):
    """Label the axes against T [K], put the legend above them without overlap, return fig."""
    ax.set_xlabel('Temperature [K]')
    ax.set_ylabel(ylabel)
    legend = fig.legend(loc='outside upper center', ncols=2)
    fig.canvas.draw()
    assert not legend.get_window_extent().overlaps(ax.get_window_extent())
    return fig


def _rates_on(reaction, tmp_path, *grids):
    """Forward rate coefficient [cm3 s-1] in the 2025 network, 1 array for each T grid [K]."""
    tco = np.concatenate(grids)
    density = np.full(len(tco), 1e18)
    _, var, _ = _read_rates('SNCHO_photo_network_2025.txt', tco, density, tmp_path)
    return np.split(_forward_rate(reaction, var), np.cumsum([len(g) for g in grids])[:-1])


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
    rates = _both_rates('SNCHO_photo_network_2025.txt', tco, tmp_path, monkeypatch)
    rate = rates[_sides('CS2 + H -> SH + CS')]
    _, var, _ = _read_rates('SNCHO_photo_network.txt', tco, np.full(7, 1e18), tmp_path)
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
        return _label_and_legend(fig, ax)

    validation_plot(figure, 'chemical_rates_cs2_loss')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_cn_and_co2_react_at_the_measured_rate(tmp_path, validation_plot):
    """CN + CO2 -> CO + NCO is within a factor of 2 of a shock tube and below 2 upper limits.

    Reference: Table IV of Wang et al. (1991), Int. J. Chem. Kinet. 23, 151,
    https://doi.org/10.1002/kin.550230206: 4.98e-10 exp(-18000 / T) cm3 s-1 at 2517 to 3509 K
    (Lindackers et al.), at most 5.0e-16 at 743 K (Wang et al.) and 4.15e-15 at 1000 K (Jacobs
    et al.). A flame gave 6.14e-12 at 1830 to 2400 K (Haynes et al.), without a barrier.
    """
    shock, limit_t = np.linspace(2517.0, 3509.0, 7), np.array([743.0, 1000.0])
    curve = np.linspace(743.0, 3509.0, 80)
    at_shock, at_limit, at_curve = _rates_on(
        'CN + CO2 -> CO + NCO', tmp_path, shock, limit_t, curve
    )
    fit, upper_limit = 4.98e-10 * np.exp(-18000 / shock), np.array([5.0e-16, 4.15e-15])
    flame = 6.14e-12  # no barrier: outside the band and above both limits
    in_band, flame_in_band = ((k / fit > 0.5) & (k / fit < 2) for k in (at_shock, flame))
    assert np.all(in_band) and not np.any(flame_in_band)
    assert np.all(at_limit < upper_limit) and not np.any(flame < upper_limit)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2), layout='constrained')
        ax.semilogy(curve, at_curve, '-', color='C0', label='VULCAN network file')
        ax.semilogy(shock, fit, 'o', mfc='none', color='C1', label='shock tube, fit')
        ax.semilogy(limit_t, upper_limit, 'v', color='C3', label='upper limit')
        ax.semilogy([1830, 2400], [6.14e-12] * 2, '--', color='C2', label='flame')
        return _label_and_legend(fig, ax)

    validation_plot(figure, 'chemical_rates_cn_co2')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_s_and_o2_react_at_the_measured_rate(tmp_path, validation_plot):
    """S + O2 -> SO + O fits a review within 1.44, its uncertainty squared, and hot data within 5 %.

    References: JPL Publication 19-5, Table 1 and note I73, 1.6e-12 exp(100 / T) cm3 s-1 from
    data at 252 to 505 K, uncertain by a factor of 1.2 at 298 K; Tsuchiya et al. (1997), Int. J.
    Chem. Kinet. 29, 57, 2.51e-11 exp(-15.3 kJ/mol / (R T)) at 980 to 1610 K, as listed in the
    NIST Chemical Kinetics Database (1997TSU/KAM57-66).
    """
    cold, hot = np.linspace(252.0, 505.0, 7), np.linspace(980.0, 1610.0, 7)
    curve = np.linspace(252.0, 1610.0, 80)
    at_cold, at_hot, at_curve = _rates_on('S + O2 -> SO + O', tmp_path, cold, hot, curve)
    jpl = 1.6e-12 * np.exp(100 / cold)
    tsuchiya = 2.51e-11 * np.exp(-15.3e3 / (R * hot))
    # The rate of O + S2 in place of S + O2 fits neither the review nor the hot data.
    o_s2_cold, o_s2_hot = (2.19e-11 * np.exp(-84 / t) for t in (cold, hot))
    fits, o_s2_fits = (np.abs(np.log(k / jpl)) < 2 * np.log(1.2) for k in (at_cold, o_s2_cold))
    assert np.all(fits) and not np.any(o_s2_fits)
    fits, o_s2_fits = (np.isclose(k, tsuchiya, rtol=0.05, atol=0) for k in (at_hot, o_s2_hot))
    assert np.all(fits) and not np.any(o_s2_fits)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2), layout='constrained')
        ax.semilogy(curve, at_curve, '-', color='C0', label='VULCAN network file')
        ax.semilogy(cold, jpl, 'o', mfc='none', color='C1', label='JPL 19-5')
        ax.semilogy(hot, tsuchiya, 's', mfc='none', color='C2', label='Tsuchiya et al. (1997)')
        return _label_and_legend(fig, ax)

    validation_plot(figure, 'chemical_rates_s_o2')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_hcn_and_o_react_at_the_evaluated_total_rate(tmp_path, validation_plot, monkeypatch):
    """All channels of HCN + O add up to the evaluated total rate, and NCO + H leads.

    Reference: Baulch et al. (2005), J. Phys. Chem. Ref. Data 34, 757, p. 833,
    https://doi.org/10.1063/1.1748524, 2.3e-18 T^2.1 exp(-3075 / T) cm3 s-1 at 450 to 2500 K,
    reliable to 0.2 in log10(k) at 450 K, rising to 0.3 at 2500 K. The network lists the channels
    to OH + CN and NO + CH the other way round: their rates come from the Gibbs energies.
    """
    tco = np.linspace(450.0, 2500.0, 30)
    rates = _both_rates('SNCHO_photo_network_2025.txt', tco, tmp_path, monkeypatch)
    channels = {
        ' + '.join(products): rate
        for (reactants, products), rate in rates.items()
        if reactants == ('HCN', 'O')
    }
    assert set(channels) == {'H + NCO', 'CO + NH', 'CN + OH', 'CH + NO'}
    leading = channels['H + NCO']
    others = np.array([rate for name, rate in channels.items() if name != 'H + NCO'])
    # The rate of the channel to OH + CN in place of NCO + H is too slow below 1500 K.
    oh_cn = 4.50e-15 * tco**1.58 * np.exp(-13400 / tco)
    leads, oh_cn_leads = (np.all(k > others, axis=0) for k in (leading, oh_cn))
    assert np.all(others > 0) and np.all(leads) and not np.any(oh_cn_leads[tco < 1500])
    total = sum(channels.values())
    evaluated = 2.3e-18 * tco**2.1 * np.exp(-3075 / tco)
    reliability = np.interp(tco, [450.0, 2500.0], [0.2, 0.3])
    sums = (total, total - leading + oh_cn)
    in_band, oh_cn_in_band = (np.abs(np.log10(k / evaluated)) < reliability for k in sums)
    assert np.all(in_band) and not np.any(oh_cn_in_band[tco < 1500])

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2), layout='constrained')
        low, high = 10**-reliability, 10**reliability
        ax.fill_between(tco, low, high, alpha=0.2, color='C1', label='Baulch et al. (2005)')
        ax.plot(tco, total / evaluated, '-', color='C0', label='sum of the channels')
        ax.plot(tco, leading / evaluated, 'C2--', label='NCO + H')
        ax.plot(tco, channels['CO + NH'] / evaluated, 'C3:', label='CO + NH')
        ax.plot(tco, channels['CN + OH'] / evaluated, 'C4-.', label='OH + CN')
        ax.set_ylim(0, 2.1)
        return _label_and_legend(fig, ax, 'Rate / evaluated total')

    validation_plot(figure, 'chemical_rates_hcn_o')
