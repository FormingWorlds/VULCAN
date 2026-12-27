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
from scipy.constants import N_A, R, calorie

from vulcan import Config, op, store
from vulcan.make_chem_funs import make_chemdf, make_Gibbs, read_network
from vulcan.paths import THERMO_DIR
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
CH2CN_ADDITION = 'CH2CN + H + M -> CH3CN + M'
P_STANDARD = 1e6  # standard pressure of the Gibbs energies, 1 bar in dyn cm-2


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


@pytest.mark.physics_invariant
@pytest.mark.parametrize('network', ALL_NETWORKS)
def test_the_composition_table_agrees_with_the_species_names(network):
    """`all_compose.txt` has the atoms of each species of a network, and its mass within 0.02 %.

    `INEXACT_MASS` lists 7 species with a wider tolerance.
    """
    header, *rows = (THERMO / 'all_compose.txt').read_text().splitlines()
    elements = header.split()[1:-2]
    # VULCAN takes the first row of a species
    fields = [row.split() for row in reversed(rows) if row.strip()]
    table = {name: [float(x) for x in numbers] for name, *numbers in fields}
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


def test_networks_keep_the_two_compared_reactions():
    """The number of network files that list each reaction compared below."""
    assert len(_networks_with(HNCO_LOSS)) == 13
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


def _listed_rate(network, reaction, temperature):
    """Sum of A T^n exp(-E / T) [cm3 s-1] over the lines of a file with a two-body reaction.

    None if the file does not list the reaction.
    """
    rates = []
    for line in (THERMO / network).read_text().splitlines():
        listed = LISTED.match(line)
        if listed and _sides(listed[1]) == _sides(reaction):
            factor, power, barrier = map(float, line[listed.end() :].split()[:3])
            rates.append(factor * temperature**power * np.exp(-barrier / temperature))
    return sum(rates) if rates else None


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'reaction, n_files, temperature, published',
    [
        # Wang et al. (1991), p. 157, 300 to 3500 K, https://doi.org/10.1002/kin.550230206
        (
            'CN + CO2 -> CO + NCO',
            15,
            [300.0, 1000.0, 3500.0],
            lambda t: 6.07e-18 * t**2.16 * np.exp(-13530 / t),
        ),
        # fit to 298 to 3460 K in the NIST Kinetics Database, record 2004LU/WU8271-8278
        (
            'S + O2 -> SO + O',
            8,
            [298.0, 1000.0, 3460.0],
            lambda t: 1.50e-13 * (t / 298) ** 2.11 * np.exp(6070 / (R * t)),
        ),
        # Perry & Melius (1985), p. 644, 300 to 2400 K, https://doi.org/10.1016/S0082-0784(85)80553-1
        (
            'HCN + O -> NCO + H',
            15,
            [300.0, 1000.0, 2400.0],
            lambda t: 3.3e-16 * t**1.47 * np.exp(-7500 * calorie / (R * t)),
        ),
        (
            'HCN + O -> CO + NH',
            15,
            [300.0, 1000.0, 2400.0],
            lambda t: 9.0e-16 * t**1.21 * np.exp(-7600 * calorie / (R * t)),
        ),
        # Hickson et al. (2016), p. 11 of arXiv:1607.01175, channels 1a and 1b, then 1c
        (
            'C2H2 + C -> C3H + H',
            1,
            [52.0, 150.0, 296.0],
            lambda t: 1.2e-10 * (t / 298) ** -0.18 + 1.2e-11 * (t / 298) ** 1.08,
        ),
        (
            'C2H2 + C -> C3 + H2',
            1,
            [52.0, 150.0, 296.0],
            lambda t: 1.7e-10 * (t / 298) ** -0.08,
        ),
    ],
)
def test_every_network_lists_the_published_rate(reaction, n_files, temperature, published):
    """Each file with a reaction gives its published rate; `CRAHCNO` networks have their own.

    The files round the barriers of HCN + O to 10 K, which is 1.6 % of the rate at 300 K.
    """
    temperature = np.array(temperature)
    rates = {
        name: _listed_rate(name, reaction, temperature)
        for name in ALL_NETWORKS
        if 'CRAHCNO' not in name
    }
    ratios = {name: k / published(temperature) for name, k in rates.items() if k is not None}
    assert len(ratios) == n_files
    wrong = {n: r for n, r in ratios.items() if not np.allclose(r, 1, rtol=0.02, atol=0)}
    assert wrong == {}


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


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize('network', _networks_with(HNCO_LOSS))
def test_hnco_dissociation_follows_the_shock_tube_rate(network, tmp_path, request):
    """HNCO + M -> H + NCO + M has the measured second-order rate.

    Reference: Wu et al. (1990), J. Phys. Chem. 94, 3344, https://doi.org/10.1021/j100371a028,
    k = 10^17.0 exp(-56400 / T) cm3 mol-1 s-1 for HNCO + Ar -> H + NCO + Ar at 2120 to 2570 K.
    A second-order rate coefficient does not depend on the total density.
    """
    tco = np.linspace(2120.0, 2570.0, 7)
    _, var, _ = _read_rates(network, tco, np.full(7, 1e18), tmp_path)
    rate = _forward_rate(HNCO_LOSS, var)
    fit = 1e17 / N_A * np.exp(-56400 / tco)
    np.testing.assert_allclose(rate, fit, rtol=5e-3)
    _, thin, _ = _read_rates(network, tco, np.full(7, 1e12), tmp_path)
    np.testing.assert_allclose(_forward_rate(HNCO_LOSS, thin), rate, rtol=1e-12)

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
    ratio = at_shock / fit
    assert np.all((ratio > 0.5) & (ratio < 2))
    assert np.all(at_limit < upper_limit)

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
    assert np.all(np.abs(np.log(at_cold / jpl)) < 2 * np.log(1.2))
    np.testing.assert_allclose(at_hot, tsuchiya, rtol=0.05)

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
    others = [rate for name, rate in channels.items() if name != 'H + NCO']
    assert np.all(np.array(others) > 0) and np.all(leading > others)
    total = sum(channels.values())
    evaluated = 2.3e-18 * tco**2.1 * np.exp(-3075 / tco)
    reliability = np.interp(tco, [450.0, 2500.0], [0.2, 0.3])
    assert np.all(np.abs(np.log10(total / evaluated)) < reliability)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.2), layout='constrained')
        low, high = 10**-reliability, 10**reliability
        ax.fill_between(tco, low, high, alpha=0.2, color='C1', label='Baulch et al. (2005)')
        ax.plot(tco, total / evaluated, '-', color='C0', label='sum of the channels')
        for name, label, style in (
            ('H + NCO', 'NCO + H', 'C2--'),
            ('CO + NH', 'CO + NH', 'C3:'),
            ('CN + OH', 'OH + CN', 'C4-.'),
        ):
            ax.plot(tco, channels[name] / evaluated, style, label=label)
        ax.set_ylim(0, 2.1)
        return _label_and_legend(fig, ax, 'Rate / evaluated total')

    validation_plot(figure, 'chemical_rates_hcn_o')
