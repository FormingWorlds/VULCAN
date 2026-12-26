"""Unit tests for vulcan.linear_solve: the solution and the check of the linear system of a step."""

from __future__ import annotations

import logging
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from vulcan import linear_solve
from vulcan.linear_solve import MAX_RESIDUAL, LinearSolve

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

DATA = Path(__file__).parent / 'validation' / 'data'
BELOW_3 = np.nextafter(3.0, 0.0)  # the double next to 3, 4.4e-16 below it


def _exact(a, b):
    """Solution of a x = b in fractions, rounded to double at the end."""
    n = len(b)
    rows = [[Fraction(v) for v in row] + [Fraction(c)] for row, c in zip(a, b, strict=True)]
    for i in range(n):
        pivot = max(range(i, n), key=lambda r: abs(rows[r][i]))
        rows[i], rows[pivot] = rows[pivot], rows[i]
        for r in range(n):
            if r != i and rows[r][i]:
                factor = rows[r][i] / rows[i][i]
                rows[r] = [v - factor * w for v, w in zip(rows[r], rows[i], strict=True)]
    return np.array([float(rows[i][n] / rows[i][i]) for i in range(n)])


def _lapack(a):
    """Solve with row exchange, as `op.Ros2` gives it to `LinearSolve`."""
    return lambda b: np.linalg.solve(a, b)


def _three_gases(x):
    """Matrix and right-hand side of A -> 2 B (rate 2) and B + X -> A (rate 1), 1 / (r h) = 1.

    The densities of A, B and X are 1, 1 and x. The second pivot is 1 - x / 3.
    """
    a = np.array([[3.0, -x, -1.0], [-4.0, 1.0 + x, 1.0], [0.0, x, 2.0]])
    return a, np.array([-2.0 + x, 4.0 - x, -x])


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize('x', [3.0, BELOW_3, np.nextafter(BELOW_3, 0.0)])
def test_three_gases_with_a_pivot_of_zero_have_the_exact_solution(x):
    """The correction repairs a pivot of 0 or of 1 unit of round-off.

    Reference: exact arithmetic with fractions. SciPy exchanges rows for a pivot of exactly 0.
    """
    a, b = _three_gases(x)
    solve = LinearSolve(a, 2, 0.0, _lapack(a))
    np.testing.assert_allclose(solve(b), _exact(a, b), rtol=1e-14)
    assert (solve.repeats, solve.refused) == (0, False)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_residual_finds_the_error_of_a_small_pivot():
    """Without the correction the solution is wrong by 40 %, and the residual shows it."""
    a, b = _three_gases(BELOW_3)
    solve = LinearSolve(a, 2, 0.0, _lapack(a))
    raw, exact = solve._solve(b), _exact(a, b)
    assert np.max(np.abs(raw / exact - 1)) == pytest.approx(0.4, abs=0.25)
    assert solve.residual(raw, b) > 1e10 * MAX_RESIDUAL
    assert solve.residual(exact, b) < 1e-15


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_rare_gases_of_a_steam_layer_have_the_exact_solution(plot_of_run):
    """Each gas of a layer at 65 bar changes in a step of 100 s by the exact amount.

    The stored system is the chemistry of 93 gases, 1e21 to below 1 cm-3, in a column with 57 %
    water. Reference: the same system solved with 50 digits. The limit is 1e-9 of the density.
    """
    mpmath = pytest.importorskip('mpmath')
    with np.load(DATA / 'steam_layer_65bar.npz') as data:
        n = data['rate'].size
        a = np.zeros((n, n))
        a[data['row'], data['column']] = data['value']
        b, density = data['rate'], data['density']
    with mpmath.workdps(50):
        exact = mpmath.lu_solve(mpmath.matrix(a.tolist()), mpmath.matrix(b.tolist()))
        exact = np.array([float(v) for v in exact])
    present = density > 0.1  # `Config.atol`
    assert present.sum() > 60 and density[present].min() < 10 < 1e20 < density.max()

    solve = LinearSolve(a, n, 0.1 * a[0, 0], _lapack(a))
    error = np.abs(solve(b) - exact)
    assert np.all(error[present] < 1e-9 * density[present])
    assert (solve.repeats, solve.refused) == (0, False)
    exchanged = np.abs(_lapack(a)(b) - exact)[present] / density[present]
    assert exchanged.max() > 0.1  # row exchange loses the rare gases

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8.4, 4.2))
        gas = density[present]
        for values, marker, label in (
            (exchanged, 'x', 'row exchange'),
            (error[present] / gas, 'o', 'VULCAN'),
        ):
            ax.loglog(gas, np.maximum(values, 1e-17), marker, ms=5, ls='', label=label)
        ax.axhline(1e-9, color='0.55', ls='--', label='limit')
        ax.set(
            xlabel='Density of the gas [cm$^{-3}$]',
            ylabel='Error / density',
        )
        ax.set_xticks(10.0 ** np.arange(0, 22, 5))
        ax.set_yticks(10.0 ** np.arange(-16, 7, 4))
        ax.minorticks_off()
        ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize='small')
        fig.tight_layout()
        return fig

    plot_of_run(figure, 'linear_solve_rare_gases')


def _band_system(rng, n, nb):
    """Random matrix with a strong diagonal that fills the band |row - column| <= nb."""
    a = np.triu(np.tril(rng.uniform(-1, 1, (n, n)), nb), -nb)
    return a + 4 * nb * np.eye(n)


def test_every_entry_of_the_band_counts():
    """The solve uses the whole band, for 1 or more right-hand sides."""
    rng = np.random.default_rng(4)
    a, b = _band_system(rng, 12, 3), rng.uniform(-1, 1, (12, 2))
    assert a[0, 3] and a[11, 8]  # corners of the band
    solve = LinearSolve(a, 3, 0.0, _lapack(a))
    np.testing.assert_allclose(solve(b), np.linalg.solve(a, b), rtol=1e-13)
    np.testing.assert_allclose(solve(b[:, 0]), np.linalg.solve(a, b[:, 0]), rtol=1e-13)
    assert solve.repeats == 0


def test_the_floor_ignores_terms_below_the_absolute_tolerance():
    """An equation whose terms are far below the floor cannot fail the check."""
    a, b = 2.0 * np.eye(3), np.array([1e-9, 1e-9, 1e-29])
    wrong = np.array([5e-10, 5e-10, 5e-28])  # 100 times the solution of the last equation
    assert LinearSolve(a, 1, 0.0, None).residual(wrong, b) == pytest.approx(99 / 101)
    assert LinearSolve(a, 1, 1e-9, None).residual(wrong, b) < 1e-18


def test_an_equation_without_terms_is_exact_without_a_floor():
    """A gas with no density and no rates has the exact change 0, also for a floor of 0."""
    a, b = 2.0 * np.eye(3), np.array([1.0, 0.0, 4.0])
    solve = LinearSolve(a, 1, 0.0, None)
    np.testing.assert_array_equal(solve(b), [0.5, 0.0, 2.0])
    assert (solve.repeats, solve.refused) == (0, False)


def test_terms_beyond_the_largest_number_are_no_solution():
    """An equation whose terms overflow cannot be checked, also when they cancel to a finite sum."""
    a, b = np.array([[1.0, -1.0], [0.0, 0.1]]), np.array([1.0, 0.1 * 1.5e308])
    huge = np.full(2, 1.5e308)  # solves the second equation only
    solve = LinearSolve(a, 1, 0.0, None)
    assert np.isfinite(a @ huge).all()
    assert solve.residual(huge, b) == np.inf
    assert solve.residual(np.array([np.nan, 1.0]), b) == np.inf


@pytest.fixture
def poor_factors(monkeypatch):
    """Replace the factors by some that give 1.001 times the solution."""

    class Poor:
        def __init__(self, a, **options):
            self.solution = 1.001 * np.linalg.inv(a.toarray())

        def solve(self, b):
            return self.solution @ b

    monkeypatch.setattr(linear_solve, 'splu', Poor)


def test_a_poor_solution_is_replaced_by_the_one_with_row_exchange(poor_factors, caplog):
    """The second solve is used, counted for each right-hand side, and logged."""
    rng = np.random.default_rng(1)
    a, b = _band_system(rng, 9, 2), rng.uniform(-1, 1, 9)
    solve = LinearSolve(a, 2, 0.0, _lapack(a))
    with caplog.at_level(logging.WARNING):
        x = solve(b)
        solve(2 * b)
    np.testing.assert_array_equal(x, _lapack(a)(b))
    assert (solve.repeats, solve.refused) == (2, False)
    assert caplog.text.count('with row exchange') == 2


@pytest.mark.parametrize('failure', ['poor', 'singular', 'not finite'])
def test_two_poor_solutions_refuse_the_solve(poor_factors, failure):
    """Without an accurate solution, this and all later solves give zeros and do not try again."""
    a, b, calls = 2.0 * np.eye(4), np.arange(1.0, 5.0), []

    def exchanged(b):
        calls.append(b)
        if failure == 'singular':
            raise np.linalg.LinAlgError('singular matrix')
        return 0.51 * b if failure == 'poor' else np.full(4, np.nan)

    solve = LinearSolve(a, 1, 0.0, exchanged)
    assert not solve(b).any()
    assert not solve(3 * b).any()
    assert (solve.repeats, solve.refused, len(calls)) == (1, True, 1)


@pytest.mark.parametrize('residual, refused', [(0.9e-12, False), (1.1e-12, True)])
def test_the_second_solution_has_the_limit_of_the_first(poor_factors, residual, refused):
    """A solution with row exchange counts up to a residual of 1e-12, not above it."""
    a, b = 2.0 * np.eye(4), np.arange(1.0, 5.0)
    solve = LinearSolve(a, 1, 0.0, lambda b: 0.5 * b * (1 + 2 * residual))
    assert solve(b).any() != refused
    assert (solve.repeats, solve.refused) == (1, refused)


def test_a_singular_matrix_is_solved_again_and_refused():
    """A row of zeros gives no factors: the solve is refused, and nothing is raised."""
    a = np.eye(4)
    a[2, 2] = 0.0
    solve = LinearSolve(a, 1, 0.0, _lapack(a))
    with np.errstate(all='ignore'):
        x = solve(np.ones(4))
    assert (solve.repeats, solve.refused) == (1, True)
    np.testing.assert_array_equal(x, np.zeros(4))


@pytest.mark.parametrize('bad', [np.nan, np.inf])
def test_a_value_that_no_equation_uses_must_be_finite(bad):
    """An unknown with a column of zeros is in no equation, but a NaN in it is no solution."""
    solve = LinearSolve(np.diag([1.0, 0.0]), 1, 0.0, lambda b: np.array([1.0, bad]))
    x = solve(np.array([1.0, 0.0]))
    assert (solve.repeats, solve.refused) == (1, True)
    np.testing.assert_array_equal(x, np.zeros(2))


@pytest.mark.parametrize('bad', [np.nan, np.inf])
def test_a_matrix_or_right_hand_side_that_is_not_finite_is_an_error(bad):
    """The solve raises for a value that is not finite, as LAPACK does, and solves nothing."""
    a, b = np.eye(4), np.ones(4)
    solve = LinearSolve(a, 1, 0.0, _lapack(a))
    b[1] = bad
    with pytest.raises(ValueError, match='infs or NaNs'):
        solve(b)
    a[2, 3] = bad
    with pytest.raises(ValueError, match='infs or NaNs'):
        LinearSolve(a, 1, 0.0, _lapack(a))
    assert solve.repeats == 0


def _with_border(end, corner):
    """Solver of [[1, 0, corner], [-1, 1, 0], [0, -1, end]], whose corner lies outside the band.

    The determinant is end + corner, that of the band alone is end.
    """
    band = np.array([[1.0, 0.0, 0.0], [-1.0, 1.0, 0.0], [0.0, -1.0, end]])
    full = band + corner * np.outer([1.0, 0.0, 0.0], [0.0, 0.0, 1.0])
    border = np.array([0]), np.array([[0.0, 0.0, corner]])
    return full, LinearSolve(band, 1, 0.0, _lapack(band), border)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize('end', [1.0, 1e-3, 1e-6, 1e-8, 1e-10, 1e-13, 1e-16])
def test_a_row_outside_the_band_is_solved_exactly_or_refused(end):
    """A small pivot of the band is no error of the whole system, and the check sees the whole.

    Reference: exact arithmetic with fractions; the condition number is below 10 for each `end`.
    """
    full, solve = _with_border(end, 1.0)
    b = np.array([1.0, 0.3, -0.1])
    x = solve(b)
    assert np.linalg.cond(full) < 10
    assert solve.refused or np.allclose(x, _exact(full, b), rtol=1e-11, atol=0.0)
    assert end < 1e-8 or not solve.refused


@pytest.mark.parametrize('end', [1.0, 0.5])
def test_a_singular_system_with_a_regular_band_is_refused(end):
    """The band has a solution and the whole system has none: the step must be repeated."""
    full, solve = _with_border(end, -end)
    assert np.linalg.matrix_rank(full) == 2
    np.testing.assert_array_equal(solve(np.array([1.0, 0.3, -0.1])), 0.0)
    assert solve.refused


def test_the_solve_with_row_exchange_has_the_row_outside_the_band_too(poor_factors):
    """The second solution belongs to the whole matrix, and only then it counts."""
    full, solve = _with_border(1.0, 1.0)
    b = np.array([1.0, 0.3, -0.1])
    np.testing.assert_allclose(solve(b), _exact(full, b), rtol=1e-14)
    assert (solve.repeats, solve.refused) == (1, False)


@pytest.mark.parametrize('bad', [np.nan, np.inf, -np.inf])
def test_the_border_must_be_finite_before_factorisation(monkeypatch, bad):
    """The border has the same input requirement as the band."""
    monkeypatch.setattr(linear_solve, 'splu', lambda *args, **kw: pytest.fail('factorisation'))
    with pytest.raises(ValueError, match='infs or NaNs'):
        LinearSolve(
            np.eye(3), 1, 0.0, _lapack(np.eye(3)), (np.array([0]), np.array([[0.0, 0.0, bad]]))
        )


@pytest.mark.parametrize('exchange', [False, True])
@pytest.mark.parametrize('gain, refuse', [(9.999999999999995e-21, True), (5e-21, False)])
def test_a_constructed_column_with_32_held_layers(exchange, gain, refuse):
    """A small residual does not bound the error when the water payment cancels the pivot."""
    from vulcan.op import Ros2

    rate, weight = 2.0**-20, 3.125e18
    band = rate * np.eye(66)
    band[1, 0] = -rate * gain
    layers = np.arange(3, 66, 2)
    band[layers, layers - 2] = -rate
    far = np.zeros((1, 66))
    far[0, layers] = -rate * weight
    rhs = np.zeros(66)
    rhs[0] = 0.04827848045936099
    denominator = 1 - len(layers) * Fraction(gain) * Fraction(weight)
    trace = float(Fraction(gain) * Fraction(rhs[0]) / Fraction(rate) / denominator)

    def exchanged(b):
        """Use the same band width and pivots as the two-species step."""
        return Ros2.band_solve(Ros2.band_lu(band, 2), b)

    solve = LinearSolve(band, 2, 0.0, exchanged, (np.array([0]), far))
    if exchange:
        solve._solve = None
    result = solve(rhs)
    assert solve.refused == refuse
    if refuse:
        assert trace == pytest.approx(1.0, rel=1e-14)
        assert solve.repeats == 1
        assert not result.any()
    else:
        assert result[1] == pytest.approx(trace, rel=1e-12, abs=0)
        assert solve.repeats == int(exchange)


@pytest.mark.parametrize(
    'entry, refuse', [(-1 + 4.5e-10, False), (-1 + 4.4e-10, True), (1e12, True)]
)
def test_the_two_row_correction_checks_condition_and_cancellation(entry, refuse):
    """For S = diag(1 + entry, 1), the limit near cancellation is a gap of 4.44e-10."""
    band = np.eye(4)
    far = np.zeros((2, 4))
    far[0, 0] = entry
    solve = LinearSolve(band, 1, 0.0, _lapack(band), (np.array([0, 1]), far))
    rhs = np.array([0.0, 1.0, 0.0, 0.0])
    result = solve(rhs)
    assert solve.refused == refuse
    np.testing.assert_array_equal(result, np.zeros(4) if refuse else rhs)
