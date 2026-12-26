"""Linear solve of one solver step, with an error that is small for each gas, also for a rare one."""

from __future__ import annotations

import contextlib
import logging
from functools import lru_cache

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

log = logging.getLogger('fwl.' + __name__)

MAX_RESIDUAL = 1e-12  # largest accepted residual of the equation of a gas in a layer


@lru_cache(maxsize=1)
def _band_entries(n, nb):
    """Row and column, in column order, of the entries with |row - column| <= nb."""
    column, offset = np.divmod(np.arange(n * (2 * nb + 1)), 2 * nb + 1)
    row = column + offset - nb
    inside = (row >= 0) & (row < n)
    return row[inside], column[inside]


def _bordered(solve, left, right):
    """
    Solver of B + L R with a band matrix B and few columns L and rows R, by the Woodbury formula.

    x = z - C (1 + R C)^-1 R z, with B z = b and B C = L.

    Parameters
    ----------
    solve : callable
        Solves the band matrix for one or more right-hand sides.
    left : np.ndarray
        The columns L, shape (n, m).
    right : np.ndarray
        The rows R, shape (m, n); the product with L is in s-1.

    Returns
    -------
    callable
        Solves the whole matrix for one right-hand side, shape (n,).

    Raises
    ------
    np.linalg.LinAlgError
        If the whole matrix is singular.
    """
    columns = solve(left)
    small = np.linalg.inv(np.eye(len(right)) + right @ columns)

    def solve_whole(b):
        x = solve(b)
        return x - columns @ (small @ (right @ x))

    return solve_whole


class LinearSolve:
    """
    Solve A x = b with the diagonal of A as pivots, and check the equation of each unknown.

    An exchange of rows compares entries of a main gas (1e21 cm-3) with those of a rare one
    (1 cm-3) and leaves a random error in the rare one. Without it, the pivots do not depend on
    the units of the unknowns, so the error of each gas follows its own density. One correction
    with the same factors brings the residual of each equation to round-off (Higham 1991,
    https://doi.org/10.1007/BF01933262, Theorems 2.1 and 2.2).

    No theorem excludes a small pivot, so each solution is checked. The residual of equation i is
    |b - A x|_i / (|A| |x| + |b| + floor)_i. Above `MAX_RESIDUAL`, the system is solved again with
    row exchange, and that solution counts when its residual is within the limit. When both are
    above it, `refused` is True and the step must be repeated with a shorter time step.

    Attributes
    ----------
    repeats : int
        Number of right-hand sides that were solved again with row exchange.
    refused : bool
        True when a right-hand side has no accurate solution; it and all later ones give zeros.
    """

    def __init__(self, a, nb, floor, exchanged, border=None):
        """
        Parameters
        ----------
        a : np.ndarray
            Square matrix with entries only where |row - column| <= nb [s-1].
        nb : int
            Bandwidth, the number of species.
        floor : float
            Terms of an equation that count as zero [cm-3 s-1].
        exchanged : callable
            Solves the system of `a` with row exchange: takes b and returns x, or raises
            `np.linalg.LinAlgError`.
        border : tuple of np.ndarray, optional
            Columns and rows whose product adds entries outside the band, as in `_bordered`.
            The correction and the check use the whole matrix.

        Raises
        ------
        ValueError
            If a contains infs or NaNs.
        """
        n = a.shape[0]
        row, column = _band_entries(n, nb)
        value = a[row, column]
        if not np.all(np.isfinite(value)):
            raise ValueError('array must not contain infs or NaNs')
        used = value != 0
        start = np.concatenate([[0], np.cumsum(np.bincount(column[used], minlength=n))])
        self._a = csc_matrix((value[used], row[used], start), shape=(n, n))
        self._floor = floor
        self._exchanged = exchanged
        self.repeats, self.refused = 0, False
        self._solve = None
        with contextlib.suppress(RuntimeError, np.linalg.LinAlgError):  # exactly singular
            lu = splu(self._a, permc_spec='NATURAL', diag_pivot_thresh=0.0)
            self._solve = lu.solve if border is None else _bordered(lu.solve, *border)
        if border is not None:
            self._a = self._a + csc_matrix(border[0]) @ csc_matrix(border[1])
            self._exchanged = lambda b: _bordered(exchanged, *border)(b)
        self._abs_a = abs(self._a)

    def residual(self, x, b) -> float:
        """Largest residual of an equation, relative to its terms; inf if x or a term is not finite."""
        terms = self._abs_a @ np.abs(x) + np.abs(b) + self._floor
        if not (np.all(np.isfinite(x)) and np.all(np.isfinite(terms))):
            return np.inf
        terms[terms == 0] = 1.0  # an equation without terms has the residual 0
        return float(np.max(np.abs(b - self._a @ x) / terms))

    def __call__(self, b):
        """
        Solve A x = b.

        Parameters
        ----------
        b : np.ndarray
            Right-hand side [cm-3 s-1], or one right-hand side per column.

        Returns
        -------
        np.ndarray
            Solution x [cm-3]; zeros when the solve is `refused`.

        Raises
        ------
        ValueError
            If b contains infs or NaNs.
        """
        b = np.asarray_chkfinite(b)
        if self.refused:
            return np.zeros_like(b)
        error = error_exchanged = np.inf
        if self._solve is not None:
            x = self._solve(b)
            x += self._solve(b - self._a @ x)
            error = self.residual(x, b)
            if error <= MAX_RESIDUAL:
                return x

        self.repeats += 1
        try:
            x = self._exchanged(b)
            error_exchanged = self.residual(x, b)
        except np.linalg.LinAlgError:
            pass
        log.warning(
            'Linear solve: residual %.1e with the diagonal as pivots, %.1e with row exchange'
            % (error, error_exchanged)
        )
        if error_exchanged <= MAX_RESIDUAL:
            return x
        self.refused = True
        return np.zeros_like(b)
