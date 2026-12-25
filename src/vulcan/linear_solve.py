"""Linear solve of one solver step, with an error that is small for each gas, also for a rare one."""

from __future__ import annotations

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

    def __init__(self, a, nb, floor, exchanged):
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
            Solves the same system with row exchange: takes b and returns x, or raises
            `np.linalg.LinAlgError`.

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
        self._abs_a = abs(self._a)
        self._floor = floor
        self._exchanged = exchanged
        self.repeats, self.refused = 0, False
        try:
            self._lu = splu(
                self._a,
                permc_spec='NATURAL',
                diag_pivot_thresh=0.0,
                options={'Equil': False, 'SymmetricMode': True},
            )
        except RuntimeError:  # exactly singular
            self._lu = None

    def residual(self, x, b) -> float:
        """Largest residual of an equation, relative to its terms; inf if x is not finite."""
        if not np.all(np.isfinite(x)):
            return np.inf
        terms = self._abs_a @ np.abs(x) + np.abs(b) + self._floor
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
        x, error = np.zeros_like(b), np.inf
        if self.refused:
            return x
        if self._lu is not None:
            x = self._lu.solve(b)
            x += self._lu.solve(b - self._a @ x)
            error = self.residual(x, b)
        if error <= MAX_RESIDUAL:
            return x

        self.repeats += 1
        try:
            x_exchanged = self._exchanged(b)
            error_exchanged = self.residual(x_exchanged, b)
        except np.linalg.LinAlgError:
            error_exchanged = np.inf
        log.warning(
            'Linear solve: residual %.1e with the diagonal as pivots, %.1e with row exchange'
            % (error, error_exchanged)
        )
        if min(error, error_exchanged) > MAX_RESIDUAL:
            self.refused = True
            return np.zeros_like(b)
        return x_exchanged
