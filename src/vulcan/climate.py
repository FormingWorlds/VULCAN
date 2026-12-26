"""
---

Interface between VULCAN and a climate model that updates the temperature and the eddy
diffusion profile during an integration.

A climate hook is any callable `hook(pco, Tco, species, ymix)` that returns a
`ClimateUpdate`. VULCAN passes its layer-centre pressures `pco` [dyn cm-2] from the bottom of
the column up, its temperature `Tco` [K] on those layers, the list of species names and
their volume mixing ratios `ymix`, shape (nz, ni). The hook returns the new temperature
profile, and optionally a new eddy diffusion profile, on its own pressure grid; VULCAN maps
them onto its grid with `regrid_temperature` and `regrid_kzz`. `vulcan.agni.AgniClimate` is
the hook for AGNI; a coupled framework can pass its own hook to `vulcan.run_vulcan`.

All quantities are in cgs units, as everywhere in VULCAN.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

# Error allowed in the sum of the volume mixing ratios of a level.
SUM_ERROR = 1e-6


@dataclass
class ClimateUpdate:
    """Profiles returned by a climate hook, each on the hook's own pressure grid.

    The arrays are copied, so they do not change with the hook's own arrays.

    Attributes
    ----------
    p : np.ndarray
        Pressures of `tmp` [dyn cm-2], in any order.
    tmp : np.ndarray
        Temperature [K].
    p_kzz : np.ndarray or None
        Pressures of `kzz` [dyn cm-2], in any order. None when `kzz` is None.
    kzz : np.ndarray or None
        Eddy diffusion coefficient [cm2 s-1], or None to leave VULCAN's profile unchanged.
    """

    p: np.ndarray
    tmp: np.ndarray
    p_kzz: np.ndarray | None = None
    kzz: np.ndarray | None = None

    def __post_init__(self):
        self.p, self.tmp = _checked_pair(self.p, self.tmp, 'tmp')
        if not np.all(self.tmp > 0):
            raise ValueError('Climate temperature must be positive in every layer')
        if (self.kzz is None) != (self.p_kzz is None):
            raise ValueError('Climate kzz and p_kzz must be given together')
        if self.kzz is not None:
            self.p_kzz, self.kzz = _checked_pair(self.p_kzz, self.kzz, 'kzz')
            if not np.all(self.kzz >= 0):
                raise ValueError('Climate kzz must not be negative')


def _checked_pair(p, val, name: str) -> tuple[np.ndarray, np.ndarray]:
    """Return copies of a pressure and a value profile as float arrays, after checking them.

    The copies keep the update intact when the hook's own arrays change or are freed later,
    as the arrays of a Julia model are when it solves again or is deallocated.
    """
    p = np.array(p, dtype=float).ravel()
    val = np.array(val, dtype=float).ravel()
    if p.size != val.size or p.size < 2:
        raise ValueError(
            f'Climate {name} needs at least 2 values on as many pressures, '
            f'got {val.size} values on {p.size} pressures'
        )
    if not (np.all(np.isfinite(p)) and np.all(p > 0) and np.all(np.isfinite(val))):
        raise ValueError(f'Climate {name} profile must be finite, on positive pressures')
    return p, val


def interp_logp(p_src, val_src, p_tgt) -> np.ndarray:
    """
    Interpolate linearly in log pressure; outside the source range the end values hold.

    Parameters
    ----------
    p_src : array_like
        Source pressures, in any order and in any one pressure unit shared with `p_tgt`;
        must be positive.
    val_src : array_like
        Values on `p_src`, same shape.
    p_tgt : array_like
        Target pressures, in the unit of `p_src`.

    Returns
    -------
    np.ndarray
        Values on `p_tgt`, same shape as `p_tgt`.
    """
    p_src = np.asarray(p_src, dtype=float)
    val_src = np.asarray(val_src, dtype=float)
    order = np.argsort(p_src)
    return np.interp(
        np.log(np.asarray(p_tgt, dtype=float)), np.log(p_src[order]), val_src[order]
    )


def regrid_temperature(update: ClimateUpdate, pco: np.ndarray) -> np.ndarray:
    """
    Temperature of a climate update on VULCAN's layer-centre pressures.

    Linear in log pressure. Above or below the climate grid the temperature of its top or
    bottom layer holds, so no value is extrapolated.

    Parameters
    ----------
    update : ClimateUpdate
        Climate result; `p` [dyn cm-2] and `tmp` [K] are used.
    pco : np.ndarray
        VULCAN layer-centre pressures [dyn cm-2], shape (nz,).

    Returns
    -------
    np.ndarray
        Temperature on `pco` [K], shape (nz,).
    """
    return interp_logp(update.p, update.tmp, np.asarray(pco, dtype=float))


def regrid_kzz(update: ClimateUpdate, pico_inner: np.ndarray) -> np.ndarray:
    """
    Eddy diffusion of a climate update on VULCAN's inner interfaces `pico[1:-1]`.

    Linear in log pressure of log Kzz when Kzz is positive everywhere, which reproduces a
    power law in pressure exactly; linear in Kzz otherwise. The end values hold outside the
    climate grid.

    Parameters
    ----------
    update : ClimateUpdate
        Climate result; `p_kzz` [dyn cm-2] and `kzz` [cm2 s-1] are used.
    pico_inner : np.ndarray
        VULCAN interface pressures without the top and bottom ones, `pico[1:-1]`
        [dyn cm-2], shape (nz - 1,).

    Returns
    -------
    np.ndarray
        Kzz on `pico_inner` [cm2 s-1], shape (nz - 1,).

    Raises
    ------
    ValueError
        If the update has no Kzz profile.
    """
    if update.kzz is None:
        raise ValueError('The climate update carries no kzz profile')
    p_tgt = np.asarray(pico_inner, dtype=float)
    if np.all(update.kzz > 0):
        return np.exp(interp_logp(update.p_kzz, np.log(update.kzz), p_tgt))
    return interp_logp(update.p_kzz, update.kzz, p_tgt)


def _refuse(bad, p, message):
    """Raise a ValueError with the pressure of the first level where `bad` is true.

    `p` has the pressures of the levels [dyn cm-2]; the message gives bar.
    """
    if np.any(bad):
        raise ValueError(f'{message} at {p[np.argmax(bad)] / 1e6:.4g} bar')


def map_composition(
    p_src: np.ndarray,
    species: list[str],
    ymix: np.ndarray,
    p_tgt: np.ndarray,
    current: dict[str, np.ndarray],
) -> dict[str, np.ndarray]:
    """Map VULCAN mixing ratios onto the gases and pressures of a climate model.

    A gas of the climate model that VULCAN also has takes VULCAN's profile, interpolated
    linearly in log pressure (end values hold outside VULCAN's grid). A gas that VULCAN does
    not have keeps its share from `current`, however often this map is used. The shared gases
    fill the rest of each level in the ratio of VULCAN, so that the sum is 1. VULCAN species
    absent from the climate model, such as radicals and condensates, are left out.

    Parameters
    ----------
    p_src : np.ndarray
        VULCAN pressures of `ymix` [dyn cm-2].
    species : list of str
        VULCAN species names, the columns of `ymix`.
    ymix : np.ndarray
        VULCAN volume mixing ratios [dimensionless], shape (nz, ni).
    p_tgt : np.ndarray
        Pressures of the climate model's layers [dyn cm-2].
    current : dict
        The climate model's present mixing ratio profile of each of its gases, on `p_tgt`.

    Returns
    -------
    dict
        The new mixing ratio profile of each gas of the climate model, on `p_tgt`.

    Raises
    ------
    ValueError
        If a gas has no finite mixing ratio >= 0 on each level of its model, the sum of the
        shared gases is not finite, the gases that VULCAN lacks sum to more than 1 + `SUM_ERROR`
        on a level, or they sum to less than 1 - `SUM_ERROR` where VULCAN has none of the
        shared gases.

    Notes
    -----
    The lacking gases are divided by their sum where it is above 1, and where they fill a level
    within `SUM_ERROR` and VULCAN has none of the shared gases.
    """
    p_src = np.asarray(p_src, dtype=float)
    p_tgt = np.asarray(p_tgt, dtype=float)
    ymix = np.asarray(ymix, dtype=float)
    lacking, shared = {}, {}
    for gas, prof in current.items():
        if gas in species:
            p, share, model = p_src, ymix[:, species.index(gas)], 'VULCAN'
        else:
            p, share, model = p_tgt, np.asarray(prof, dtype=float), 'the climate model'
        if share.shape != p.shape:
            raise ValueError(f'{gas} has the shape {share.shape} for {p.size} levels')
        valid = (share >= 0) & (share < np.inf)
        _refuse(~valid, p, f'{gas} has no finite mixing ratio >= 0 in {model}')
        if gas in species:
            shared[gas] = interp_logp(p_src, share, p_tgt)
        else:
            lacking[gas] = share
    kept, total = (sum(part.values(), np.zeros(p_tgt.size)) for part in (lacking, shared))
    _refuse(~np.isfinite(total), p_tgt, 'The gases of VULCAN have no finite sum')
    if (highest := kept.max()) > 1 + SUM_ERROR:
        _refuse(kept == highest, p_tgt, f'The gases VULCAN lacks sum to {highest:.10g}')
    empty = total < np.finfo(float).tiny
    _refuse(empty & (kept < 1 - SUM_ERROR), p_tgt, 'VULCAN has no gas of the climate model')
    lacking_sum = np.where(empty, kept, np.maximum(kept, 1.0))
    rest, shared_sum = np.maximum(1.0 - kept, 0.0), np.where(empty, 1.0, total)
    return {
        gas: rest * (shared[gas] / shared_sum) if gas in shared else lacking[gas] / lacking_sum
        for gas in current
    }


def max_relative_change(t_old: np.ndarray, t_new: np.ndarray) -> float:
    """
    Largest relative temperature change over the layers, max |T_new - T_old| / T_old.

    Parameters
    ----------
    t_old : np.ndarray
        Temperature before the update [K], shape (nz,); must be positive.
    t_new : np.ndarray
        Temperature after the update [K], same shape.

    Returns
    -------
    float
        The largest relative change [dimensionless].
    """
    t_old = np.asarray(t_old, dtype=float)
    return float(np.max(np.abs(np.asarray(t_new, dtype=float) - t_old) / t_old))
