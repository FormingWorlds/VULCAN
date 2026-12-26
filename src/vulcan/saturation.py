"""
Saturation of the gases that condense.

H2O, NH3, H2S, S2 and S8 have the curves of AGNI, stored in `thermo/saturation/` by
`tools/saturation_tables.jl`. H2SO4 and graphite follow a law of the literature.
"""

from __future__ import annotations

import os
from functools import cache

import numpy as np

from vulcan.paths import THERMO_DIR
from vulcan.phy_const import kb


def _sulfuric_acid(temperature):
    """Eq. 5 of Ayers et al. (1980), measured from 338 to 445 K [dyn cm-2]."""
    return np.exp(16.259 - 10156.0 / temperature) * 1.01325e6  # atm to dyn cm-2


def _graphite(temperature):
    """Fit to the data of NIST [dyn cm-2]."""
    return np.exp(32.7860 - 86513.9 / (temperature + 0.480395))


TABLES = ('H2O', 'NH3', 'H2S', 'S2', 'S8')
LAWS = {'H2SO4': _sulfuric_acid, 'C': _graphite}


@cache
def _table(gas):
    """Rows of the stored curve: temperature [K] and ln p, with p in dyn cm-2."""
    path = os.path.join(THERMO_DIR, 'saturation', f'{gas}.csv')
    temperature, log10_p = np.loadtxt(
        path, delimiter=',', skiprows=6, usecols=(0, 1), unpack=True
    )
    return temperature, np.log(10) * (log10_p + 1)  # Pa to dyn cm-2


def saturation_pressure(gas: str, temperature: np.ndarray) -> np.ndarray:
    """
    Saturation pressure over the liquid or the ice of a gas.

    A stored curve is interpolated as ln p against 1/T. Below its first row, 100 K, it goes on
    with the slope of the first 2 rows, thus with a constant heat of sublimation. S2 below
    218.7 K and S8 below 152.1 K stay at 1e-19 dyn cm-2, the lowest pressure of AGNI.

    Parameters
    ----------
    gas : str
        One of `TABLES` or `LAWS`.
    temperature : np.ndarray
        Temperature [K], above 0.

    Returns
    -------
    np.ndarray
        Saturation pressure [dyn cm-2]; infinite above the last temperature of a stored curve,
        where the gas has no condensate.

    Raises
    ------
    OSError
        If the gas has neither a stored curve nor a law.
    """
    temperature = np.asarray(temperature, dtype=float)
    if gas in LAWS:
        return LAWS[gas](temperature)
    if gas not in TABLES:
        raise OSError(f'No saturation data for {gas}, see vulcan.saturation')
    rows, ln_p = _table(gas)
    x, grid = -1.0 / temperature, -1.0 / rows
    slope = (ln_p[1] - ln_p[0]) / (grid[1] - grid[0])
    ln_p = np.interp(x, grid, ln_p) + slope * np.minimum(x - grid[0], 0.0)
    return np.where(temperature > rows[-1], np.inf, np.exp(ln_p))


def supersaturation(
    gas: str,
    density: np.ndarray,
    sat_p: np.ndarray,
    temperature: np.ndarray,
    humidity: float = 1.0,
) -> np.ndarray:
    """
    Density of a gas minus its saturation density, which drives growth and evaporation.

    Where the gas has no condensate, a particle evaporates as into empty gas, with the saturation
    pressure at the last temperature of the curve at its surface.

    Parameters
    ----------
    gas : str
        Name of the gas.
    density : np.ndarray
        Number density of the gas [cm-3].
    sat_p : np.ndarray
        Saturation pressure [dyn cm-2], infinite where the gas has no condensate.
    temperature : np.ndarray
        Temperature [K].
    humidity : float, optional
        Fraction of the saturation pressure at which the gas condenses.

    Returns
    -------
    np.ndarray
        Difference of the densities [cm-3]; below 0 the condensate evaporates.
    """
    hot = np.isinf(sat_p)
    if hot.any():
        density = np.where(hot, 0.0, density)
        sat_p = np.where(hot, np.exp(_table(gas)[1][-1]), sat_p)
    return density - sat_p * humidity / kb / temperature
