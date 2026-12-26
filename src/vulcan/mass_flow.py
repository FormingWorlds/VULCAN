"""
---

Flow of the gas that keeps the mass of each layer.

The layers lie between fixed pressures, so in hydrostatic balance each one holds a fixed mass of gas
per area, (difference of its 2 pressures) / g. The transport routines of `vulcan.op` mix mole
fractions. Their fluxes carry no net number of molecules, but where the mean molar mass changes with
height they carry mass from layer to layer. The gas then flows as a whole through the pressure
surfaces and brings this mass back. With F_i the upward flux of the transport routine, M = sum_i m_i
F_i its mass flux and M_top the mass that leaves the column at the top, the flux of gas i through a
pressure surface is

    J_i = F_i - (n_i / rho) (M - M_top),    rho = sum_i m_i n_i.

It carries the mass M_top through each surface. For eddies alone it is
J_i = -K_zz rho d(n_i / rho)/dz + n_i M_top / rho: eddies mix mass fractions.

Units are cgs, with masses in g mol-1. Index 0 of the vertical axis is the bottom layer.
"""

from __future__ import annotations

import numpy as np

from vulcan.water_hold import layer_heights

# Largest net mass flux into a layer, relative to the mass that moves in it and above it
MAX_NET_MASS = 1e-12


def mass_flow(change, y, atm, hold=None, made=0.0) -> tuple[np.ndarray, np.ndarray]:
    """
    Add the gas flow that keeps the mass of each layer.

    The flow through a face takes the mean of n_i / rho of the 2 layers. The part of it that is
    more than twice as fast as the mixing comes from the layer upstream only, so that no density
    becomes negative. The mass that a wind (`atm.vz`) brings into a layer leaves it sideways, and
    the mass of a flux at the bottom leaves through the bottom, both with the mixture of the layer.

    Through a held cloud flows dry gas only. The rain takes back the water that the flow lifts,
    and a second pass balances the mass of this rain. Gas that condenses elsewhere is not part of
    the law: `op.Integration` then sets the layer back to its density with its own mixture.

    Parameters
    ----------
    change : np.ndarray
        Change of the densities by chemistry and transport, with the rules of `hold`, shape
        (nz, ni) [cm-3 s-1].
    y : np.ndarray
        Number densities, shape (nz, ni) [cm-3].
    atm : store.AtmData
        Reads `ms` [g mol-1], `gas_indx`, `dzi` [cm], `vz` [cm s-1], `Kzz` and `Dzz` [cm2 s-1].
    hold : water_hold.WaterHold or None
        Held water of the run.
    made : np.ndarray or float
        Mass of gas that the chemistry makes in each layer [g mol-1 cm-3 s-1]: below 0 where gas
        condenses, above 0 where a condensate evaporates. The flow does not balance it.

    Returns
    -------
    tuple
        The change with the flow, shape (nz, ni) [cm-3 s-1], and the matrix of the flow, shape
        (nz, nz) [s-1]: its product with the densities of a gas is their change by the flow.

    Raises
    ------
    RuntimeError
        If the transport changes the mass of a layer by more than `MAX_NET_MASS` of the mass that
        moves in this layer and in those above it.
        Negative densities, which only a step too long gives, are left to the error control.
    """
    gas, heights, i = atm.gas_indx, layer_heights(atm), np.arange(len(y) - 1)
    ms = np.zeros(y.shape[1])
    ms[gas] = atm.ms[gas]
    n, rho = y[:, gas].sum(axis=1), y @ ms
    # Largest mass flux that the mean of 2 layers carries, twice the mixing [g mol-1 cm-2 s-1]
    limit = (atm.Kzz + atm.Dzz[:, gas].min(axis=1)) / atm.dzi * (n[1:] + n[:-1])
    limit *= np.minimum(rho[1:] / n[1:], rho[:-1] / n[:-1])
    below, above = rho[:-1].copy(), rho[1:].copy()
    if hold is not None:
        below[hold.interfaces] -= (y * ms)[hold.interfaces, hold.water]
        above[hold.interfaces] -= (y * ms)[hold.interfaces + 1, hold.water]

    wind = np.maximum(atm.vz, 0) * rho[:-1] + np.minimum(atm.vz, 0) * rho[1:]
    matrix = np.diag(np.diff(wind, prepend=0, append=0) / rho / heights)
    change, faces = change + matrix @ y, np.zeros((len(y) + 1, len(y)))
    moved = np.cumsum((heights * (np.abs(change) @ ms + np.abs(made)))[::-1])[::-1]
    for _ in range(1 if hold is None else 2):
        # upward mass flux through the lower face of each layer [g mol-1 cm-2 s-1]
        flow = -np.cumsum((heights * (change @ ms - made))[::-1])[::-1]
        mean = 0.5 * np.clip(flow[1:], -limit, limit)
        fast = flow[1:] - 2.0 * mean
        faces[0, 0] = flow[0] / rho[0]
        faces[i + 1, i] = (mean + np.maximum(fast, 0)) / below
        faces[i + 1, i + 1] = (mean + np.minimum(fast, 0)) / above
        carried = -np.diff(faces, axis=0) / heights[:, None]
        change, matrix = change + carried @ y, matrix + carried
        if hold is not None:
            hold.give_back(change[:, hold.water], heights)
    net = np.abs(heights * (change @ ms - made))
    j = np.argmax(net - MAX_NET_MASS * moved)
    if np.all(y >= 0) and net[j] > MAX_NET_MASS * moved[j]:
        raise RuntimeError(f'Transport gives layer {j} a mass of {net[j]:.1e} g/mol cm-2 s-1')
    return change, matrix
