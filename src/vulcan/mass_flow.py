"""
---

Flow of the gas that keeps the mass of each layer.

The layers lie between fixed pressures, so in hydrostatic balance each one holds a fixed mass of gas
per area, (difference of its 2 pressures) / g. The transport routines of `vulcan.op` mix mole
fractions. Their fluxes carry no net number of molecules, but where the mean molar mass changes with
height they carry mass from layer to layer. The gas then flows as a whole through the pressure
surfaces and brings this mass back. With F_i the upward flux of the transport routine without the
wind, M = sum_i m_i F_i its mass flux and M_top the mass that leaves the column at the top, the flux
of gas i through a pressure surface is

    J_i = F_i - (n_i / rho) (M - M_top),    rho = sum_i m_i n_i.

It carries the mass M_top through each surface. For eddies alone it is
J_i = -K_zz rho d(n_i / rho)/dz + n_i M_top / rho: eddies mix mass fractions. The flux of a wind
(`use_vz`) comes on top.

Units are cgs, with masses in g mol-1. Index 0 of the vertical axis is the bottom layer.
"""

from __future__ import annotations

import numpy as np

from vulcan.water_hold import layer_heights

# Largest net mass flux through a face, relative to the mass that moves in the layers above it
MAX_NET_MASS = 1e-12


def mass_flow(change, y, atm, mass, hold=None) -> tuple[np.ndarray, np.ndarray, float]:
    """
    Add the gas flow that keeps the mass of each layer.

    The flow through a face takes the mean of n_i / rho of the 2 layers. The part of it that is
    more than twice as fast as the mixing comes from the layer upstream only, so that no density
    becomes negative. The mass that a wind (`atm.vz`) brings into a layer leaves it sideways, and
    the mass of a flux at the bottom leaves through the bottom, both with the mixture of the layer.

    Through a held cloud flows dry gas only. The rain takes back the water that the flow lifts,
    and a second pass balances the mass of this rain. A density that a step holds has no mass in
    its layer, so the other gases balance each other. `op.Ros2` replaces the mass that condenses
    in a layer, or that the reactions give to a held gas, with the mixture of the layer.
    Each face is closed for the gases that change in the layer above it. Where a gas is held only
    below its cold trap, the highest held layer gains as much of the other gases as this gas
    brings up through the trap, and the scaling after the step takes it out.

    Parameters
    ----------
    change : np.ndarray
        Change of the densities by the transport, with the rules of `hold`, shape (nz, ni)
        [cm-3 s-1].
    y : np.ndarray
        Number densities, shape (nz, ni) [cm-3].
    atm : store.AtmData
        Reads `ms` [g mol-1], `gas_indx`, `dzi` [cm], `vz` [cm s-1], `Kzz` and `Dzz` [cm2 s-1].
    mass : np.ndarray
        Molar mass of each gas that a step changes, shape (nz, ni) [g mol-1]. It is 0 for
        condensates, for a gas whose density is held in the layer, and for all gases of a lowest
        layer that is a reservoir.
    hold : water_hold.WaterHold or None
        Held water of the run.

    Returns
    -------
    tuple
        The change with the flow, shape (nz, ni) [cm-3 s-1]; the matrix of the flow, shape
        (nz, nz) [s-1]: its product with the densities of a gas is their change by the flow; and
        the share of the lowest layer that enters through the bottom in 1 s [s-1].

    Raises
    ------
    RuntimeError
        If the gas brings more mass through the lower face of a layer than leaves at the top, by
        more than `MAX_NET_MASS` of the mass that moves in this layer and in those above it.
        Negative densities, which only a step too long gives, are left to the error control.
    """
    heights, i = layer_heights(atm), np.arange(len(y) - 1)
    n, rho = y[:, atm.gas_indx].sum(axis=1), (y * mass).sum(axis=1)
    # molecules and mass of the gas that flows, below and above each face [cm-3], [g mol-1 cm-3]
    low = np.array([n[:-1], (y[:-1] * mass[1:]).sum(axis=1)])
    high = np.array([n[1:], rho[1:]])
    if hold is not None:
        water = np.outer([1.0, atm.ms[hold.water]], y[:, hold.water])
        low[:, hold.interfaces] -= water[:, hold.interfaces]
        high[:, hold.interfaces] -= water[:, hold.interfaces + 1]
    for density in (rho, low[1], high[1]):  # without a gas that changes there is no flow
        density[density == 0] = 1.0
    # Largest mass flux that the mean of 2 layers carries, twice the mixing [g mol-1 cm-2 s-1]
    limit = (atm.Kzz + atm.Dzz.min(axis=1)) / atm.dzi * (low[0] + high[0])
    limit *= np.minimum(low[1] / low[0], high[1] / high[0])

    wind = np.maximum(atm.vz, 0)[:, None] * y[:-1] + np.minimum(atm.vz, 0)[:, None] * y[1:]
    brought = np.diff(wind, axis=0, prepend=0, append=0)
    matrix = np.diag((brought * mass).sum(axis=1) / rho / heights)
    change, through = change + matrix @ y, 0.0
    # faces[k] @ densities of a gas is its upward flux by the flow through face k; [cm s-1]
    faces = np.zeros((len(y) + 1, len(y)))

    def carries(change):
        """Mass that the transport takes up through the lower face of each layer, less the loss."""
        return (np.cumsum((heights[:, None] * change)[::-1], axis=0)[::-1] * mass).sum(axis=1)

    moved = carries(np.abs(change))
    for _ in range(1 if hold is None else 2):
        through = through - carries(change)  # mass flux of the flow, up [g mol-1 cm-2 s-1]
        mean, before = 0.5 * np.clip(through[1:], -limit, limit), faces.copy()
        fast = through[1:] - 2.0 * mean
        faces[0, 0] = through[0] / rho[0]
        faces[i + 1, i] = (mean + np.maximum(fast, 0)) / low[1]
        faces[i + 1, i + 1] = (mean + np.minimum(fast, 0)) / high[1]
        carried = -np.diff(faces - before, axis=0) / heights[:, None]
        lift, matrix = carried @ y, matrix + carried
        if hold is not None:
            hold.give_back(lift[:, hold.water], heights)
        change, moved = change + lift, moved + carries(np.abs(lift))
    net = np.abs(carries(change))
    j = np.argmax(net - MAX_NET_MASS * moved)
    if np.all(y >= 0) and net[j] > MAX_NET_MASS * moved[j]:
        raise RuntimeError(
            f'Transport brings {net[j]:.1e} g/mol cm-2 s-1 of gas into layer {j}'
        )
    return change, matrix, faces[0, 0] / heights[0]
