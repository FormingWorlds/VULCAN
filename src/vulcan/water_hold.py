"""
---

Water held where a climate model rained it out.

A climate model such as AGNI lowers the water of a cold cloud to saturation, and the rain
evaporates below the cloud. `WaterHold` keeps this state in the solver of `vulcan.op`: the
water of the cloud layers stays at its start mixing ratio, from the cloud base to the cold trap
(the top layer of the cloud). The gas above the trap is free.

Two rules keep the budget of every element closed:

1. The layer below the cloud pays for the water that the held layers lose or gain by chemistry
   and transport, in the same step. Mixing through the cloud base cancels in this sum: the
   vapour that rises falls back as rain.
2. Inside the cloud every other species, gas or particle, mixes by its ratio to the dry gas,
   flux = -(K_zz + D) (n - n_w) d[n_i / (n - n_w)] / dz, so that no dry gas flows
   down out of the layers from which the water rained out. The parts of the molecular flux that
   gravity and the temperature gradient drive, and the fall of particles, stay as they are.

Units are cgs. Index 0 of the vertical axis is the bottom layer.
"""

from __future__ import annotations

import logging
from numbers import Real

import numpy as np

from vulcan.config import Config

log = logging.getLogger('fwl.' + __name__)

# Upper limit of a pressure [dyn cm-2]: an integer above 1e308 has no value as a float
MAX_PRESSURE = 1e30
# Largest water mixing ratio of a held layer or of the layer below the cloud. The rain carries
# 1 / (1 - x) times the water that eddies mix up: 10 times at this limit.
MAX_WATER = 0.9
# Largest sum of the errors that the rules make, relative to the largest H and O columns so far
MAX_ERROR = 1e-6
# The same sum for the whole solver step, from which `WaterHold.report` warns
WARN_DRIFT = 1e-4
# Round-off of the water that a layer pays, relative to the gas of the cloud above it
ROUND_OFF = 1e-13
# An error up to this many times the water that counts as none never stops a run
FREE_ERROR = 10
# Relative tolerance of the pressures of a cloud: the grid misses `P_b` and `P_t` by round-off
P_ROUND = 1e-9
# Relative change of the water below the clouds from which `WaterHold.report` warns
WARN_CHANGE = 0.1
NO_WATER = 'The layer below a held cloud has no water left to pay'


def check_hold_config(vulcan_cfg: Config, coupled: bool = False) -> None:
    """
    Refuse settings with which water cannot be held, before any work is done.

    Parameters
    ----------
    vulcan_cfg : Config
        Run configuration; reads `hold_water_clouds`, `use_ion`, `use_vm_mol`, `use_vz`, `vz_prof`,
        `const_vz`, `non_gas_sp`, `use_condense`, `condense_sp`, `use_relax` and `fix_species`.
    coupled : bool
        Whether a climate model updates the temperature during the run.

    Raises
    ------
    ValueError
        If `hold_water_clouds` is not a list of pairs of pressures between 0 and `MAX_PRESSURE`
        with the base first; or if it is combined with a climate update, a vertical wind, the
        upwind scheme for molecular diffusion, H2O that is no gas or condenses in VULCAN,
        `use_relax` or `fix_species`.
    """
    clouds = vulcan_cfg.hold_water_clouds
    if not isinstance(clouds, (list, tuple)):
        raise ValueError(f'hold_water_clouds must be a list of pairs, got {clouds!r}')
    for cloud in clouds:
        if not (
            isinstance(cloud, (list, tuple))
            and len(cloud) == 2
            and all(
                isinstance(p, Real) and not isinstance(p, bool) and 0 < p < MAX_PRESSURE
                for p in cloud
            )
            and cloud[0] >= cloud[1]
        ):
            raise ValueError(
                'each cloud of hold_water_clouds needs the pressures (base, trap) in dyn cm-2, '
                f'positive, below {MAX_PRESSURE:.0e} and with base >= trap; got {cloud!r}'
            )
    if not clouds:
        return
    wind = vulcan_cfg.use_vz and (vulcan_cfg.vz_prof != 'const' or vulcan_cfg.const_vz != 0)
    condensing = vulcan_cfg.use_condense and 'H2O' in vulcan_cfg.condense_sp
    for refused, reason in (
        (coupled, 'a climate update, which moves the cloud'),
        (wind, 'a vertical wind (use_vz), which carries water through the cloud'),
        (vulcan_cfg.use_ion, 'use_ion'),
        (vulcan_cfg.use_vm_mol, 'use_vm_mol'),
        ('H2O' in vulcan_cfg.non_gas_sp, 'H2O in non_gas_sp'),
        (condensing, 'H2O in condense_sp'),
        (vulcan_cfg.use_condense and vulcan_cfg.use_relax, 'use_relax'),
        (vulcan_cfg.use_condense and vulcan_cfg.fix_species, 'fix_species'),
    ):
        if refused:
            raise ValueError(f'hold_water_clouds cannot be combined with {reason}')


def layer_heights(atm) -> np.ndarray:
    """
    Height of each layer in the transport scheme of `op.ODESolver`.

    Parameters
    ----------
    atm : store.AtmData
        Reads `dzi`, the distances of the layer centres [cm].

    Returns
    -------
    np.ndarray
        Shape (nz,) [cm]. The column sum of these heights times a density changes only by the
        fluxes at the 2 ends.
    """
    dzi = atm.dzi
    return np.concatenate([dzi[:1], 0.5 * (dzi[:-1] + dzi[1:]), dzi[-1:]])


def cloud_layers(clouds, pco, x_water) -> list[np.ndarray]:
    """
    Layers of each cloud, from the lowest cloud up.

    A cloud holds the layers whose centre lies between its base and its trap. A cloud that
    reaches the lowest layer has no layer below it that can take the rain: it gives a warning
    and is left out. The next cloud needs a free layer above it all the same, because the rain
    of a cloud evaporates in the gas below it, not in another cloud.

    Parameters
    ----------
    clouds : list of tuple
        Pressures (base, trap) of each cloud [dyn cm-2].
    pco : np.ndarray
        Pressure of the layer centres, from the bottom up [dyn cm-2].
    x_water : np.ndarray
        Mixing ratio of H2O in each layer.

    Returns
    -------
    list of np.ndarray
        Indices of the held layers of each cloud, from the base to the trap.

    Raises
    ------
    ValueError
        If a cloud covers no layer or leaves no free layer above the cloud below it; or if the
        water of one of its layers or of the layer below it is not between 0 and `MAX_WATER`.
    """
    layers, top = [], -2  # `top` is the highest layer of the clouds so far, held or not
    for base, trap in sorted(map(tuple, clouds), reverse=True):
        held = np.flatnonzero((pco <= base * (1 + P_ROUND)) & (pco >= trap * (1 - P_ROUND)))
        name = f'cloud from {base:.3g} to {trap:.3g} dyn cm-2 of hold_water_clouds'
        if held.size == 0:
            raise ValueError(f'the {name} covers no layer')
        if held[0] < top + 2:
            raise ValueError(f'the {name} leaves no free layer above the cloud below it')
        top = held[-1]
        if held[0] == 0:
            log.warning(f'The {name} reaches the lowest layer: its water is not held')
            continue
        x = x_water[held[0] - 1 : held[-1] + 1]
        if not np.all((x >= 0) & (x <= MAX_WATER)):
            raise ValueError(
                f'the {name} has more than {MAX_WATER:.0%} of water, or a wrong value: in steam '
                'the flow of vapour and rain, not mixing, sets the gas'
            )
        layers.append(held)
    return layers


class WaterHold:
    """
    Held water of one run: the cloud layers, their mixing ratios and the budget.

    The solver calls `tendency`, `matrix` and `bordered` within a step, `restore` and
    `check_payment` at its end, and `accept` when the run goes on from the step.

    Attributes
    ----------
    clouds : list of np.ndarray
        Held layers of each cloud, from the base to the trap.
    ratio : list of np.ndarray
        Held mixing ratio of H2O among the gases of these layers.
    error : np.ndarray
        Sizes of the changes of the H and O columns [cm-2] that the 2 rules make, added up over
        all accepted steps. They are zero in exact arithmetic.
    column : np.ndarray
        Largest H and O columns so far [cm-2]: a start without H can get it through the bottom.
    drift : np.ndarray
        The same for the whole solver step, without the boundary fluxes. It also holds the
        round-off of chemistry, transport and the band solver, which a run without a cloud
        has too. Fixed bottom ratios, the clipping in `op.Ros2` and the step back to a fixed
        density in `op.Integration` are not in it.
    short : bool
        Whether the last step took more water from a layer below a cloud than it had.
    """

    def __init__(self, clouds, var, atm, water, atoms, use_moldiff):
        """
        Parameters
        ----------
        clouds : list of np.ndarray
            Held layers of each cloud, from `cloud_layers`; at least 1 cloud.
        var : store.Variables
            Start state; reads `y` [cm-3].
        atm : store.AtmData
            Atmospheric structure.
        water : int
            Index of H2O among the species.
        atoms : np.ndarray
            Number of H and of O atoms in each species, shape (ni, 2).
        use_moldiff : bool
            Whether the transport has molecular diffusion.
        """
        self.clouds, self.water, self.atoms = clouds, water, atoms
        self.use_moldiff = use_moldiff
        x = var.y[:, water] / var.y[:, atm.gas_indx].sum(axis=1)
        self.ratio = [x[held] for held in clouds]
        self.below = np.array([held[0] - 1 for held in clouds])
        self.interfaces = np.concatenate([held - 1 for held in clouds])
        self.start_water = self._water_below(var, atm)
        self.start_column = layer_heights(atm) @ var.y @ atoms
        self.column = self._step_column = self.start_column
        self.error, self.drift = np.zeros(2), np.zeros(2)
        self._step_error, self._step_drift = np.zeros(2), np.zeros(2)
        self._leak = np.zeros(2)  # sum of the errors of the stages of a step [cm-2 s-1]
        self._free_error = np.zeros(2)  # [cm-2]
        self.short = False

    def _water_below(self, var, atm) -> float:
        """Mean mixing ratio of H2O below the lowest held cloud, weighted with the gas."""
        low = slice(0, self.below[0] + 1)
        gas = layer_heights(atm)[low] @ var.y[low][:, atm.gas_indx].sum(axis=1)
        return layer_heights(atm)[low] @ var.y[low, self.water] / gas

    def _empty(self, sol, atm):
        """Water [cm-3] below which the layer under each cloud is empty to round-off."""
        heights, gas = layer_heights(atm), sol[:, atm.gas_indx].sum(axis=1)
        above = np.array([heights[held] @ gas[held] for held in self.clouds])  # [cm-2]
        return ROUND_OFF * above / heights[self.below]

    def _dry_mixing(self, y, atm):
        """
        What rule 2 adds to the mixing coefficients of `op.ODESolver.diffdf`.

        Returns
        -------
        tuple
            `(lower, upper)`, each of shape (number of interfaces, ni) [cm s-1]: the added
            upward flux through interface k is lower * y[k] - upper * y[k + 1] [cm-2 s-1].
        """
        k = self.interfaces
        gas = y[:, atm.gas_indx].sum(axis=1)
        dry = gas - y[:, self.water]
        speed = np.repeat((atm.Kzz[k] / atm.dzi[k])[:, None], y.shape[1], axis=1)
        if self.use_moldiff:
            speed = speed + atm.Dzz[k] / atm.dzi[k, None]
        speed[:, self.water] = 0.0
        lower, upper = (
            0.5 * ((dry[k] + dry[k + 1]) / dry[j] - (gas[k] + gas[k + 1]) / gas[j])[:, None]
            for j in (k, k + 1)
        )
        return speed * lower, speed * upper

    def _give_back(self, water, heights):
        """
        Rule 1: move the change of the held layers to the layer below the cloud, in place.

        `water` holds one row per layer: the change of the water density, or its derivatives.
        """
        for held in self.clouds:
            low = held[0] - 1
            water[low] += heights[held] @ water[held] / heights[low]
            water[held] = 0.0

    def tendency(self, y, atm, df):
        """
        Apply both rules to the change of the densities by chemistry and transport.

        Parameters
        ----------
        y : np.ndarray
            Number densities, shape (nz, ni) [cm-3].
        atm : store.AtmData
            Atmospheric structure.
        df : np.ndarray
            Chemistry plus transport without held water, shape (nz ni,) [cm-3 s-1].

        Returns
        -------
        np.ndarray
            The change with held water, shape (nz ni,) [cm-3 s-1].
        """
        free, heights = df.reshape(y.shape), layer_heights(atm)
        dn = free.copy()
        k = self.interfaces
        lower, upper = self._dry_mixing(y, atm)
        flux = lower * y[k] - upper * y[k + 1]
        dn[k] -= flux / heights[k, None]
        dn[k + 1] += flux / heights[k + 1, None]
        self._give_back(dn[:, self.water], heights)
        self._leak += np.abs(heights @ (dn - free) @ self.atoms)
        return dn.ravel()

    def matrix(self, y, atm, lhs, c0):
        """
        Apply both rules to the matrix c0 I - J of the solver, in place.

        The layer below a cloud depends on every held layer. The part of its row that lies
        outside the band of the matrix goes to `far`, which `bordered` uses. As in the matrix
        of the solver, the total and the dry density of the mixing law count as constant.

        Parameters
        ----------
        y : np.ndarray
            Number densities, shape (nz, ni) [cm-3].
        atm : store.AtmData
            Atmospheric structure.
        lhs : np.ndarray
            Matrix without held water, shape (nz ni, nz ni) [s-1].
        c0 : float
            Diagonal 1 / (r h) of the Rosenbrock step [s-1].
        """
        nz, ni = y.shape
        heights, k = layer_heights(atm), self.interfaces[:, None]
        lower, upper = self._dry_mixing(y, atm)
        low, high = k * ni + np.arange(ni), (k + 1) * ni + np.arange(ni)
        lhs[low, low] += lower / heights[k]
        lhs[low, high] -= upper / heights[k]
        lhs[high, low] -= lower / heights[k + 1]
        lhs[high, high] += upper / heights[k + 1]

        rows = np.arange(nz) * ni + self.water
        held = np.concatenate(self.clouds)
        water = -lhs[rows]
        water[np.arange(nz), rows] += c0
        self._give_back(water, heights)
        water[:, rows[held]] = 0.0  # held water does not change
        water *= -1.0
        water[np.arange(nz), rows] += c0
        pay = rows[self.below]
        self.far = water[self.below]
        self.far[np.abs(np.arange(nz * ni) - pay[:, None]) <= ni] = 0.0
        water[self.below] -= self.far
        changed = np.concatenate([self.below, held])
        lhs[rows[changed]] = water[changed]
        self.pay = pay

    def bordered(self, solve):
        """
        Solver of the full matrix from the solver of its band (Woodbury formula).

        Parameters
        ----------
        solve : callable
            Solves the band part of the matrix for one or more right-hand sides.

        Returns
        -------
        callable
            Solves the matrix for one right-hand side, shape (nz ni,).
        """
        unit = np.zeros((self.far.shape[1], self.pay.size))
        unit[self.pay, np.arange(self.pay.size)] = 1.0
        columns = solve(unit)
        small = np.eye(self.pay.size) + self.far @ columns

        def solve_all(b):
            x = solve(b)
            return x - columns @ np.linalg.solve(small, self.far @ x)

        return solve_all

    def _pay(self, sol, atm):
        """
        Set the held water of `sol` to x / (1 - x) times the dry gas, in place [cm-3].

        Return what the layer below each cloud has left after it paid the difference [cm-3].
        """
        heights = layer_heights(atm)
        dry = sol[:, atm.gas_indx].sum(axis=1) - sol[:, self.water]
        for held, ratio in zip(self.clouds, self.ratio):
            low, target = held[0] - 1, ratio / (1.0 - ratio) * dry[held]
            excess = heights[held] @ (sol[held, self.water] - target)
            sol[low, self.water] += excess / heights[low]
            sol[held, self.water] = target
        return sol[self.below, self.water]

    def restore(self, sol, y, atm, gain, dt):
        """
        End a step: set the held layers to their mixing ratios and book the budget.

        Chemistry and transport change the dry gas of a held layer, so the water x / (1 - x)
        n_dry that keeps the ratio x changes too. The layer below the cloud pays the difference.
        Where this layer has no water, the round-off of the payment is set to 0.

        Parameters
        ----------
        sol : np.ndarray
            Number densities at the end of the step, shape (nz, ni) [cm-3]; changed in place.
        y : np.ndarray
            Number densities at the start of the step, shape (nz, ni) [cm-3].
        atm : store.AtmData
            Reads `dzi` [cm] and `gas_indx`.
        gain : np.ndarray
            Molecules of each species that the boundary fluxes brought, shape (ni,) [cm-2].
        dt : float
            Time step [s]. Each of its 2 stages counts for dt / 2.
        """
        heights, free = layer_heights(atm), sol[:, self.water].copy()
        left = self._pay(sol, atm)
        empty = self._empty(sol, atm)
        cleared = (np.abs(left) <= empty) & (
            (left < 0.0) | (y[self.below, self.water] <= empty)
        )
        sol[self.below[cleared], self.water] = 0.0
        moved = heights @ (sol[:, self.water] - free) * self.atoms[self.water]
        self._step_error = 0.5 * dt * self._leak + np.abs(moved)
        self._leak = np.zeros(2)
        self._step_drift = (heights @ (sol - y) - gain) @ self.atoms
        self._step_column = heights @ sol @ self.atoms
        self._free_error = FREE_ERROR * (heights[self.below] @ empty) * self.atoms[self.water]

    def check_payment(self, sol, y, yk2, first, atm, delta, rtol):
        """
        Set `short` when the layer below a cloud lacks water that a step takes from it.

        The layer pays for the held water that chemistry and transport remove, which is in `first`
        by rule 1, and for the new dry gas in the held layers, which `_pay` adds.

        Parameters
        ----------
        sol : np.ndarray
            Number densities after `restore`, shape (nz, ni) [cm-3].
        y : np.ndarray
            Number densities at the start of the step, shape (nz, ni) [cm-3].
        yk2 : np.ndarray
            First-order estimate of the end of the step, shape (nz, ni) [cm-3].
        first : np.ndarray
            Time step times the `tendency` at the start of the step, shape (nz, ni) [cm-3].
        atm : store.AtmData
            Reads `dzi` [cm] and `gas_indx`.
        delta : float
            Truncation error of the step relative to `sol`. It leaves out negative densities, so
            the water below a cloud has a test of its own.
        rtol : float
            Tolerance of both errors. The water below a cloud can also differ by what counts as
            no water, because a run that clears it brings errors of this size.

        Raises
        ------
        RuntimeError
            If a layer that is empty at the start of an accurate step has to pay from there on
            more than flows into it. Each shorter step takes less, until the payment counts as
            no water, so the run would hardly move.
        """
        empty = self._empty(sol, atm)
        start, end = y[self.below, self.water], sol[self.below, self.water]
        short = end < -empty
        self.short = bool(np.any(short))
        if self.short and delta <= rtol:
            coarse, at_start_rate = self._pay(yk2.copy(), atm), self._pay(y + first, atm)
            accurate = np.abs(end - coarse) <= rtol * np.abs(end) + empty
            if np.any(short & accurate & (start <= empty) & (at_start_rate < -empty)):
                raise RuntimeError(NO_WATER)

    def accept(self, ymix):
        """
        Check a step from which the run goes on, and add its budget.

        Parameters
        ----------
        ymix : np.ndarray
            Mixing ratios at the end of the step, shape (nz, ni).

        Raises
        ------
        RuntimeError
            If the errors of the rules for H or O add up to more than `MAX_ERROR` of the largest
            column so far and to more than `FREE_ERROR` times the water that counts as none; or
            if a layer below a cloud has more water than `MAX_WATER`.
        """
        self.column = np.maximum(self.column, self._step_column)
        self.error += self._step_error
        self.drift += np.abs(self._step_drift)
        if not np.all(self.error <= np.maximum(MAX_ERROR * self.column, self._free_error)):
            free = self._free_error
            raise RuntimeError(
                f'The rules of held water {self._change(self.error)} (limit {MAX_ERROR:.0e} of '
                f'these, but at least {free[0]:.1e} and {free[1]:.1e} cm-2)'
            )
        if np.any(ymix[self.below, self.water] > MAX_WATER):
            raise RuntimeError(
                f'The layer below a held cloud has more than {MAX_WATER:.0%} of water: in steam '
                'the flow of vapour and rain, not mixing, sets the gas'
            )

    def _change(self, change) -> str:
        """Text on a change of the H and O columns [cm-2]."""
        return (
            f'changed the columns of H and O by {change[0]:.1e} and {change[1]:.1e} cm-2, of '
            f'at most {self.column[0]:.1e} and {self.column[1]:.1e} cm-2 so far'
        )

    def report(self, var, atm):
        """
        Log the water below the lowest held cloud, and warn when it changed by more than 10 %.

        It also warns when `drift` is above `WARN_DRIFT` of the largest column so far.

        Parameters
        ----------
        var : store.Variables
            Final state; reads `y` [cm-3].
        atm : store.AtmData
            Reads `dzi` [cm] and `gas_indx`.
        """
        start, end = self.start_water, self._water_below(var, atm)
        large = abs(end - start) > WARN_CHANGE * start
        log.log(
            logging.WARNING if large else logging.INFO,
            f'Water held in {sum(map(len, self.clouds))} layers; the mean mixing ratio of water '
            f'below the lowest held cloud went from {start:.3e} to {end:.3e}',
        )
        if np.any(self.drift > WARN_DRIFT * self.column):
            log.warning(f'The solver steps {self._change(self.drift)}')
