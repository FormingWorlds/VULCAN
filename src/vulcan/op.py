"""
-------
Numerical core of VULCAN: rate coefficients, time integration, solver and output.

Copyright (C) 2016 Shang-Min Tsai (Shami)

- `ReadRate` reads the chemical network and computes the rate coefficients on the T-P
profile, and builds the wavelength grid and cross sections for photochemistry.
- `Integration` advances the model step by step until steady state or a limit.
- `ODESolver` holds the transport terms, the Jacobians, the radiative transfer and the
photolysis rates; `Ros2` adds the second-order Rosenbrock step.
- `Output` prints progress and writes the results.

Units are cgs: number densities in cm-3, time in s, heights in cm, wavelengths in nm.
Index 0 of the vertical axis is the bottom layer.

Imports
---
- [`vulcan.config`](config.md): `Config` class for handling configuration settings.
- [`vulcan.paths`](paths.md): Paths to various files and directories used in VULCAN.
- [`vulcan.build_atm`](build_atm.md): `compo` and `compo_row`, the elemental composition
table of all species.
- [`vulcan.phy_const`](phy_const.md): Physical constants used in VULCAN.
- `vulcan.chem_funs`: the generated chemistry functions (`chemdf`, the Jacobians, `Gibbs`)
and the network sizes `ni` and `nr`.
"""

from __future__ import annotations

import logging
import os
import shutil
import time

import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy import interpolate

from vulcan import plot
from vulcan.build_atm import compo, compo_row, saturation_mixing_ratio
from vulcan.climate import max_relative_change, regrid_kzz, regrid_temperature
from vulcan.config import Config
from vulcan.linear_solve import LinearSolve
from vulcan.paths import CROSS_DIR
from vulcan.phy_const import (  # hc is used to convert to the actinic flux
    Navo,
    ag0,
    hc,
    kb,
    spacer,
)

from .chem_funs import (  # number of species and reactions in the network
    Gibbs,
    chemdf,
    ni,
    nr,
    re_wM_dict,
)
from .chem_funs import neg_symjac as neg_achemjac
from .chem_funs import spec_list as species
from .chem_funs import symjac as achemjac

log = logging.getLogger('fwl.' + __name__)


def safe_rm(fpath: str) -> bool:
    """
    Remove a file, or a folder with its contents.

    A folder is not removed if it contains a `.git` folder or is the working directory.

    Parameters
    ----------
    fpath : str
        Path to the file or folder.

    Returns
    -------
    bool or None
        True if something was removed, False otherwise; None for an empty path.
    """

    if fpath == '':
        log.warning('Could not remove file at empty path')
        return

    fpath = os.path.abspath(fpath)
    if os.path.exists(fpath):
        if os.path.isfile(fpath):
            os.remove(fpath)
            return True

        elif os.path.isdir(fpath):
            subfolders = [f.path.split('/')[-1] for f in os.scandir(fpath) if f.is_dir()]
            if '.git' in subfolders:
                log.warning(f"Not emptying '{fpath}' as it contains a Git repository")

            elif os.path.samefile(fpath, os.getcwd()):
                log.warning(f"Not emptying '{fpath}' as it is the current working directory")

            else:
                shutil.rmtree(fpath)
                return True

        else:
            log.warning("Cannot remove unhandled path '%s'" % fpath)

    return False


class ReadRate(object):
    """
    Read the chemical network and compute the rate coefficients on the T-P profile.

    Each reaction in the network file gets an odd internal number and its reverse the next
    even number. The methods are called in this order by `vulcan.run_vulcan`:
    `read_rate`, optionally `lim_lowT_rates`, `rev_rate`, `remove_rate`, and with
    photochemistry `make_bins_read_cross` and `remove_rate` again after the first photolysis
    rates.
    """

    def __init__(self, vulcan_cfg: Config):
        """
        Parameters
        ----------
        vulcan_cfg : Config
            Run configuration.
        """

        self.cfg = vulcan_cfg
        self.i = 1
        # flag of trimolecular reaction
        self.re_tri, self.re_tri_k0 = False, False
        self.list_tri = []

    def read_rate(self, var, atm):
        """
        Read the network file `Config.network` and compute the forward rate coefficients.

        The sections are recognised by their header lines. Two-body and radiative reactions use
        the Arrhenius form k = a T^n exp(-E/T). After `# 3-body`, reactions with high-pressure
        parameters use k = k_0 / (1 + k_0 M / k_inf); those after `# 3-body reactions without
        high-pressure rates` use k_0 alone. Reactions after `# special` have hard-coded forms
        (currently OH + CH3 + M -> CH3OH + M). Condensation, photodissociation and
        photoionisation rates are set to zero here and computed later by
        `Integration.conden`, `ODESolver.compute_J` and `ODESolver.compute_Jion`.

        Parameters
        ----------
        var : store.Variables
            Updates the rate coefficients `k` and `k_fun`, the reaction lists, the photolysis
            and ionisation indices, and the first reaction number of each section.
        atm : store.AtmData
            Reads `Tco` [K] and `M` [cm-3].

        Returns
        -------
        store.Variables
            `var`.
        """

        nz = self.cfg.nz

        (
            Rf,
            Rindx,
            a,
            n,
            E,
            a_inf,
            n_inf,
            E_inf,
            k,
            k_fun,
            k_inf,
            kinf_fun,
            k_fun_new,
            pho_rate_index,
        ) = (
            var.Rf,
            var.Rindx,
            var.a,
            var.n,
            var.E,
            var.a_inf,
            var.n_inf,
            var.E_inf,
            var.k,
            var.k_fun,
            var.k_inf,
            var.kinf_fun,
            var.k_fun_new,
            var.pho_rate_index,
        )
        ion_rate_index = var.ion_rate_index

        i = self.i
        re_tri, re_tri_k0 = self.re_tri, self.re_tri_k0
        list_tri = self.list_tri

        Tco = atm.Tco
        M = atm.M.copy()

        special_re = False
        conden_re = False
        recomb_re = False
        photo_re = False
        ion_re = False
        # end_re = False
        # br_read  = False
        # ion_br_read = False

        photo_sp = []
        ion_sp = []

        with open(self.cfg.network) as f:
            all_lines = f.readlines()
            for line_indx, line in enumerate(all_lines):
                # switch to 3-body and dissociation reations
                if line.startswith('# 3-body'):
                    re_tri = True

                if line.startswith('# 3-body reactions without high-pressure rates'):
                    re_tri_k0 = True

                elif line.startswith('# special'):
                    re_tri = False
                    re_tri_k0 = False
                    special_re = True  # switch to reactions with special forms (hard coded)

                elif line.startswith('# condensation'):
                    re_tri = False
                    re_tri_k0 = False
                    special_re = False
                    conden_re = True
                    var.conden_indx = i

                elif line.startswith('# radiative'):
                    re_tri = False
                    re_tri_k0 = False
                    special_re = False
                    conden_re = False
                    recomb_re = True
                    var.recomb_indx = i

                elif line.startswith('# photo'):
                    re_tri = False
                    re_tri_k0 = False
                    special_re = False  # turn off reading in the special form
                    conden_re = False
                    recomb_re = False
                    photo_re = True
                    var.photo_indx = i

                elif line.startswith('# ionisation'):
                    re_tri = False
                    re_tri_k0 = False
                    special_re = False  # turn off reading in the special form
                    conden_re = False
                    recomb_re = False
                    photo_re = False
                    ion_re = True
                    var.ion_indx = i

                elif line.startswith('# reverse stops'):
                    var.special_re = False
                    var.stop_rev_indx = i

                # skip common lines and blank lines
                # ========================================================================================
                if (
                    not line.startswith('#')
                    and line.strip()
                    and not special_re
                    and not conden_re
                    and not photo_re
                    and not ion_re
                ):  # if not starts
                    Rf[i] = line.partition('[')[-1].rpartition(']')[0].strip()
                    li = line.partition(']')[-1].strip()
                    columns = li.split()
                    Rindx[i] = int(line.partition('[')[0].strip())
                    a[i] = float(columns[0])
                    n[i] = float(columns[1])
                    E[i] = float(columns[2])

                    # switching to trimolecular reactions (len(columns) > 3 for those with high-P limit rates)
                    if re_tri and not re_tri_k0:
                        a_inf[i] = float(columns[3])
                        n_inf[i] = float(columns[4])
                        E_inf[i] = float(columns[5])
                        list_tri.append(i)

                    if columns[-1].strip() == 'He':
                        re_He = i
                    elif columns[-1].strip() == 'ex1':
                        re_CH3OH = i

                    # Note: make the defaut i=i
                    k_fun[i] = lambda temp, mm, i=i: a[i] * temp ** n[i] * np.exp(-E[i] / temp)

                    if not re_tri:
                        k[i] = k_fun[i](Tco, M)

                    # for 3-body reactions, also calculating k_inf
                    elif re_tri and len(columns) >= 6:
                        kinf_fun[i] = lambda temp, i=i: (
                            a_inf[i] * temp ** n_inf[i] * np.exp(-E_inf[i] / temp)
                        )
                        k_fun_new[i] = lambda temp, mm, i=i: (
                            (a[i] * temp ** n[i] * np.exp(-E[i] / temp))
                            / (
                                1
                                + (a[i] * temp ** n[i] * np.exp(-E[i] / temp))
                                * mm
                                / (a_inf[i] * temp ** n_inf[i] * np.exp(-E_inf[i] / temp))
                            )
                        )

                        # k[i] = k_fun_new[i](Tco, M)
                        k_inf = a_inf[i] * Tco ** n_inf[i] * np.exp(-E_inf[i] / Tco)
                        k[i] = k_fun[i](Tco, M)
                        k[i] = k[i] / (1 + k[i] * M / k_inf)

                    else:  # for 3-body reactions without high-pressure rates
                        k[i] = k_fun[i](Tco, M)

                    i += 2
                    # end if not
                # ========================================================================================
                elif special_re and line.strip() and not line.startswith('#'):
                    Rindx[i] = int(line.partition('[')[0].strip())
                    Rf[i] = line.partition('[')[-1].rpartition(']')[0].strip()

                    if Rf[i] == 'OH + CH3 + M -> CH3OH + M':
                        log.debug('Using special form for the reaction: ' + Rf[i])

                        k[i] = 1.932e3 * Tco**-9.88 * np.exp(
                            -7544.0 / Tco
                        ) + 5.109e-11 * Tco**-6.25 * np.exp(-1433.0 / Tco)
                        k_inf = 1.031e-10 * Tco**-0.018 * np.exp(16.74 / Tco)
                        # the pressure dependence from Jasper 2017
                        Fc = (
                            0.1855 * np.exp(-Tco / 155.8)
                            + 0.8145 * np.exp(-Tco / 1675.0)
                            + np.exp(-4531.0 / Tco)
                        )
                        nn = 0.75 - 1.27 * np.log(Fc)
                        ff = np.exp(
                            np.log(Fc) / (1.0 + (np.log(k[i] * M / k_inf) / nn**2) ** 2)
                        )

                        k[i] = k[i] / (1 + k[i] * M / k_inf) * ff

                        k_fun[i] = lambda temp, mm, i=i: (
                            1.932e3 * temp**-9.88 * np.exp(-7544.0 / temp)
                            + 5.109e-11 * temp**-6.25 * np.exp(-1433.0 / temp)
                        )
                        kinf_fun[i] = lambda temp, mm, i=i: (
                            1.031e-10 * temp**-0.018 * np.exp(16.74 / temp)
                        )
                        k_fun_new[i] = lambda temp, mm, i=i: (
                            (
                                1.932e3 * temp**-9.88 * np.exp(-7544.0 / temp)
                                + 5.109e-11 * temp**-6.25 * np.exp(-1433.0 / temp)
                            )
                            / (
                                1
                                + (
                                    1.932e3 * temp**-9.88 * np.exp(-7544.0 / temp)
                                    + 5.109e-11 * temp**-6.25 * np.exp(-1433.0 / temp)
                                )
                                * mm
                                / (1.031e-10 * temp**-0.018 * np.exp(16.74 / temp))
                            )
                        )

                    i += 2

                # Testing condensation
                elif conden_re and line.strip() and not line.startswith('#'):
                    Rindx[i] = int(line.partition('[')[0].strip())
                    Rf[i] = line.partition('[')[-1].rpartition(']')[0].strip()

                    var.conden_re_list.append(i)
                    k[i] = np.zeros(nz)
                    k[i + 1] = np.zeros(nz)

                    i += 2

                # setting photo dissociation reactions to zeros
                elif photo_re and line.strip() and not line.startswith('#'):
                    k[i] = np.zeros(nz)
                    Rf[i] = line.partition('[')[-1].rpartition(']')[0].strip()

                    # adding the photo species
                    photo_sp.append(Rf[i].split()[0])

                    li = line.partition(']')[-1].strip()
                    columns = li.split()
                    Rindx[i] = int(line.partition('[')[0].strip())
                    # columns[0]: the species being dissocited; branch index: columns[1]
                    pho_rate_index[(columns[0], int(columns[1]))] = i

                    # store the number of branches
                    var.n_branch[columns[0]] = int(columns[1])

                    i += 2

                # setting photo ionization reactions to zeros
                elif (
                    ion_re and line.strip() and not line.startswith('#')
                ):  # and end_re == False
                    k[i] = np.zeros(nz)
                    Rf[i] = line.partition('[')[-1].rpartition(']')[0].strip()

                    # chekcing if it already existed in the photo species
                    ion_sp.append(Rf[i].split()[0])

                    li = line.partition(']')[-1].strip()
                    columns = li.split()
                    Rindx[i] = int(line.partition('[')[0].strip())
                    # columns[0]: the species being dissocited; branch index: columns[1]
                    ion_rate_index[(columns[0], int(columns[1]))] = i

                    # store the number of branches
                    var.ion_branch[columns[0]] = int(columns[1])

                    i += 2

        k_fun.update(k_fun_new)

        # store k into data_var
        # remeber k_fun has not removed reactions from remove_list
        var.k = k
        var.k_fun = k_fun
        var.kinf_fun = kinf_fun

        # network order, each species once
        var.photo_sp = list(dict.fromkeys(photo_sp))
        if self.cfg.use_ion:
            var.ion_sp = list(dict.fromkeys(ion_sp))

        return var

    def rev_rate(self, var, atm):
        """
        Compute the reverse rate coefficients from the equilibrium constants.

        For every reaction before the `# reverse stops` header, k_rev = k_fwd / K_eq with K_eq
        from the Gibbs free energies (`chem_funs.Gibbs`); `k_fun` gets the same relation. The
        reverse coefficients of the later reactions, and of reverse reactions listed in
        `Config.remove_list`, are zero.

        Parameters
        ----------
        var : store.Variables
            Reads and updates `k` and `k_fun`.
        atm : store.AtmData
            Reads `Tco` [K].

        Returns
        -------
        store.Variables
            `var`.
        """

        nz = self.cfg.nz

        rev_list = range(2, var.stop_rev_indx, 2)
        # setting the rest reversal zeros
        for i in range(var.stop_rev_indx + 1, nr + 1, 2):
            var.k[i] = np.zeros(nz)

        Tco = atm.Tco

        # reversing rates and storing into data_var
        log.debug('Reverse rates from R1 to R' + str(var.stop_rev_indx - 2))
        log.debug('Rates greater than 1e-6:')
        for i in rev_list:
            if i in self.cfg.remove_list:
                var.k[i] = np.repeat(0.0, nz)
            else:
                var.k_fun[i] = lambda temp, mm, i=i: (
                    var.k_fun[i - 1](temp, mm) / Gibbs(i - 1, temp)
                )
                var.k[i] = var.k[i - 1] / Gibbs(i - 1, Tco)

            if np.any(var.k[i] > 1.0e-6):
                log.debug('R' + str(i) + ' ' + var.Rf[i - 1] + ' :  ' + str(np.amax(var.k[i])))
            if np.any(var.k[i - 1] > 1.0e-6):
                log.debug(
                    'R' + str(i - 1) + ' ' + var.Rf[i - 1] + ' :  ' + str(np.amax(var.k[i - 1]))
                )

        return var

    def remove_rate(self, var):
        """
        Set the rate coefficients of the reactions in `Config.remove_list` to zero.

        Parameters
        ----------
        var : store.Variables
            `k` and `k_fun` are updated in place.

        Returns
        -------
        store.Variables
            `var`.
        """

        nz = self.cfg.nz

        for i in self.cfg.remove_list:
            var.k[i] = np.repeat(0.0, nz)
            var.k_fun[i] = lambda temp, mm, i=i: np.repeat(0.0, nz)

        return var

    def lim_lowT_rates(self, var, atm):
        """
        Replace three hydrocarbon rate coefficients with their low-temperature limits.

        Used with `Config.use_lowT_limit_rates`. The limits, from Moses et al. (2005) as noted
        in the code, apply to H + CH3 + M -> CH4 + M (T <= 277.5 K), H + C2H4 + M -> C2H5 + M
        (T <= 300 K) and H + C2H5 + M -> C2H6 + M (T <= 200 K).

        Parameters
        ----------
        var : store.Variables
            `k` is updated in place [cm6 s-1 for these reactions].
        atm : store.AtmData
            Reads `Tco` [K] and `M` [cm-3].

        Returns
        -------
        store.Variables
            `var`.
        """
        for i in range(1, nr, 2):
            if var.Rf[i] == 'H + CH3 + M -> CH4 + M':
                T_mask = atm.Tco <= 277.5
                k0 = 6e-29
                kinf = 2.06e-10 * atm.Tco**-0.4  # from Moses+2005
                lowT_lim = k0 / (1.0 + k0 * atm.M / kinf)
                log.debug('using the low temperature limit for CH3 + H + M -> CH4 + M')
                log.debug('capping ')
                log.debug(var.k[i][T_mask])
                log.debug('at ')
                log.debug(lowT_lim[T_mask])
                var.k[i][T_mask] = lowT_lim[T_mask]

            elif var.Rf[i] == 'H + C2H4 + M -> C2H5 + M':
                T_mask = atm.Tco <= 300
                log.debug('using the low temperature limit for H + C2H4 + M -> C2H5 + M')
                log.debug('capping ')
                log.debug(var.k[i][T_mask])
                log.debug('at ')
                log.debug(3.7e-30)
                var.k[i][T_mask] = 3.7e-30  # from Moses+2005

            elif var.Rf[i] == 'H + C2H5 + M -> C2H6 + M':
                T_mask = atm.Tco <= 200
                log.debug('using the low temperature limit for H + C2H5 + M -> C2H6 + M')
                log.debug('capping ')
                log.debug(var.k[i][T_mask])
                log.debug('at ')
                log.debug(2.49e-27)
                var.k[i][T_mask] = 2.49e-27  # from Moses+2005

        return var

    def make_bins_read_cross(self, var, atm):
        """
        Build the wavelength grid and put the cross sections on it.

        The grid covers the wavelengths absorbed by the photolysed species, within
        `var.def_bin_min` to `var.def_bin_max` and up to the longest dissociation threshold.
        The spacing is `Config.dbin1` below `Config.dbin_12trans` and `Config.dbin2` above
        it, if `dbin_12trans` lies inside the grid; otherwise `dbin1` throughout. Cross
        sections are interpolated linearly, with zero outside the data. For the species in
        `Config.T_cross_sp`, they are also interpolated in temperature in each layer.

        Parameters
        ----------
        var : store.Variables
            Reads the photolysed species and their branches; sets the grid `bins` [nm], the
            cross sections `cross*` [cm2] and the empty flux arrays.
        atm : store.AtmData
            Reads `Tco` [K].

        Raises
        ------
        RuntimeError
            If a cross-section or branching-ratio file is missing, or a species is not in
            `thresholds.txt`.
        IOError
            If a cross-section file starts or ends with a zero.
        """
        photo_sp, ion_sp = var.photo_sp, var.ion_sp
        absp_sp = photo_sp + ion_sp
        sp0 = photo_sp[0]
        nz = self.cfg.nz

        cross_raw, scat_raw = {}, {}
        ratio_raw, ion_ratio_raw = {}, {}
        cross_T_raw = {}

        # In the end, we do not need photons beyond the longest-wavelength threshold from all species (different from absorption)
        sp_label = np.genfromtxt(
            CROSS_DIR + 'thresholds.txt', dtype=str, usecols=0
        )  # taking the first column as labels
        lmd_data = np.genfromtxt(CROSS_DIR + 'thresholds.txt', skip_header=1)[
            :, 1
        ]  # discarding the fist column

        # for setting up the wavelength coverage
        threshold = {
            label: row for label, row in zip(sp_label, lmd_data) if label in species
        }  # only include the species in the current network
        var.threshold = threshold

        # reading in cross sections into dictionaries
        for n, sp in enumerate(absp_sp):
            if self.cfg.use_ion:
                try:
                    cross_raw[sp] = np.genfromtxt(
                        CROSS_DIR + sp + '/' + sp + '_cross.csv',
                        dtype=float,
                        delimiter=',',
                        skip_header=1,
                        names=['lambda', 'cross', 'disso', 'ion'],
                    )
                except FileNotFoundError:
                    raise RuntimeError('Missing the cross section from ' + sp)
                if sp in ion_sp:
                    try:
                        ion_ratio_raw[sp] = np.genfromtxt(
                            CROSS_DIR + sp + '/' + sp + '_ion_branch.csv',
                            dtype=float,
                            delimiter=',',
                            skip_header=1,
                            names=True,
                        )
                    except FileNotFoundError:
                        raise RuntimeError('Missing the ion branching ratio from ' + sp)
            else:
                try:
                    cross_raw[sp] = np.genfromtxt(
                        CROSS_DIR + sp + '/' + sp + '_cross.csv',
                        dtype=float,
                        delimiter=',',
                        skip_header=1,
                        names=['lambda', 'cross', 'disso'],
                    )
                except FileNotFoundError:
                    raise RuntimeError('Missing the cross section from ' + sp)

            # reading in the branching ratios
            # for i in range(1,var.n_branch[sp]+1): # branch index should start from 1
            if sp in photo_sp:  # excluding ion_sp
                try:
                    ratio_raw[sp] = np.genfromtxt(
                        CROSS_DIR + sp + '/' + sp + '_branch.csv',
                        dtype=float,
                        delimiter=',',
                        skip_header=1,
                        names=True,
                    )
                except FileNotFoundError:
                    raise RuntimeError('Missing the branching ratio from ' + sp)

            # reading in temperature dependent cross sections
            if sp in self.cfg.T_cross_sp:
                T_list = []
                for temp_file in os.listdir('thermo/photo_cross/' + sp + '/'):
                    if temp_file.startswith(sp) and temp_file.endswith('K.csv'):
                        temp = temp_file
                        temp = temp.replace(sp, '')
                        temp = temp.replace('_cross_', '')
                        temp = temp.replace('K.csv', '')
                        T_list.append(int(temp))
                        var.cross_T_sp_list[sp] = T_list
                for tt in T_list:
                    if self.cfg.use_ion:  # usually the T-dependent cross sections are only measured in the photodissociation-relavent wavelengths so cross_tot = cross_diss
                        cross_T_raw[(sp, tt)] = np.genfromtxt(
                            CROSS_DIR + sp + '/' + sp + '_cross_' + str(tt) + 'K.csv',
                            dtype=float,
                            delimiter=',',
                            skip_header=1,
                            names=['lambda', 'cross', 'disso', 'ion'],
                        )
                    else:
                        cross_T_raw[(sp, tt)] = np.genfromtxt(
                            CROSS_DIR + sp + '/' + sp + '_cross_' + str(tt) + 'K.csv',
                            dtype=float,
                            delimiter=',',
                            skip_header=1,
                            names=['lambda', 'cross', 'disso'],
                        )
                # room-T cross section
                cross_T_raw[(sp, 300)] = cross_raw[sp]
                var.cross_T_sp_list[sp].append(300)

            if cross_raw[sp]['cross'][0] == 0 or cross_raw[sp]['cross'][-1] == 0:
                raise IOError('Please remove the zeros in the cross file of ' + sp)

            if n == 0:  # the first species
                bin_min = cross_raw[sp]['lambda'][0]
                bin_max = cross_raw[sp]['lambda'][-1]
                # photolysis threshold
                try:
                    diss_max = threshold[sp]
                except (KeyError, IndexError):
                    raise RuntimeError(sp + ' not in threshol.txt')

            else:
                sp_min, sp_max = cross_raw[sp]['lambda'][0], cross_raw[sp]['lambda'][-1]
                if sp_min < bin_min:
                    bin_min = sp_min
                if sp_max > bin_max:
                    bin_max = sp_max
                try:
                    if threshold[sp] > diss_max:
                        diss_max = threshold[sp]
                except (KeyError, IndexError):
                    raise RuntimeError(sp + ' not in threshol.txt')

        # constraining the bin_min and bin_max by the default values defined in store.py
        bin_min = max(bin_min, var.def_bin_min)
        bin_max = min(bin_max, var.def_bin_max, diss_max)
        log.info(
            'Input stellar spectrum from '
            + '{:.1f}'.format(var.def_bin_min)
            + ' to '
            + '{:.1f}'.format(var.def_bin_max)
        )
        log.debug('Photodissociation threshold: ' + '{:.1f}'.format(diss_max))
        log.info(
            'Using wavelength bins from ' + '{:.1f}'.format(bin_min) + ' to ' + str(bin_max)
        )

        var.dbin1 = self.cfg.dbin1
        var.dbin2 = self.cfg.dbin2
        if self.cfg.dbin_12trans >= bin_min and self.cfg.dbin_12trans <= bin_max:
            bins = np.concatenate(
                (
                    np.arange(bin_min, self.cfg.dbin_12trans, var.dbin1),
                    np.arange(self.cfg.dbin_12trans, bin_max, var.dbin2),
                )
            )
        else:
            bins = np.arange(bin_min, bin_max, var.dbin1)
        var.bins = bins
        var.nbin = len(bins)

        # all variables that depend on the size of nbins
        # the direct beam (staggered)
        var.sflux = np.zeros((nz + 1, var.nbin))
        # the diffusive flux (staggered)
        var.dflux_u, var.dflux_d = np.zeros((nz + 1, var.nbin)), np.zeros((nz + 1, var.nbin))
        # the total actinic flux (non-staggered)
        var.aflux = np.zeros((nz, var.nbin))
        # the total actinic flux from the previous calculation
        prev_aflux = np.zeros((nz, var.nbin))

        # staggered
        var.tau = np.zeros((nz + 1, var.nbin))
        # the stellar flux at TOA
        var.sflux_top = np.zeros(var.nbin)

        # read_cross
        # creat a dict of cross section with key=sp and values=bins in data_var
        var.cross = dict(
            [(sp, np.zeros(var.nbin)) for sp in absp_sp]
        )  # including photo_sp and ion_sp

        # read cross of disscoiation
        var.cross_J = dict(
            [
                ((sp, i), np.zeros(var.nbin))
                for sp in photo_sp
                for i in range(1, var.n_branch[sp] + 1)
            ]
        )
        var.cross_scat = dict([(sp, np.zeros(var.nbin)) for sp in self.cfg.scat_sp])

        # for temperature-dependent cross sections
        var.cross_T = dict([(sp, np.zeros((nz, var.nbin))) for sp in self.cfg.T_cross_sp])
        var.cross_J_T = dict(
            [
                ((sp, i), np.zeros((nz, var.nbin)))
                for sp in self.cfg.T_cross_sp
                for i in range(1, var.n_branch[sp] + 1)
            ]
        )

        # read cross of ionisation
        if self.cfg.use_ion:
            var.cross_Jion = dict(
                [
                    ((sp, i), np.zeros(var.nbin))
                    for sp in ion_sp
                    for i in range(1, var.ion_branch[sp] + 1)
                ]
            )

        for sp in (
            photo_sp
        ):  # photodissociation only; photoionization takes a separate branch ratio file
            # for values outside the boundary => fill_value = 0
            inter_cross = interpolate.interp1d(
                cross_raw[sp]['lambda'],
                cross_raw[sp]['cross'],
                bounds_error=False,
                fill_value=0,
            )
            inter_cross_J = interpolate.interp1d(
                cross_raw[sp]['lambda'],
                cross_raw[sp]['disso'],
                bounds_error=False,
                fill_value=0,
            )
            inter_ratio = {}  # excluding ionization branches

            for i in range(
                1, var.n_branch[sp] + 1
            ):  # fill_value extends the first and last elements for branching ratios
                br_key = 'br_ratio_' + str(i)
                try:
                    inter_ratio[i] = interpolate.interp1d(
                        ratio_raw[sp]['lambda'],
                        ratio_raw[sp][br_key],
                        bounds_error=False,
                        fill_value=(ratio_raw[sp][br_key][0], ratio_raw[sp][br_key][-1]),
                    )
                except (ValueError, KeyError, IndexError):
                    log.error(
                        'The branches in the network file does not match the branchong ratio file for '
                        + str(sp)
                    )

            # using a loop instead of an array because it's easier to handle the branching ratios
            for n, ld in enumerate(bins):
                var.cross[sp][n] = inter_cross(ld)

                # using the branching ratio (from the files) to construct the individual cross section of each branch
                for i in range(1, var.n_branch[sp] + 1):
                    var.cross_J[(sp, i)][n] = inter_cross_J(ld) * inter_ratio[i](ld)

            # make var.cross_T[(sp,i)] and var.cross_J_T[(sp,i)] here in 2D array: nz * bins (same shape as tau)
            # T-dependent cross sections are usually only measured in the photodissociation-relavent wavelengths so cross_tot = cross_diss
            if sp in self.cfg.T_cross_sp:
                # T list of species sp that have T-depedent cross sections (inclduing 300 K for inter_cross)
                T_list = np.array(var.cross_T_sp_list[sp])
                max_T_sp = np.amax(T_list)
                min_T_sp = np.amin(T_list)

                for lev, Tz in enumerate(atm.Tco):  # looping z
                    Tz_between = False  # flag for Tz in between any two elements in T_list
                    # define the interpolating T range
                    if list(T_list[T_list <= Tz]) and list(T_list[T_list > Tz]):
                        Tlow = T_list[T_list <= Tz].max()  # closest T in T_list smaller than Tz
                        Thigh = T_list[T_list > Tz].min()  # closest T in T_list larger than Tz
                        Tz_between = True

                        # find the wavelength range that are included in both cross_T_raw[(sp,Tlow)] and cross_T_raw[(sp,Thigh)]
                        ld_min = max(
                            cross_T_raw[(sp, Tlow)]['lambda'][0],
                            cross_T_raw[(sp, Thigh)]['lambda'][0],
                        )
                        ld_max = min(
                            cross_T_raw[(sp, Tlow)]['lambda'][-1],
                            cross_T_raw[(sp, Thigh)]['lambda'][-1],
                        )
                        inter_cross_lowT = interpolate.interp1d(
                            cross_T_raw[(sp, Tlow)]['lambda'],
                            cross_T_raw[(sp, Tlow)]['cross'],
                            bounds_error=False,
                            fill_value=0,
                        )
                        inter_cross_highT = interpolate.interp1d(
                            cross_T_raw[(sp, Thigh)]['lambda'],
                            cross_T_raw[(sp, Thigh)]['cross'],
                            bounds_error=False,
                            fill_value=0,
                        )
                        inter_cross_J_lowT = interpolate.interp1d(
                            cross_T_raw[(sp, Tlow)]['lambda'],
                            cross_T_raw[(sp, Tlow)]['disso'],
                            bounds_error=False,
                            fill_value=0,
                        )
                        inter_cross_J_highT = interpolate.interp1d(
                            cross_T_raw[(sp, Thigh)]['lambda'],
                            cross_T_raw[(sp, Thigh)]['disso'],
                            bounds_error=False,
                            fill_value=0,
                        )

                        for n, ld in enumerate(bins):  # looping bins
                            # not within the T-cross wavelength range
                            if ld < ld_min or ld > ld_max:
                                var.cross_T[sp][lev, n] = var.cross[sp][n]
                                # don't forget the cross_J_T branches
                                for i in range(1, var.n_branch[sp] + 1):
                                    var.cross_J_T[(sp, i)][lev, n] = var.cross_J[(sp, i)][n]

                            else:
                                # update: inerpolation in log10 for cross sections and linearly between Tlow and Thigh
                                log_lowT = np.log10(inter_cross_lowT(ld))
                                log_highT = np.log10(inter_cross_highT(ld))
                                if np.isinf(log_lowT):
                                    log_lowT = -100.0  # replacing -inf with -100
                                if np.isinf(log_highT):
                                    log_highT = -100.0

                                inter_T = interpolate.interp1d(
                                    [Tlow, Thigh], [log_lowT, log_highT], axis=0
                                )  # at wavelength ld, interpolating between Tlow and Thigh in log10
                                if inter_T(Tz) == -100:
                                    var.cross_T[sp][lev, n] = 0.0
                                else:
                                    var.cross_T[sp][lev, n] = 10 ** (inter_T(Tz))

                                # update: inerpolation in log10 for cross sections and linearly between Tlow and Thigh
                                # using the branching ratio (from the files) to construct the individual cross section of each branch
                                for i in range(1, var.n_branch[sp] + 1):
                                    J_log_lowT = np.log10(inter_cross_J_lowT(ld))
                                    J_log_highT = np.log10(inter_cross_J_highT(ld))
                                    if np.isinf(J_log_lowT):
                                        J_log_lowT = -100.0  # replacing -inf with -100
                                    if np.isinf(J_log_highT):
                                        J_log_highT = -100.0

                                    inter_cross_J_T = interpolate.interp1d(
                                        [Tlow, Thigh], [J_log_lowT, J_log_highT], axis=0
                                    )

                                    if inter_cross_J_T(Tz) == -100:
                                        var.cross_J_T[(sp, i)][lev, n] = 0.0
                                    else:
                                        var.cross_J_T[(sp, i)][lev, n] = 10 ** (
                                            inter_cross_J_T(Tz)
                                        ) * inter_ratio[i](
                                            ld
                                        )  # same inter_ratio[i](ld) as the standard one above

                    elif not list(
                        T_list[T_list < Tz]
                    ):  # Tz equal or smaller than all T in T_list including 300K (empty list)
                        if min_T_sp == 300:
                            var.cross_T[sp][lev] = var.cross[
                                sp
                            ]  # using the cross section at room T
                            for i in range(1, var.n_branch[sp] + 1):
                                var.cross_J_T[(sp, i)][lev] = var.cross_J[(sp, i)]
                        else:  # min_T_sp != 300; T-cross lower than room temperature
                            # the wavelength range of cross_T_raw at T = min_T_sp
                            ld_min, ld_max = (
                                cross_T_raw[(sp, min_T_sp)]['lambda'][0],
                                cross_T_raw[(sp, min_T_sp)]['lambda'][-1],
                            )
                            inter_cross_lowT = interpolate.interp1d(
                                cross_T_raw[(sp, min_T_sp)]['lambda'],
                                cross_T_raw[(sp, min_T_sp)]['cross'],
                                bounds_error=False,
                                fill_value=0,
                            )
                            inter_cross_J_lowT = interpolate.interp1d(
                                cross_T_raw[(sp, min_T_sp)]['lambda'],
                                cross_T_raw[(sp, min_T_sp)]['disso'],
                                bounds_error=False,
                                fill_value=0,
                            )
                            for n, ld in enumerate(bins):  # looping bins
                                # not within the T-cross wavelength range
                                if ld < ld_min or ld > ld_max:
                                    var.cross_T[sp][lev, n] = var.cross[sp][n]
                                    # don't forget the cross_J_T branches
                                    for i in range(1, var.n_branch[sp] + 1):
                                        var.cross_J_T[(sp, i)][lev, n] = var.cross_J[(sp, i)][n]
                                else:
                                    var.cross_T[sp][lev, n] = inter_cross_lowT(ld)
                                    # using the branching ratio (from the files) to construct the individual cross section of each branch
                                    for i in range(1, var.n_branch[sp] + 1):
                                        var.cross_J_T[(sp, i)][lev, n] = inter_cross_J_lowT(
                                            ld
                                        ) * inter_ratio[i](
                                            ld
                                        )  # same inter_ratio[i](ld) as the standard one above

                    else:  # Tz equal or larger than all T in T_list (empty list)
                        # the wavelength range of cross_T_raw[(sp,Thigh)]

                        if max_T_sp == 300:
                            var.cross_T[sp][lev] = var.cross[
                                sp
                            ]  # using the cross section at room T
                            for i in range(1, var.n_branch[sp] + 1):
                                var.cross_J_T[(sp, i)][lev] = var.cross_J[(sp, i)]
                        else:  # the wavelength range of cross_T_raw at T = max_T_sp
                            ld_min, ld_max = (
                                cross_T_raw[(sp, max_T_sp)]['lambda'][0],
                                cross_T_raw[(sp, max_T_sp)]['lambda'][-1],
                            )
                            inter_cross_highT = interpolate.interp1d(
                                cross_T_raw[(sp, max_T_sp)]['lambda'],
                                cross_T_raw[(sp, max_T_sp)]['cross'],
                                bounds_error=False,
                                fill_value=0,
                            )
                            inter_cross_J_highT = interpolate.interp1d(
                                cross_T_raw[(sp, max_T_sp)]['lambda'],
                                cross_T_raw[(sp, max_T_sp)]['disso'],
                                bounds_error=False,
                                fill_value=0,
                            )
                            for n, ld in enumerate(bins):  # looping bins
                                # not within the T-cross wavelength range
                                if ld < ld_min or ld > ld_max:
                                    var.cross_T[sp][lev, n] = var.cross[sp][n]
                                    # don't forget the cross_J_T branches
                                    for i in range(1, var.n_branch[sp] + 1):
                                        var.cross_J_T[(sp, i)][lev, n] = var.cross_J[(sp, i)][n]
                                else:
                                    var.cross_T[sp][lev, n] = inter_cross_highT(ld)

                                    # using the branching ratio (from the files) to construct the individual cross section of each branch
                                    for i in range(1, var.n_branch[sp] + 1):
                                        var.cross_J_T[(sp, i)][lev, n] = inter_cross_J_highT(
                                            ld
                                        ) * inter_ratio[i](
                                            ld
                                        )  # same inter_ratio[i](ld) as the standard one above

        if self.cfg.use_ion:
            for sp in ion_sp:
                if sp not in photo_sp:
                    inter_cross = interpolate.interp1d(
                        cross_raw[sp]['lambda'],
                        cross_raw[sp]['cross'],
                        bounds_error=False,
                        fill_value=0,
                    )

                inter_cross_Jion = interpolate.interp1d(
                    cross_raw[sp]['lambda'],
                    cross_raw[sp]['ion'],
                    bounds_error=False,
                    fill_value=0,
                )
                ion_inter_ratio = {}  # For ionization branches

                for i in range(
                    1, var.ion_branch[sp] + 1
                ):  # fill_value extends the first and last elements for branching ratios
                    br_key = 'br_ratio_' + str(i)
                    try:
                        ion_inter_ratio[i] = interpolate.interp1d(
                            ion_ratio_raw[sp]['lambda'],
                            ion_ratio_raw[sp][br_key],
                            bounds_error=False,
                            fill_value=(
                                ion_ratio_raw[sp][br_key][0],
                                ion_ratio_raw[sp][br_key][-1],
                            ),
                        )
                    except (KeyError, IndexError, ValueError):
                        log.error(
                            'The ionic branches in the network file does not match the branchong ratio file for '
                            + str(sp)
                        )

                for n, ld in enumerate(bins):
                    # for species noe appeared in photodissociation but only in photoionization, like H
                    if sp not in photo_sp:
                        var.cross[sp][n] = inter_cross(ld)
                    for i in range(1, var.ion_branch[sp] + 1):
                        var.cross_Jion[(sp, i)][n] = inter_cross_Jion(ld) * ion_inter_ratio[i](
                            ld
                        )
        # end of if self.cfg.use_ion :

        # reading in cross sections of Rayleigh Scattering
        for sp in self.cfg.scat_sp:
            scat_raw[sp] = np.genfromtxt(
                CROSS_DIR + 'rayleigh/' + sp + '_scat.txt',
                dtype=float,
                skip_header=1,
                names=['lambda', 'cross'],
            )

            # for values outside the boundary => fill_value = 0
            inter_scat = interpolate.interp1d(
                scat_raw[sp]['lambda'], scat_raw[sp]['cross'], bounds_error=False, fill_value=0
            )

            for n, ld in enumerate(bins):
                var.cross_scat[sp][n] = inter_scat(ld)


def _state_copy(obj) -> dict:
    """Copy of the attributes of a state container, enough to undo `update_climate`.

    Arrays and dicts are copied (a dict one level deep, its arrays copied), since the
    update overwrites both in place; lists such as the step histories are only appended to
    by the integration, so they are shared.
    """
    out = {}
    for key, val in vars(obj).items():
        if isinstance(val, np.ndarray):
            out[key] = val.copy()
        elif isinstance(val, dict):
            out[key] = {k: v.copy() if isinstance(v, np.ndarray) else v for k, v in val.items()}
        else:
            out[key] = val
    return out


class Integration(object):
    """
    Advance the model in time until it reaches steady state or a limit.

    Each step updates the photolysis rates when due, takes one solver step, updates the
    condensation rates, the height grid and the escape fluxes, restores hydrostatic
    balance, adapts the step size, calls the climate hook every `Config.agni_call_frq`
    steps (`update_climate`), and checks convergence (`stop`).
    """

    def __init__(self, odesolver, output, vulcan_cfg: Config):
        """
        Parameters
        ----------
        odesolver : Ros2
            The solver that takes the steps.
        output : Output
            Used for the progress messages.
        vulcan_cfg : Config
            Run configuration.

        Raises
        ------
        RuntimeError
            If `Config.use_vm_mol` is set; that scheme is in development.
        """

        self.cfg = vulcan_cfg
        self.mtol = self.cfg.mtol
        self.atol = self.cfg.atol
        self.output = output

        self.odesolver = odesolver
        self.non_gas_sp = self.cfg.non_gas_sp
        self.use_settling = self.cfg.use_settling

        # warn about in-development features
        if self.cfg.use_vm_mol:
            log.warning(
                'New upwind scheme for molecular diffusion has been enabled in VULCAN (in development)'
            )
            raise RuntimeError(
                'You must disable the upwind scheme by setting `use_vm_mol=False`'
            )

        # climate hook and atmosphere builder, set by __call__
        self.climate = None
        self.make_atm = None

        # including photoionisation
        if self.cfg.use_photo:
            self.update_photo_frq = self.cfg.ini_update_photo_frq

        if self.cfg.use_condense:
            self.non_gas_sp_index = [species.index(sp) for sp in self.non_gas_sp]
            self.condense_sp_index = [species.index(sp) for sp in self.cfg.condense_sp]

    def __call__(self, var, atm, para, make_atm, climate=None):
        """
        Integrate until steady state, or until a runtime or step limit (see `stop`).

        Parameters
        ----------
        var : store.Variables
            State, updated in place.
        atm : store.AtmData
            Atmospheric structure, updated in place.
        para : store.Parameters
            Counters, updated in place.
        make_atm : build_atm.Atm
            Used to update the mean molar mass, the height grid and, after a climate
            update, the other temperature-dependent profiles.
        climate : callable or None
            Climate hook (see `vulcan.climate`), called every `agni_call_frq` steps (never
            when 0) and at each steady state, until the temperature settles.
        """

        nz = self.cfg.nz
        self.climate = climate
        self.make_atm = make_atm
        self.loss_criteria = 0.0005  # doubled each time the loss reaches it

        while not self.stop(var, para, atm):  # Looping until the stop condition is satisfied
            var = self.backup(var)

            # updating tau, flux, and the photolosys rate
            # swtiching to final_update_photo_frq
            if (
                self.cfg.use_photo
                and var.longdy < self.cfg.yconv_min * 10.0
                and var.longdydt < 1.0e-6
            ):
                self.update_photo_frq = self.cfg.final_update_photo_frq
                if not para.switch_final_photo_frq:
                    log.debug(
                        'update_photo_frq changed to ' + str(self.cfg.final_update_photo_frq)
                    )
                    para.switch_final_photo_frq = True

            if self.cfg.use_photo and para.count % self.update_photo_frq == 0:
                self.odesolver.compute_tau(var, atm)
                self.odesolver.compute_flux(var, atm)
                self.odesolver.compute_J(var, atm)
                if self.cfg.use_ion:  # photoionisation rate
                    self.odesolver.compute_Jion(var, atm)

            # integrating one step
            var, para = self.odesolver.one_step(var, atm, para)

            # # TEST 2025: using atom_loss to reduce rtol
            if self.cfg.use_adapt_rtol and para.count % 10 == 0:
                if max([np.abs(loss) for loss in var.atom_loss.values()]) >= self.loss_criteria:
                    self.loss_criteria *= 2.0
                    self.cfg.rtol *= 0.75
                    self.cfg.rtol = max(self.cfg.rtol, self.cfg.rtol_min)
                    if self.cfg.rtol != self.cfg.rtol_min:
                        log.debug('rtol reduced to ' + str(self.cfg.rtol))
                        log.debug(spacer)

            if self.cfg.use_adapt_rtol and para.count % 1000 == 0 and para.count > 0:
                if max([np.abs(loss) for loss in var.atom_loss.values()]) < 2e-4:  #
                    self.cfg.rtol *= 1.25
                    self.cfg.rtol = min(self.cfg.rtol, self.cfg.rtol_max)
                    if self.cfg.rtol != self.cfg.rtol_max:
                        log.debug('rtol increased to ' + str(self.cfg.rtol))
                        log.debug(spacer)
            #
            # # TEST 2025

            # Condensation (needs to be after solver.one_step)
            if (
                self.cfg.use_condense
                and var.t >= self.cfg.start_conden_time
                and not para.fix_species_start
            ):
                # updating the condensation rates
                var = self.conden(var, atm)

                if self.cfg.fix_species and var.t > self.cfg.stop_conden_time:
                    if not para.fix_species_start:  # switch to run for the first time
                        para.fix_species_start = True
                        self.cfg.rtol = self.cfg.post_conden_rtol
                        log.debug(
                            'rtol changed to '
                            + str(self.cfg.rtol)
                            + ' after fixing the condensed species.'
                        )
                        atm.vs *= 0
                        log.debug('Turn off the settling velocity of all species')
                        # updated 2023

                        var.fix_y = {}
                        for sp in self.cfg.fix_species:
                            var.fix_y[sp] = np.copy(var.y[:, species.index(sp)])

                            # record the cold trap levels
                            if self.cfg.fix_species_from_coldtrap_lev:
                                if (
                                    sp == 'H2O_l_s'
                                    or sp == 'H2SO4_l'
                                    or sp == 'NH3_l_s'
                                    or sp == 'S8_l_s'
                                ):
                                    atm.conden_min_lev[sp] = (
                                        nz - 1
                                    )  # fix condensates through the whole amtosphere
                                # updated 2023
                                else:
                                    sat_rho = atm.n_0 * atm.sat_mix[sp]
                                    conden_status = var.y[:, species.index(sp)] >= sat_rho
                                    atm.conden_status = conden_status

                                    if list(
                                        var.y[conden_status, species.index(sp)]
                                    ):  # if it condenses
                                        min_sat = np.amin(
                                            atm.sat_mix[sp][conden_status]
                                        )  # the mininum value of the saturation p within the saturation region
                                        atm.min_sat = min_sat
                                        conden_min_lev = np.where(atm.sat_mix[sp] == min_sat)[
                                            0
                                        ].item()
                                        atm.conden_min_lev[sp] = conden_min_lev
                                        log.debug(
                                            sp
                                            + ' is now fixed from '
                                            + '{:.2f}'.format(
                                                atm.pco[atm.conden_min_lev[sp]] / 1e6
                                            )
                                            + ' bar.'
                                        )
                                    else:
                                        log.debug(sp + ' not condensed.')
                                        atm.conden_min_lev[sp] = 0

                    else:
                        pass  # do nothing after fix_species has started

                # this is inside the fix_species_start == False loop
                if self.cfg.use_relax:
                    if 'H2O' in self.cfg.use_relax:
                        var = self.h2o_conden_evap_relax(var, atm)
                    if 'NH3' in self.cfg.use_relax:
                        var = self.nh3_conden_evap_relax(var, atm)

            if (
                para.count % self.cfg.update_frq == 0
            ):  # updating mu and dz (dzi) due to diffusion
                atm = self.update_mu_dz(var, atm, make_atm)
                atm = self.update_phi_esc(var, atm)  # updating the diffusion-limited flux

            # MAINTAINING HYDROSTATIC BALANCE
            if self.cfg.use_condense:
                # var.v_ratio = np.sum(var.y[:,atm.gas_indx], axis=1) / atm.n_0
                var.y[:, atm.gas_indx] = np.vstack(atm.n_0) * var.ymix[:, atm.gas_indx]
            else:
                # var.v_ratio = np.sum(var.y, axis=1) / atm.n_0 # how the volumn has changed while the P and number density are fixed
                var.y = np.vstack(atm.n_0) * var.ymix

            # calculating the changing of y
            var = self.f_dy(var, para)

            # save values of the current step
            var, para = self.save_step(var, para)

            # adjusting the step-size
            var = self.odesolver.step_size(
                var,
                para,
                dt_var_min=self.cfg.dt_var_min,
                dt_var_max=self.cfg.dt_var_max,
                dt_min=self.cfg.dt_min,
                dt_max=self.cfg.dt_max,
            )

            # periodic climate update
            if (
                climate is not None
                and self.cfg.agni_call_frq > 0
                and para.count % self.cfg.agni_call_frq == 0
            ):
                self.update_climate(climate, var, atm, para, make_atm)

            # print info to user
            if self.cfg.use_print_prog and (para.count % self.cfg.print_prog_num == 0):
                self.output.print_prog(var, para)

            # make plots
            if self.cfg.use_live_plot and (para.count % self.cfg.live_plot_frq == 0):
                plot.plot_update(self.cfg, species, var, atm, para)

    def backup(self, var):
        """
        Store `y`, `ymix` and `atom_loss` as the previous-step values, so a step can be undone.

        Parameters
        ----------
        var : store.Variables
            Sets `y_prev` [cm-3], `ymix_prev` and `atom_loss_prev`.

        Returns
        -------
        store.Variables
            `var`.
        """
        var.y_prev = np.copy(var.y)
        var.ymix_prev = np.copy(var.ymix)
        var.atom_loss_prev = var.atom_loss.copy()
        return var

    def update_climate(self, climate, var, atm, para, make_atm) -> float:
        """
        Call the climate hook and recompute every quantity that depends on temperature.

        The new temperature (and, with `Config.Kzz_prof = 'climate'` and `use_Kzz`, the new
        Kzz) replaces VULCAN's on its own grid. The mixing ratios are kept, so the number
        densities follow the new temperature at fixed pressure. Every temperature-dependent
        quantity is then recomputed as at the start of a run. A change larger than
        `agni_T_rtol` also restarts the step size from `dttry` and the steady-state test in
        `conv`; a smaller one does not, so a settled climate does not delay convergence.

        Parameters
        ----------
        climate : callable
            Climate hook, called as `climate(pco, Tco, species, ymix)` with copies of the
            present state; returns a `vulcan.climate.ClimateUpdate`.
        var : store.Variables
            Reads `ymix`; updates `y` [cm-3] and the rate coefficients, and `dt` [s] after a
            large change.
        atm : store.AtmData
            Updates `Tco` [K], `Kzz` [cm2 s-1] and every quantity derived from them.
        para : store.Parameters
            Appends to `climate_dT`; sets `climate_count` after a large change.
        make_atm : build_atm.Atm
            Recomputes molecular diffusion, saturation pressures and settling velocities.

        Returns
        -------
        float
            Largest relative temperature change over the layers, max |dT| / T
            [dimensionless].
        """
        update = climate(atm.pco.copy(), atm.Tco.copy(), list(species), var.ymix.copy())
        t_new = regrid_temperature(update, atm.pco)
        kzz_new = None
        if self.cfg.Kzz_prof == 'climate' and self.cfg.use_Kzz:
            kzz_new = regrid_kzz(update, atm.pico[1:-1])
        d_tmp = max_relative_change(atm.Tco, t_new)
        atm.Tco = t_new
        if kzz_new is not None:
            atm.Kzz = kzz_new

        self._refresh_densities(var, atm)
        self._refresh_rates(var, atm)
        self._refresh_transport(var, atm, make_atm)
        if self.cfg.use_photo:
            self.odesolver.compute_tau(var, atm)
            self.odesolver.compute_flux(var, atm)
            self.odesolver.compute_J(var, atm)
            if self.cfg.use_ion:
                self.odesolver.compute_Jion(var, atm)
            ReadRate(self.cfg).remove_rate(var)

        # a real change starts a fast transient that the large steady-state step overshoots
        if d_tmp > self.cfg.agni_T_rtol:
            var.dt = self.cfg.dttry
            para.climate_count = para.count
        para.climate_dT.append(d_tmp)
        log.info(
            'Climate update %d at step %d: max |dT|/T = %.3e, T from %.1f to %.1f K'
            % (len(para.climate_dT), para.count, d_tmp, np.min(atm.Tco), np.max(atm.Tco))
        )
        return d_tmp

    def _refresh_densities(self, var, atm):
        """Recompute the number densities at the new temperature, keeping the mixing ratios."""
        atm.M = atm.pco / (kb * atm.Tco)
        atm.n_0 = atm.M.copy()
        var.y = np.vstack(atm.n_0) * var.ymix

    def _refresh_rates(self, var, atm):
        """Recompute the rate coefficients at the new temperature, as at the start of a run.

        The condensation rates keep their present values; `conden` sets them every step.
        """
        conden = {i: var.k[i] for re in var.conden_re_list for i in (re, re + 1)}
        var.conden_re_list = []
        rate = ReadRate(self.cfg)
        rate.read_rate(var, atm)
        if self.cfg.use_lowT_limit_rates:
            rate.lim_lowT_rates(var, atm)
        rate.rev_rate(var, atm)
        rate.remove_rate(var)
        var.k.update(conden)

    def _refresh_transport(self, var, atm, make_atm):
        """Recompute diffusion, saturation, heights and settling at the new temperature."""
        make_atm.mol_diff(atm)
        if self.cfg.use_condense:
            make_atm.sp_sat(atm)
            for sp in self.cfg.condense_sp:
                atm.sat_mix[sp] = saturation_mixing_ratio(self.cfg, atm, sp)
        self.update_mu_dz(var, atm, make_atm)
        if self.cfg.use_settling:
            make_atm.settling_velocity(atm)
        self.update_phi_esc(var, atm)

    def update_mu_dz(self, var, atm, make_atm):
        """
        Update the mean molar mass, gravity, scale height and the height grid.

        Repeats the hydrostatic integration of `build_atm.Atm.f_mu_dz` for the current
        composition, keeping the reference level `atm.pref_indx`; called every
        `Config.update_frq` steps and after each climate update.

        Parameters
        ----------
        var : store.Variables
            Reads `ymix`.
        atm : store.AtmData
            Updates `mu` [g mol-1], `g` [cm s-2], `Hp`, `dz`, `dzi`, `zco`, `zmco` [cm], and
            with `use_moldiff` `Ti` [K] and `Hpi` [cm].
        make_atm : build_atm.Atm
            Provides `mean_mass`.

        Returns
        -------
        store.AtmData
            `atm`.
        """

        # gravity
        gz = atm.g
        pref_indx = atm.pref_indx
        Tco, pico = atm.Tco, atm.pico.copy()
        # calculating mu (mean molecular weight)
        atm = make_atm.mean_mass(var, atm, ni)
        Hp = atm.Hp
        nz = self.cfg.nz

        for i in range(pref_indx, nz):
            if i == pref_indx:
                atm.g[i] = atm.gs
                Hp[i] = kb * Tco[i] / (atm.mu[i] / Navo * atm.gs)
            else:
                atm.g[i] = atm.gs * (self.cfg.Rp / (self.cfg.Rp + atm.zco[i])) ** 2
                Hp[i] = kb * Tco[i] / (atm.mu[i] / Navo * atm.g[i])
            atm.dz[i] = Hp[i] * np.log(
                pico[i] / pico[i + 1]
            )  # pico[i+1] has a lower P than pico[i] (higer height)
            atm.zco[i + 1] = atm.zco[i] + atm.dz[i]  # zco is set zero at 1bar for gas giants

        # for pref_indx != zero
        if not pref_indx == 0:
            for i in range(pref_indx - 1, -1, -1):
                atm.g[i] = atm.gs * (self.cfg.Rp / (self.cfg.Rp + atm.zco[i + 1])) ** 2
                Hp[i] = kb * Tco[i] / (atm.mu[i] / Navo * atm.g[i])
                atm.dz[i] = Hp[i] * np.log(pico[i] / pico[i + 1])
                atm.zco[i] = atm.zco[i + 1] - atm.dz[i]  # from i+1 propogating down to i

        zmco = 0.5 * (atm.zco + np.roll(atm.zco, -1))
        atm.zmco = zmco[:-1]
        dzi = 0.5 * (atm.dz + np.roll(atm.dz, 1))
        atm.dzi = dzi[1:]

        # for the molecular diffsuion
        if self.cfg.use_moldiff:
            Ti = 0.5 * (Tco + np.roll(Tco, -1))
            atm.Ti = Ti[:-1]
            Hpi = 0.5 * (Hp + np.roll(Hp, -1))
            atm.Hpi = Hpi[:-1]

        return atm

    def update_phi_esc(self, var, atm):
        """
        Set the diffusion-limited escape flux at the top for the species in `Config.diff_esc`.

        phi = -D n (1/H - 1/H_i) in the top layer, with H the pressure scale height and
        H_i = N_A k_B T / (m g) that of the species with molar mass m. Escape is limited to
        `Config.max_flux`: the flux is not allowed below -max_flux, and a positive (inflowing)
        value is not limited.

        Parameters
        ----------
        var : store.Variables
            Reads `y` [cm-3].
        atm : store.AtmData
            Updates `top_flux` [cm-2 s-1]; negative is escape.

        Returns
        -------
        store.AtmData
            `atm`.
        """

        # Diffusion limited escape
        for sp in self.cfg.diff_esc:
            # atm.top_flux[species.index(sp)] = - atm.Dzz[-1,species.index(sp)] *var.y[-1,species.index(sp)] /atm.Hp[-1]
            atm.top_flux[species.index(sp)] = (
                -atm.Dzz[-1, species.index(sp)]
                * var.y[-1, species.index(sp)]
                * (
                    1.0 / atm.Hp[-1]
                    - atm.ms[species.index(sp)] * atm.g[-1] / (Navo * kb * atm.Tco[-1])
                )
            )
            atm.top_flux[species.index(sp)] = max(
                atm.top_flux[species.index(sp)], self.cfg.max_flux * (-1)
            )

        return atm

    def f_dy(self, var, para):
        """
        Set the largest relative change of y over the last step.

        Species with mixing ratio below `Config.mtol` or number density below `Config.atol`
        are ignored. On the first step both values are 1.

        Parameters
        ----------
        var : store.Variables
            Reads `y`, `y_prev` and `ymix`; sets `dy` [dimensionless] and `dydt` [s-1].
        para : store.Parameters
            Reads `count`.

        Returns
        -------
        store.Variables
            `var`.
        """
        if para.count == 0:
            var.dy, var.dydt = 1.0, 1.0
            return var
        y, ymix, y_prev = var.y, var.ymix, var.y_prev
        dy = np.abs(y - y_prev)
        dy[ymix < self.cfg.mtol] = 0
        dy[y < self.cfg.atol] = 0
        dy = np.amax(dy[y > 0] / y[y > 0])

        var.dy, var.dydt = dy, dy / var.dt

        return var

    def conv(self, var, para, atm, out=False, print_freq=100):
        """
        Check whether the model has reached steady state.

        `longdy` is the largest relative change of the mixing ratios since the step at about
        `Config.st_factor` times the current time, and `longdydt` that change per second.
        Trace species (below `mtol_conv` or `atol`), `conver_ignore` and condensates are
        left out. Converged means `longdy < yconv_cri` and `longdydt < slope_cri`, or
        `longdy < yconv_min` and `longdydt` below a mixing rate Kzz / (0.1 H_p)^2; in both
        cases the actinic flux change must be below `flux_cri`. Steps before the latest
        climate update are not compared.

        Parameters
        ----------
        var : store.Variables
            Reads `y`, `ymix`, `y_time`, `t_time` and `aflux_change`; sets `longdy` and
            `longdydt` [s-1].
        para : store.Parameters
            Reads `count`, `climate_dT` and `climate_count`; sets `where_varies_most`.
        atm : store.AtmData
            Reads `n_0` [cm-3], `Kzz` [cm2 s-1] and `Hp` [cm].
        out, print_freq
            Not used.

        Returns
        -------
        bool
            True when converged.
        """
        st_factor, mtol_conv, atol, yconv_cri, slope_cri, yconv_min = (
            self.cfg.st_factor,
            self.cfg.mtol_conv,
            self.cfg.atol,
            self.cfg.yconv_cri,
            self.cfg.slope_cri,
            self.cfg.yconv_min,
        )
        y, ymix, y_time, t_time = var.y.copy(), var.ymix.copy(), var.y_time, var.t_time
        count = para.count

        # slope_min = min( np.amin(atm.Kzz)/np.amax(0.1*atm.Hp)**2 , 1.e-8)
        slope_min = min(np.amin(atm.Kzz / (0.1 * atm.Hp[:-1]) ** 2), 1.0e-8)
        slope_min = max(slope_min, 1.0e-10)

        indx = np.abs(t_time - var.t * st_factor).argmin()
        if indx == para.count - 1:
            indx -= 1  # Important!! For dt larger than half of the runtime (count-1 is the last one)

        # Don't check more than self.cfg.conv_step (1000) steps back
        indx = max(para.count - self.cfg.conv_step, indx)

        # Nor before the latest climate update, whose new densities are no chemical change
        if para.climate_dT:
            indx = max(para.climate_count, indx)
            if indx >= count - 1 or t_time[-1] <= t_time[indx]:
                return False

        # TEST
        longdy = np.abs((y_time[count - 1] - y_time[indx]) / np.vstack(atm.n_0))
        longdy[ymix < mtol_conv] = 0
        longdy[y < atol] = 0

        # to get rid off non-convergent species, e.g. HC3N without sinks
        if 'conver_ignore' in dir(self.cfg):
            for sp in self.cfg.conver_ignore:
                longdy[:, species.index(sp)] = 0  # added 2023

        if self.cfg.use_condense:
            longdy[:, self.non_gas_sp_index] = 0

        with np.errstate(
            divide='ignore', invalid='ignore'
        ):  # ignoring nan when devided by zero
            where_varies_most = longdy / ymix
        para.where_varies_most = where_varies_most

        longdy = np.amax(longdy[ymix > 0] / ymix[ymix > 0])
        longdydt = longdy / (t_time[-1] - t_time[indx])
        # store longdy and longdydt
        var.longdy, var.longdydt = longdy, longdydt

        if (
            longdy < yconv_cri
            and longdydt < slope_cri
            or longdy < yconv_min
            and longdydt < slope_min
        ) and var.aflux_change < self.cfg.flux_cri:
            return True

        return False

    def _climate_settled(self, var, atm, para) -> bool:
        """At a chemical steady state, update the climate once more and test the change.

        Returns True when the largest relative temperature change is at most
        `Config.agni_T_rtol`; the state then goes back to the one before this update, for
        which the chemistry is steady. Otherwise the integration continues from the updated
        state, or stops with `end_case = 4` after `agni_max_calls` such updates.
        """
        para.climate_iter += 1
        saved = (_state_copy(var), _state_copy(atm))
        d_tmp = self.update_climate(self.climate, var, atm, para, self.make_atm)
        if d_tmp <= self.cfg.agni_T_rtol:
            vars(var).update(saved[0])
            vars(atm).update(saved[1])
            return True
        if para.climate_iter >= self.cfg.agni_max_calls:
            log.warning(
                'Temperature still changing by %.3e after %d climate updates at steady state'
                % (d_tmp, para.climate_iter)
            )
            para.end_case = 4
        else:
            log.info('Steady state reached; the temperature changed, so integration continues')
        return False

    def stop(self, var, para, atm):
        """
        Decide whether to stop the integration and record why in `para.end_case`.

        Stops when converged (`conv`, after `Config.trun_min` and `Config.count_min`), when the
        time exceeds `Config.runtime` [s], or when the step count exceeds `Config.count_max`.
        After a climate update, `count_min` steps must pass again before convergence is
        tested. With a climate hook, convergence also needs a settled climate
        (`_climate_settled`).

        Parameters
        ----------
        var : store.Variables
            Reads `t` [s].
        para : store.Parameters
            Reads `count`, `climate_dT` and `climate_count`; sets `end_case`.
        atm : store.AtmData
            Passed to `conv`.

        Returns
        -------
        bool or None
            True to stop; False or None to continue.
        """
        if (
            var.t > self.cfg.trun_min
            and para.count > self.cfg.count_min
            and (not para.climate_dT or para.count - para.climate_count > self.cfg.count_min)
            and self.conv(var, para, atm)
        ):
            if self.climate is not None and not self._climate_settled(var, atm, para):
                return para.end_case == 4
            log.info('Integration successful with ' + str(para.count) + ' steps')
            log.info('long dy, long dydt = ' + str(var.longdy) + ', ' + str(var.longdydt))
            log.debug('Actinic flux change: ' + '{:.2E}'.format(var.aflux_change))
            self.output.print_end_msg(var, para)
            para.end_case = 1
            return True
        elif var.t > self.cfg.runtime:
            log.warning(
                'After ------- %s seconds -------' % (time.time() - para.start_time)
                + ' s CPU time'
            )
            log.warning('Integration not completed...')
            log.warning('Maximal allowed runtime exceeded (' + str(self.cfg.runtime) + ' sec)!')
            para.end_case = 2
            return True
        elif para.count > self.cfg.count_max:
            log.warning(
                'After ------- %s seconds -------' % (time.time() - para.start_time)
                + ' s CPU time'
            )
            log.warning('Integration not completed...')
            log.warning('Maximal allowed steps exceeded (' + str(self.cfg.count_max) + ')!')
            para.end_case = 3
            return True

    def save_step(self, var, para):
        """
        Advance the time by `dt`, count the step, and append to the time series.

        Parameters
        ----------
        var : store.Variables
            Updates `t` [s] and appends to `y_time`, `t_time` and `atom_loss_time`.
        para : store.Parameters
            Increments `count`.

        Returns
        -------
        tuple
            `(var, para)`.
        """
        var.t += var.dt
        para.count += 1

        # tmp = list(var.y)
        # if para.count % self.y_time_freq ==0:
        var.y_time.append(var.y)
        # var.ymix_time.append(var.ymix.copy())
        var.t_time.append(var.t)

        # only used in PI_control
        # var.dy_time.append(var.y)
        # var.dydt_time.append(var.dydt)
        var.atom_loss_time.append(list(var.atom_loss.values()))

        return var, para

    # TESTing condensation
    def conden(self, var, atm):
        """
        Update the rate coefficients of the condensation reactions.

        For a reaction 'X -> X_condensate' the rate is D m / (rho_p r_p^2) (n_X - n_sat), the
        growth rate of a particle in the continuum regime, with D the molecular diffusion
        coefficient of X, m its molecular mass, and rho_p and r_p the particle density and
        radius. The positive part is the condensation coefficient and the magnitude of the
        negative part the evaporation coefficient of the reverse reaction [s-1]. Handles
        H2O (with `Config.humidity`), NH3, H2SO4, S2, S4, S8 and C. The H2O and NH3 rates are
        set to zero whenever `Config.use_relax` is non-empty, whichever species it lists.

        Parameters
        ----------
        var : store.Variables
            Reads `y` [cm-3]; updates `k` for the reactions in `conden_re_list`.
        atm : store.AtmData
            Reads `sat_p` [dyn cm-2], `Tco` [K], `Dzz` [cm2 s-1], `r_p` [cm] and
            `rho_p` [g cm-3].

        Returns
        -------
        store.Variables
            `var`.
        """

        nz = self.cfg.nz

        for re in var.conden_re_list:
            if var.Rf[re] == 'H2O -> H2O_l_s' and 'H2O' in self.cfg.condense_sp:
                # using realxation for water condensation
                if self.cfg.use_relax:
                    var.k[re] = np.repeat(0.0, nz)
                    var.k[re + 1] = np.repeat(0.0, nz)
                else:
                    m = 18.0 / Navo
                    rho_p = atm.rho_p['H2O_l_s']
                    r_p = atm.r_p['H2O_l_s']
                    # relative humidity
                    sat_humidity = atm.sat_p['H2O'] / kb / atm.Tco * self.cfg.humidity

                    # this is based on the kinetic regime
                    rate_c = (
                        m
                        / (4 * rho_p)
                        * (8 * kb * atm.Tco / np.pi / m) ** 0.5
                        * (var.y[:, species.index('H2O')] - sat_humidity)
                        / r_p
                    )

                    # new approach: contiuum regime DM/rho c
                    Dg = np.insert(
                        atm.Dzz[:, species.index('H2O')], 0, atm.Dzz[0, species.index('H2O')]
                    )
                    rate = (
                        Dg
                        * m
                        / rho_p
                        / r_p**2
                        * (var.y[:, species.index('H2O')] - sat_humidity)
                    )

                    # how many gas molecules are contained in one particle with the assumed size r_p
                    n_mol = 4.0 / 3 * np.pi * r_p**3 * rho_p / m

                    var.k[re] = rate
                    var.k[re + 1] = rate  # /n_mol

                    # positive: condensation
                    var.k[re] = np.maximum(var.k[re], 0)
                    # negative: evaporation
                    var.k[re + 1] = np.minimum(var.k[re + 1], 0)
                    var.k[re + 1] = np.abs(var.k[re + 1])

            elif var.Rf[re] == 'NH3 -> NH3_l' and 'NH3' in self.cfg.condense_sp:
                # using realxation for water condensation
                if self.cfg.use_relax:
                    var.k[re] = np.repeat(0.0, nz)
                    var.k[re + 1] = np.repeat(0.0, nz)
                else:
                    m = 17.0 / Navo
                    rho_p = atm.rho_p['NH3_l_s']
                    r_p = atm.r_p['NH3_l_s']  # assuming 1 micron

                    # rate_c = m/(4*rho_p)*(8*kb*atm.Tco/np.pi/m)**0.5 *(var.y[:,species.index('NH3')]-atm.sat_p['NH3']/kb/atm.Tco)/r_p

                    # new approach: contiuum regime DM/rho c
                    Dg = np.insert(
                        atm.Dzz[:, species.index('NH3')], 0, atm.Dzz[0, species.index('NH3')]
                    )
                    rate = (
                        Dg
                        * m
                        / rho_p
                        / r_p**2
                        * (var.y[:, species.index('NH3')] - atm.sat_p['NH3'] / kb / atm.Tco)
                    )

                    # how many gas molecules are contained in one particle with the assumed size r_p
                    n_mol = 4.0 / 3 * np.pi * r_p**3 * rho_p / m

                    var.k[re] = rate
                    var.k[re + 1] = rate  # /n_mol

                    # positive: condensation
                    var.k[re] = np.maximum(var.k[re], 0)
                    # negative: evaporation
                    var.k[re + 1] = np.minimum(var.k[re + 1], 0)
                    var.k[re + 1] = np.abs(var.k[re + 1])

            elif var.Rf[re] == 'H2SO4 -> H2SO4_l' and 'H2SO4' in self.cfg.condense_sp:
                m = 98.022 / Navo
                rho_p = atm.rho_p['H2SO4_l']
                r_p = atm.r_p['H2SO4_l']

                # new approach: contiuum regime DM/rho c
                Dg = np.insert(
                    atm.Dzz[:, species.index('H2SO4')], 0, atm.Dzz[0, species.index('H2SO4')]
                )
                rate = (
                    Dg
                    * m
                    / rho_p
                    / r_p**2
                    * (var.y[:, species.index('H2SO4')] - atm.sat_p['H2SO4'] / kb / atm.Tco)
                )

                # rate_c = m/(4*rho_p)*(8*kb*atm.Tco/np.pi/m)**0.5 *(var.y[:,species.index('H2SO4')]-atm.sat_p['H2SO4']/kb/atm.Tco)/r_p

                # how many gas molecules are contained in one particle with the assumed size r_p
                n_mol = 4.0 / 3 * np.pi * r_p**3 * rho_p / m

                var.k[re] = rate
                var.k[re + 1] = rate  # /n_mol

                # positive: condensation
                var.k[re] = np.maximum(var.k[re], 0)
                # negative: evaporation
                var.k[re + 1] = np.minimum(var.k[re + 1], 0)
                var.k[re + 1] = np.abs(var.k[re + 1])

            elif var.Rf[re] == 'S2 -> S2_l_s' and 'S2' in self.cfg.condense_sp:
                m = 45.019 / Navo
                rho_p = atm.rho_p['S2_l_s']
                r_p = atm.r_p['S2_l_s']

                # new approach: contiuum regime DM/rho c
                Dg = np.insert(
                    atm.Dzz[:, species.index('S2')], 0, atm.Dzz[0, species.index('S2')]
                )
                rate = (
                    Dg
                    * m
                    / rho_p
                    / r_p**2
                    * (var.y[:, species.index('S2')] - atm.sat_p['S2'] / kb / atm.Tco)
                )

                # how many gas molecules are contained in one particle with the assumed size r_p
                n_mol = 4.0 / 3 * np.pi * r_p**3 * rho_p / m

                var.k[re] = rate
                var.k[re + 1] = rate  # /n_mol

                # positive: condensation
                var.k[re] = np.maximum(var.k[re], 0)
                # negative: evaporation
                var.k[re + 1] = np.minimum(var.k[re + 1], 0)
                var.k[re + 1] = np.abs(var.k[re + 1])

            elif var.Rf[re] == 'S4 -> S4_l_s' and 'S4' in self.cfg.condense_sp:
                m = 32.06 * 4 / Navo
                rho_p = atm.rho_p['S4_l_s']
                r_p = atm.r_p['S4_l_s']

                # new approach: contiuum regime DM/rho c
                Dg = np.insert(
                    atm.Dzz[:, species.index('S4')], 0, atm.Dzz[0, species.index('S4')]
                )
                rate = (
                    Dg
                    * m
                    / rho_p
                    / r_p**2
                    * (var.y[:, species.index('S4')] - atm.sat_p['S4'] / kb / atm.Tco)
                )

                # how many gas molecules are contained in one particle with the assumed size r_p
                n_mol = 4.0 / 3 * np.pi * r_p**3 * rho_p / m

                # acc_ratio = var.y[:,species.index('S4_l_s')]/n_mol /self.cfg.n_ccn # accomdation ratio: 0 all ccn available 1=no more free ccn
                # lim_factor = 1-acc_ratio
                # lim_factor[lim_factor<0] = 0

                var.k[re] = rate  # *lim_factor
                var.k[re + 1] = rate  # /n_mol

                # positive: condensation
                var.k[re] = np.maximum(var.k[re], 0)
                # negative: evaporation
                var.k[re + 1] = np.minimum(var.k[re + 1], 0)
                var.k[re + 1] = np.abs(var.k[re + 1])

            elif var.Rf[re] == 'S8 -> S8_l_s' and 'S8' in self.cfg.condense_sp:
                m = 360.152 / Navo
                rho_p = atm.rho_p['S8_l_s']
                r_p = atm.r_p['S8_l_s']

                # new approach: contiuum regime DM/rho c
                Dg = np.insert(
                    atm.Dzz[:, species.index('S8')], 0, atm.Dzz[0, species.index('S8')]
                )
                rate = (
                    Dg
                    * m
                    / rho_p
                    / r_p**2
                    * (var.y[:, species.index('S8')] - atm.sat_p['S8'] / kb / atm.Tco)
                )

                # how many gas molecules are contained in one particle with the assumed size r_p
                n_mol = 4.0 / 3 * np.pi * r_p**3 * rho_p / m

                var.k[re] = rate
                var.k[re + 1] = rate  # /n_mol

                # positive: condensation
                var.k[re] = np.maximum(var.k[re], 0)
                # negative: evaporation
                var.k[re + 1] = np.minimum(var.k[re + 1], 0)
                var.k[re + 1] = np.abs(var.k[re + 1])

            elif var.Rf[re] == 'C -> C_s' and 'C' in self.cfg.condense_sp:
                m = 12.011 / Navo
                rho_p = atm.rho_p['C_s']
                r_p = atm.r_p['C_s']

                # new approach: contiuum regime DM/rho c
                Dg = np.insert(
                    atm.Dzz[:, species.index('C')], 0, atm.Dzz[0, species.index('C')]
                )
                rate = (
                    Dg
                    * m
                    / rho_p
                    / r_p**2
                    * (var.y[:, species.index('C')] - atm.sat_p['C'] / kb / atm.Tco)
                )

                # how many gas molecules are contained in one particle with the assumed size r_p
                n_mol = 4.0 / 3 * np.pi * r_p**3 * rho_p / m

                var.k[re] = rate
                var.k[re + 1] = rate  # /n_mol

                # positive: condensation
                var.k[re] = np.maximum(var.k[re], 0)
                # negative: evaporation
                var.k[re + 1] = np.minimum(var.k[re + 1], 0)
                var.k[re + 1] = np.abs(var.k[re + 1])

        return var

    def h2o_conden_relax(self, var, atm):
        """
        Relax supersaturated H2O towards saturation and move the excess to H2O_l_s.

        Not called by the current code; `h2o_conden_evap_relax` is used instead.

        An implicit Euler step with the timescale 1 / |D m / (rho_p r_p^2) (n - n_sat)|, with
        a fixed particle density of 0.95 g cm-3.

        Parameters
        ----------
        var : store.Variables
            Updates `ymix` and `y` [cm-3].
        atm : store.AtmData
            Reads `sat_p` [dyn cm-2], `Tco` [K], `n_0` [cm-3], `Dzz` [cm2 s-1] and `r_p` [cm].

        Returns
        -------
        store.Variables
            `var`.
        """
        m = 18.0 / Navo
        rho_p = 0.95  # mix of water and ice
        r_p = atm.r_p['H2O_l_s']
        # relative humidity
        sat_humidity = atm.sat_p['H2O'] / kb / atm.Tco * self.cfg.humidity

        # new approach: contiuum regime DM/rho c
        Dg = np.insert(atm.Dzz[:, species.index('H2O')], 0, atm.Dzz[0, species.index('H2O')])
        tau = np.abs(
            1.0 / (Dg * m / rho_p / r_p**2 * (var.y[:, species.index('H2O')] - sat_humidity))
        )
        sat_mix = sat_humidity / atm.n_0

        # implicit-Euler to remove water
        y_conden = (var.ymix[:, species.index('H2O')] + var.dt / tau * sat_mix) / (
            1.0 + var.dt / tau
        )
        conden_indx = np.where(var.ymix[:, species.index('H2O')] > sat_mix)

        # how many gas molecules are contained in one particle with the assumed size r_p
        n_mol = 4.0 / 3 * np.pi * r_p**3 * rho_p / m
        # and converting the mixing ratio of molecules /cm3 to droplets/cm3
        # "move" the condensed water to H2O_l_s
        var.ymix[conden_indx, species.index('H2O_l_s')] += (
            var.ymix[conden_indx, species.index('H2O')] - y_conden[conden_indx]
        )  # /n_mol

        var.ymix[conden_indx, species.index('H2O')] = y_conden[conden_indx]
        # restore the unsaturated parts (only relax where ymix > ysat)

        var.y = var.ymix * np.vstack(np.sum(var.y[:, atm.gas_indx], axis=1))

        return var

    def h2o_conden_evap_relax(self, var, atm):
        """
        Relax H2O towards saturation by condensation and evaporation.

        Where H2O is supersaturated, an implicit Euler step with the timescale
        1 / (D m / (rho_p r_p^2) (n - n_sat)) moves the excess to H2O_l_s; where it is
        undersaturated, H2O_l_s evaporates at the same rate, limited to the amount present.
        Used when 'H2O' is in `Config.use_relax`.

        Parameters
        ----------
        var : store.Variables
            Updates `ymix` and `y` [cm-3].
        atm : store.AtmData
            Reads `sat_p` [dyn cm-2], `Tco` [K], `n_0` [cm-3], `Dzz` [cm2 s-1], `r_p` [cm] and
            `rho_p` [g cm-3].

        Returns
        -------
        store.Variables
            `var`.
        """
        m = 18.0 / Navo
        rho_p = atm.rho_p['H2O_l_s']  # mix of water and ice
        r_p = atm.r_p['H2O_l_s']
        # relative humidity
        sat_humidity = atm.sat_p['H2O'] / kb / atm.Tco * self.cfg.humidity

        # new approach: contiuum regime DM/rho c
        Dg = np.insert(atm.Dzz[:, species.index('H2O')], 0, atm.Dzz[0, species.index('H2O')])
        tau = 1.0 / (Dg * m / rho_p / r_p**2 * (var.y[:, species.index('H2O')] - sat_humidity))
        conden_indx = np.where(tau > 0)
        evap_indx = np.where(tau < 0)
        sat_mix = sat_humidity / atm.n_0
        # tau = np.abs(tau)

        # implicit-Euler to remove water
        y_conden = (var.ymix[:, species.index('H2O')] + var.dt / tau * sat_mix) / (
            1.0 + var.dt / tau
        )

        # evaporation to remove ice/water(liquid)
        ice_loss = (
            (var.y[:, species.index('H2O')] - sat_humidity) * var.dt / tau
        )  # both tau < 0 and y_H2O - sat < 0
        # cannot lose more than it has
        ice_loss = np.minimum(var.y[:, species.index('H2O_l_s')], ice_loss)

        # how many gas molecules are contained in one particle with the assumed size r_p
        # n_mol = 4./3*np.pi*r_p**3 *rho_p /m
        # and converting the mixing ratio of molecules /cm3 to droplets/cm3
        # "move" the condensed water to H2O_l_s
        var.ymix[conden_indx, species.index('H2O_l_s')] += (
            var.ymix[conden_indx, species.index('H2O')] - y_conden[conden_indx]
        )
        var.ymix[conden_indx, species.index('H2O')] = y_conden[conden_indx]
        # store the saturated parts (only relax where ymix > ysat)

        var.ymix[evap_indx, species.index('H2O')] += ice_loss[evap_indx] / atm.n_0[evap_indx]
        var.ymix[evap_indx, species.index('H2O_l_s')] -= (
            ice_loss[evap_indx] / atm.n_0[evap_indx]
        )

        var.y = var.ymix * np.vstack(np.sum(var.y[:, atm.gas_indx], axis=1))

        return var

    def nh3_conden_evap_relax(self, var, atm):
        """
        Relax NH3 towards saturation by condensation and evaporation.

        As `h2o_conden_evap_relax`, for NH3 and NH3_l_s, with no condensation above the level of
        the lowest saturation mixing ratio (the cold trap). Used when 'NH3' is in
        `Config.use_relax`.

        Parameters
        ----------
        var : store.Variables
            Updates `ymix` and `y` [cm-3].
        atm : store.AtmData
            Reads `sat_p` [dyn cm-2], `Tco` [K], `n_0` [cm-3], `Dzz` [cm2 s-1], `r_p` [cm] and
            `rho_p` [g cm-3].

        Returns
        -------
        store.Variables
            `var`.
        """
        m = 17.0 / Navo
        rho_p = atm.rho_p['NH3_l_s']  # mix of water and ice
        r_p = atm.r_p['NH3_l_s']
        # relative humidity
        sat_p = atm.sat_p['NH3'] / kb / atm.Tco
        sat_mix = sat_p / atm.n_0

        conden_top = np.argmin(sat_mix)

        # new approach: contiuum regime DM/rho c
        Dg = np.insert(atm.Dzz[:, species.index('NH3')], 0, atm.Dzz[0, species.index('NH3')])
        tau = 1.0 / (Dg * m / rho_p / r_p**2 * (var.y[:, species.index('NH3')] - sat_p))
        conden_indx = np.where(tau > 0)[0]
        evap_indx = np.where(tau < 0)[0]

        # above the top of condensation zone, there should NOT be any condensation when using the relaxiation method
        conden_indx = [i for i in conden_indx if i <= conden_top]
        # evap_indx = [i for i in evap_indx if i <= conden_top]

        # implicit-Euler to remove water
        y_conden = (var.ymix[:, species.index('NH3')] + var.dt / tau * sat_mix) / (
            1.0 + var.dt / tau
        )

        # evaporation to remove ice/water(liquid)
        ice_loss = (
            (var.y[:, species.index('NH3')] - sat_p) * var.dt / tau
        )  # both tau < 0 and y_H2O - sat < 0
        # cannot lose more than it has
        ice_loss = np.minimum(var.y[:, species.index('NH3_l_s')], ice_loss)

        # how many gas molecules are contained in one particle with the assumed size r_p
        # n_mol = 4./3*np.pi*r_p**3 *rho_p /m
        # and converting the mixing ratio of molecules /cm3 to droplets/cm3
        # "move" the condensed water to H2O_l_s
        var.ymix[conden_indx, species.index('NH3_l_s')] += (
            var.ymix[conden_indx, species.index('NH3')] - y_conden[conden_indx]
        )
        var.ymix[conden_indx, species.index('NH3')] = y_conden[conden_indx]
        # store the saturated parts (only relax where ymix > ysat)

        var.ymix[evap_indx, species.index('NH3')] += ice_loss[evap_indx] / atm.n_0[evap_indx]
        # instaneous evaporation
        var.ymix[evap_indx, species.index('NH3_l_s')] -= (
            ice_loss[evap_indx] / atm.n_0[evap_indx]
        )
        # var.ymix[evap_indx,species.index('NH3_l_s')] = 0

        var.ymix[:, species.index('NH3_l_s')] = np.maximum(
            var.ymix[:, species.index('NH3_l_s')], 0
        )  # cannot lose more than it has

        var.y = var.ymix * np.vstack(np.sum(var.y[:, atm.gas_indx], axis=1))

        return var


# Fraction of an element in the column from which its change in a step with held gases is an error
MAX_HELD_SUPPLY = 0.1


def layer_heights(atm) -> np.ndarray:
    """
    Height of each layer in the transport scheme of `ODESolver`.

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


class ODESolver(object):
    """
    Terms of the continuity equation dn/dt = P - L - dphi/dz and their Jacobians.

    Also holds the step acceptance tests, the radiative transfer and the photolysis rates.
    The `lhs_jac_*` methods return the matrix 1/(r h) I - J of the Rosenbrock step for the
    state flattened layer by layer (index j * ni + i), shape (nz ni, nz ni), with
    r = 1 + 1/sqrt(2) and h the time step [s] (except the `*_fix_all_bot` variants, whose
    bottom-layer columns are zero). Transport uses zero-flux boundaries except for the
    fluxes set with `use_topflux` and `use_botflux`.
    """

    def __init__(self, vulcan_cfg: Config):
        """
        Parameters
        ----------
        vulcan_cfg : Config
            Run configuration; the species fixed at the bottom by `use_fix_sp_bot` are indexed
            here.
        """

        self.cfg = vulcan_cfg
        self.mtol = self.cfg.mtol
        self.atol = self.cfg.atol
        self.non_gas_sp = self.cfg.non_gas_sp

        if self.cfg.use_condense:
            self.non_gas_sp_index = [species.index(sp) for sp in self.non_gas_sp]
            self.condense_sp_index = [species.index(sp) for sp in self.cfg.condense_sp]

        self.fix_sp_bot_index = [species.index(sp) for sp in self.cfg.use_fix_sp_bot.keys()]
        self.fix_sp_bot_mix = np.array(
            [self.cfg.use_fix_sp_bot[sp] for sp in self.cfg.use_fix_sp_bot.keys()]
        )
        # atoms of each element of `atom_list` in each species
        rows = compo[[compo_row.index(sp) for sp in species]]
        self.atoms = np.column_stack([rows[a] for a in self.cfg.atom_list]).astype(float)

    @staticmethod
    def sub_interior(dfdy, offset, val):
        """
        Subtract a transport term from one diagonal of the Jacobian in the interior layers.

        Sets dfdy[r, r + offset] -= val for every row r of the layers 1 to nz - 2; `val` has
        shape (nz - 2, 1), the same for every species, or (nz - 2, ni).
        """
        nlev = val.shape[0]
        rows = np.arange(ni, (nlev + 1) * ni)
        dfdy[rows, rows + offset] -= np.broadcast_to(val, (nlev, ni)).ravel()

    def diffdf_no_mol(self, y, atm):
        """
        Transport tendency from eddy diffusion and advection, without molecular diffusion.

        The eddy flux is phi = -K_zz n d(n_i/n)/dz, with n the total gas density, on the
        non-uniform grid `dzi`; advection by `vz` is upwind. With `use_topflux` and
        `use_botflux` the prescribed fluxes and the deposition loss `bot_vdep y[0]` are added.

        Parameters
        ----------
        y : np.ndarray
            Number densities, shape (nz, ni) [cm-3].
        atm : store.AtmData
            Atmospheric structure.

        Returns
        -------
        np.ndarray
            Transport tendency -dphi/dz, shape (nz, ni) [cm-3 s-1].
        """

        nz = self.cfg.nz

        y = y.copy()
        # TEST excluding non-gaseous species
        if self.cfg.non_gas_sp:
            ysum = np.sum(y[:, atm.gas_indx], axis=1)
        else:
            ysum = np.sum(y, axis=1)
        # TEST excluding non-gaseous species
        dzi = atm.dzi.copy()
        Kzz = atm.Kzz.copy()
        vz = atm.vz.copy()

        A, B, C = np.zeros(nz), np.zeros(nz), np.zeros(nz)

        A[0] = -1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[0]
        B[0] = 1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[1]
        C[0] = 0
        A[nz - 1] = (
            -1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / 2.0
            / ysum[nz - 1]
        )
        B[nz - 1] = 0
        C[nz - 1] = (
            1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / 2.0
            / ysum[nz - 2]
        )

        # vertical adection with zero-flux B.C.
        A[0] += -((vz[0] > 0) * vz[0]) / dzi[0]
        B[0] += -((vz[0] < 0) * vz[0]) / dzi[0]
        A[-1] += ((vz[-1] < 0) * vz[-1]) / dzi[-1]
        C[-1] += ((vz[-1] > 0) * vz[-1]) / dzi[-1]
        # vertical adection

        # interior layers j = 1..nz-2 at once; suffix _m: j-1, _p: j+1
        j, j_m, j_p = slice(1, nz - 1), slice(0, nz - 2), slice(2, nz)
        dz_ave = 0.5 * (dzi[j_m] + dzi[j])
        A[j] = (
            -2.0
            / (dzi[j_m] + dzi[j])
            * (
                Kzz[j] / dzi[j] * (ysum[j_p] + ysum[j]) / 2.0
                + Kzz[j_m] / dzi[j_m] * (ysum[j] + ysum[j_m]) / 2.0
            )
            / ysum[j]
        )
        B[j] = (
            2.0
            / (dzi[j_m] + dzi[j])
            * Kzz[j]
            / dzi[j]
            * (ysum[j_p] + ysum[j])
            / 2.0
            / ysum[j_p]
        )
        C[j] = (
            2.0
            / (dzi[j_m] + dzi[j])
            * Kzz[j_m]
            / dzi[j_m]
            * (ysum[j] + ysum[j_m])
            / 2.0
            / ysum[j_m]
        )

        # vertical adection
        A[j] += -((vz[j] > 0) * vz[j] - (vz[j_m] < 0) * vz[j_m]) / dz_ave
        B[j] += -((vz[j] < 0) * vz[j]) / dz_ave
        C[j] += ((vz[j_m] > 0) * vz[j_m]) / dz_ave
        # vertical adection

        tmp0 = A[0] * y[0] + B[0] * y[1]
        tmp1 = np.ndarray.flatten(
            (
                np.vstack(A[1 : nz - 1]) * y[1 : (nz - 1)]
                + np.vstack(B[1 : nz - 1]) * y[1 + 1 : (nz - 1) + 1]
                + np.vstack(C[1 : nz - 1]) * y[1 - 1 : (nz - 1) - 1]
            )
        )
        tmp2 = A[nz - 1] * y[nz - 1] + C[nz - 1] * y[nz - 2]
        diff = np.append(np.append(tmp0, tmp1), tmp2)
        diff = diff.reshape(nz, ni)

        if self.cfg.use_topflux:
            # Don't forget dz!!! -d phi/ dz
            ### the const flux has no contribution to the jacobian ###
            diff[-1] += atm.top_flux / dzi[-1]
        if self.cfg.use_botflux:
            ### the deposition term needs to be included in the jacobian!!!
            diff[0] += (atm.bot_flux - y[0] * atm.bot_vdep) / dzi[0]
        return diff

    def diffdf(self, y, atm):
        """
        Transport tendency from eddy diffusion, advection and molecular diffusion.

        As `diffdf_no_mol`, plus the molecular flux
        phi_i = -D_i [n d(n_i/n)/dz + n_i (m_i g / (N_A k_B T) - 1/H_p + alpha_i / T dT/dz)],
        with m_i the molar mass and alpha_i the thermal diffusion factor, evaluated on the
        interfaces. The term with g is the mean of n_i m_i g of the 2 layers of each interface,
        each with its own gravity, so that both layers see the same flux.

        Parameters
        ----------
        y : np.ndarray
            Number densities, shape (nz, ni) [cm-3].
        atm : store.AtmData
            Atmospheric structure.

        Returns
        -------
        np.ndarray
            Transport tendency -dphi/dz, shape (nz, ni) [cm-3 s-1].
        """

        nz = self.cfg.nz

        y = y.copy()

        # TEST condensation excluding non-gaseous species
        if self.cfg.non_gas_sp:
            ysum = np.sum(y[:, atm.gas_indx], axis=1)
        else:
            ysum = np.sum(y, axis=1)
        # TEST condensation excluding non-gaseous species

        dzi = atm.dzi.copy()
        Kzz = atm.Kzz.copy()
        vz = atm.vz.copy()
        Dzz = atm.Dzz.copy()
        alpha = atm.alpha.copy()
        Tco = atm.Tco
        ms = atm.ms.copy()
        Hp = atm.Hp.copy()
        g = atm.g
        Ti = atm.Ti
        Hpi = atm.Hpi

        # # define T_1/2 for the molecular diffusion
        # Ti = 0.5*(Tco + np.roll(Tco,-1))
        # Ti = Ti[:-1]
        # Hpi = 0.5*(Hp + np.roll(Hp,-1))
        # Hpi = Hpi[:-1]
        # # store Ti and Hpi
        # atm.Ti = Ti
        # atm.Hpi = Hpi

        A, B, C = np.zeros(nz), np.zeros(nz), np.zeros(nz)
        Ai, Bi, Ci = [np.zeros((nz, ni)) for i in range(3)]

        A[0] = -1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[0]
        B[0] = 1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[1]
        C[0] = 0
        A[nz - 1] = (
            -1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / 2.0
            / ysum[nz - 1]
        )
        B[nz - 1] = 0
        C[nz - 1] = (
            1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / 2.0
            / ysum[nz - 2]
        )

        # vertical adection (with closed B.C.)
        A[0] += -((vz[0] > 0) * vz[0]) / dzi[0]
        B[0] += -((vz[0] < 0) * vz[0]) / dzi[0]
        A[-1] += ((vz[-1] < 0) * vz[-1]) / dzi[-1]
        C[-1] += ((vz[-1] > 0) * vz[-1]) / dzi[-1]
        # vertical adection

        # shape of ni-long 1D array
        Ai[0] = -1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[
            0
        ] + 1.0 / (dzi[0]) * Dzz[0] / 2.0 * (
            -1.0 / Hpi[0]
            + ms * g[0] / (Navo * kb * Ti[0])
            + alpha / Ti[0] * (Tco[1] - Tco[0]) / dzi[0]
        )
        Bi[0] = 1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[
            1
        ] + 1.0 / (dzi[0]) * Dzz[0] / 2.0 * (
            -1.0 / Hpi[0]
            + ms * g[1] / (Navo * kb * Ti[0])
            + alpha / Ti[0] * (Tco[1] - Tco[0]) / dzi[0]
        )
        Ci[0] = 0
        Ai[nz - 1] = -1.0 / (dzi[-1]) * (Dzz[nz - 2] / dzi[-1]) * (
            ysum[nz - 1] + ysum[nz - 2]
        ) / 2.0 / ysum[nz - 1] - 1.0 / (dzi[-1]) * Dzz[-1] / 2.0 * (
            -1.0 / Hpi[-1]
            + ms * g[-1] / (Navo * kb * Ti[-1])
            + alpha / Ti[-1] * (Tco[-1] - Tco[-2]) / dzi[-1]
        )
        Bi[nz - 1] = 0
        Ci[nz - 1] = 1.0 / (dzi[-1]) * (Dzz[nz - 2] / dzi[-1]) * (
            ysum[nz - 1] + ysum[nz - 2]
        ) / 2.0 / ysum[nz - 2] - 1.0 / (dzi[-1]) * Dzz[-1] / 2.0 * (
            -1.0 / Hpi[-1]
            + ms * g[-2] / (Navo * kb * Ti[-1])
            + alpha / Ti[-1] * (Tco[-1] - Tco[-2]) / dzi[-1]
        )

        # interior layers j = 1..nz-2 at once; suffix _m: j-1, _p: j+1
        j, j_m, j_p = slice(1, nz - 1), slice(0, nz - 2), slice(2, nz)
        dz_ave = 0.5 * (dzi[j_m] + dzi[j])
        A[j] = (
            -1.0
            / dz_ave
            * (
                Kzz[j] / dzi[j] * (ysum[j_p] + ysum[j]) / 2.0
                + Kzz[j_m] / dzi[j_m] * (ysum[j] + ysum[j_m]) / 2.0
            )
            / ysum[j]
        )
        B[j] = 1.0 / dz_ave * Kzz[j] / dzi[j] * (ysum[j_p] + ysum[j]) / 2.0 / ysum[j_p]
        C[j] = 1.0 / dz_ave * Kzz[j_m] / dzi[j_m] * (ysum[j] + ysum[j_m]) / 2.0 / ysum[j_m]

        # vertical adection
        A[j] += -((vz[j] > 0) * vz[j] - (vz[j_m] < 0) * vz[j_m]) / dz_ave
        B[j] += -((vz[j] < 0) * vz[j]) / dz_ave
        C[j] += ((vz[j_m] > 0) * vz[j_m]) / dz_ave
        # vertical adection

        # per-layer quantities as columns, broadcasting over species
        dz_c, dzi_c, ysum_c = dz_ave[:, None], dzi[:, None], ysum[:, None]
        Hpi_c, Ti_c, g_c, Tco_c = Hpi[:, None], Ti[:, None], g[:, None], Tco[:, None]

        # Ai in the shape of nz*ni and Ai[j] in the shape of (nz-2)*ni
        Ai[j] = (
            -1.0
            / dz_c
            * (
                Dzz[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / 2.0
                + Dzz[j_m] / dzi_c[j_m] * (ysum_c[j] + ysum_c[j_m]) / 2.0
            )
            / ysum_c[j]
        )
        Bi[j] = 1.0 / dz_c * Dzz[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / 2.0 / ysum_c[j_p]
        Ci[j] = (
            1.0 / dz_c * Dzz[j_m] / dzi_c[j_m] * (ysum_c[j] + ysum_c[j_m]) / 2.0 / ysum_c[j_m]
        )

        Ai[j] += (
            1.0
            / (2.0 * dz_c)
            * (
                Dzz[j]
                * (
                    -1.0 / Hpi_c[j]
                    + ms * g_c[j] / (Navo * kb * Ti_c[j])
                    + alpha / Ti_c[j] * (Tco_c[j_p] - Tco_c[j]) / dzi_c[j]
                )
                - Dzz[j_m]
                * (
                    -1.0 / Hpi_c[j_m]
                    + ms * g_c[j] / (Navo * kb * Ti_c[j_m])
                    + alpha / Ti_c[j_m] * (Tco_c[j] - Tco_c[j_m]) / dzi_c[j_m]
                )
            )
        )  # /ysum[j]
        Bi[j] += (
            1.0
            / (2.0 * dz_c)
            * Dzz[j]
            * (
                -1.0 / Hpi_c[j]
                + ms * g_c[j_p] / (Navo * kb * Ti_c[j])
                + alpha / Ti_c[j] * (Tco_c[j_p] - Tco_c[j]) / dzi_c[j]
            )
        )
        Ci[j] += (
            -1.0
            / (2.0 * dz_c)
            * Dzz[j_m]
            * (
                -1.0 / Hpi_c[j_m]
                + ms * g_c[j_m] / (Navo * kb * Ti_c[j_m])
                + alpha / Ti_c[j_m] * (Tco_c[j] - Tco_c[j_m]) / dzi_c[j_m]
            )
        )

        tmp0 = (A[0] + Ai[0]) * y[0] + (B[0] + Bi[0]) * y[1]  # shape of ni-long 1D array
        tmp1 = np.ndarray.flatten(
            (
                np.vstack(A[1 : nz - 1]) * y[1 : (nz - 1)]
                + np.vstack(B[1 : nz - 1]) * y[1 + 1 : (nz - 1) + 1]
                + np.vstack(C[1 : nz - 1]) * y[1 - 1 : (nz - 1) - 1]
            )
        )
        tmp1 += np.ndarray.flatten(
            Ai[1 : nz - 1] * y[1 : (nz - 1)]
            + Bi[1 : nz - 1] * y[1 + 1 : (nz - 1) + 1]
            + Ci[1 : nz - 1] * y[1 - 1 : (nz - 1) - 1]
        )  # shape of (nz-2,ni)
        tmp2 = (A[nz - 1] + Ai[nz - 1]) * y[nz - 1] + (C[nz - 1] + Ci[nz - 1]) * y[nz - 2]
        diff = np.append(np.append(tmp0, tmp1), tmp2)
        diff = diff.reshape(nz, ni)

        if self.cfg.use_topflux:
            # Don't forget dz!!! -d phi/ dz
            ### the const flux has no contribution to the jacobian ###
            diff[-1] += atm.top_flux / dzi[-1]
        if self.cfg.use_botflux:
            ### the deposition term needs to be included in the jacobian!!!
            diff[0] += (atm.bot_flux - y[0] * atm.bot_vdep) / dzi[0]

        return diff

    def diffdf_settling(self, y, atm):
        """
        Transport tendency as `diffdf`, plus gravitational settling of particles.

        The non-gaseous species are advected with the settling velocity `atm.vs` (upwind).

        Parameters
        ----------
        y : np.ndarray
            Number densities, shape (nz, ni) [cm-3].
        atm : store.AtmData
            Atmospheric structure.

        Returns
        -------
        np.ndarray
            Transport tendency -dphi/dz, shape (nz, ni) [cm-3 s-1].
        """

        nz = self.cfg.nz

        y = y.copy()

        # TEST condensation excluding non-gaseous species
        if self.cfg.non_gas_sp:
            ysum = np.sum(y[:, atm.gas_indx], axis=1)
        else:
            ysum = np.sum(y, axis=1)
        # TEST condensation excluding non-gaseous species

        dzi = atm.dzi.copy()
        Kzz = atm.Kzz.copy()
        vz = atm.vz.copy()
        Dzz = atm.Dzz.copy()
        vs = atm.vs.copy()
        alpha = atm.alpha.copy()
        Tco = atm.Tco
        ms = atm.ms.copy()
        Hp = atm.Hp.copy()
        g = atm.g
        Ti = atm.Ti
        Hpi = atm.Hpi
        # # define T_1/2 for the molecular diffusion
        #         Ti = 0.5*(Tco + np.roll(Tco,-1))
        #         Ti = Ti[:-1]
        #         Hpi = 0.5*(Hp + np.roll(Hp,-1))
        #         Hpi = Hpi[:-1]
        #         # store Ti and Hpi
        #         atm.Ti = Ti
        #         atm.Hpi = Hpi

        A, B, C = np.zeros(nz), np.zeros(nz), np.zeros(nz)
        Ai, Bi, Ci = [np.zeros((nz, ni)) for i in range(3)]

        A[0] = -1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[0]
        B[0] = 1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[1]
        C[0] = 0
        A[nz - 1] = (
            -1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / 2.0
            / ysum[nz - 1]
        )
        B[nz - 1] = 0
        C[nz - 1] = (
            1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / 2.0
            / ysum[nz - 2]
        )

        # vertical adection (with closed B.C.)
        A[0] += -((vz[0] > 0) * vz[0]) / dzi[0]
        B[0] += -((vz[0] < 0) * vz[0]) / dzi[0]
        A[-1] += ((vz[-1] < 0) * vz[-1]) / dzi[-1]
        C[-1] += ((vz[-1] > 0) * vz[-1]) / dzi[-1]
        # vertical adection

        # shape of ni-long 1D array
        # Including the settling velocity of the particles
        Ai[0] = (
            -1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[0]
            + 1.0
            / (dzi[0])
            * Dzz[0]
            / 2.0
            * (
                -1.0 / Hpi[0]
                + ms * g[0] / (Navo * kb * Ti[0])
                + alpha / Ti[0] * (Tco[1] - Tco[0]) / dzi[0]
            )
            - ((vs[0] > 0) * vs[0]) / dzi[0]
        )
        Bi[0] = (
            1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[1]
            + 1.0
            / (dzi[0])
            * Dzz[0]
            / 2.0
            * (
                -1.0 / Hpi[0]
                + ms * g[1] / (Navo * kb * Ti[0])
                + alpha / Ti[0] * (Tco[1] - Tco[0]) / dzi[0]
            )
            - ((vs[0] < 0) * vs[0]) / dzi[0]
        )
        # Ci[0] = 0
        Ai[nz - 1] = (
            -1.0
            / (dzi[-1])
            * (Dzz[nz - 2] / dzi[-1])
            * (ysum[nz - 1] + ysum[nz - 2])
            / 2.0
            / ysum[nz - 1]
            - 1.0
            / (dzi[-1])
            * Dzz[-1]
            / 2.0
            * (
                -1.0 / Hpi[-1]
                + ms * g[-1] / (Navo * kb * Ti[-1])
                + alpha / Ti[-1] * (Tco[-1] - Tco[-2]) / dzi[-1]
            )
            + ((vs[-1] < 0) * vs[-1]) / dzi[-1]
        )
        # Bi[nz-1] = 0
        Ci[nz - 1] = (
            1.0
            / (dzi[-1])
            * (Dzz[nz - 2] / dzi[-1])
            * (ysum[nz - 1] + ysum[nz - 2])
            / 2.0
            / ysum[nz - 2]
            - 1.0
            / (dzi[-1])
            * Dzz[-1]
            / 2.0
            * (
                -1.0 / Hpi[-1]
                + ms * g[-2] / (Navo * kb * Ti[-1])
                + alpha / Ti[-1] * (Tco[-1] - Tco[-2]) / dzi[-1]
            )
            + ((vs[-1] > 0) * vs[-1]) / dzi[-1]
        )

        # interior layers j = 1..nz-2 at once; suffix _m: j-1, _p: j+1
        j, j_m, j_p = slice(1, nz - 1), slice(0, nz - 2), slice(2, nz)
        dz_ave = 0.5 * (dzi[j_m] + dzi[j])
        A[j] = (
            -1.0
            / dz_ave
            * (
                Kzz[j] / dzi[j] * (ysum[j_p] + ysum[j]) / 2.0
                + Kzz[j_m] / dzi[j_m] * (ysum[j] + ysum[j_m]) / 2.0
            )
            / ysum[j]
        )
        B[j] = 1.0 / dz_ave * Kzz[j] / dzi[j] * (ysum[j_p] + ysum[j]) / 2.0 / ysum[j_p]
        C[j] = 1.0 / dz_ave * Kzz[j_m] / dzi[j_m] * (ysum[j] + ysum[j_m]) / 2.0 / ysum[j_m]

        # vertical adection
        A[j] += -((vz[j] > 0) * vz[j] - (vz[j_m] < 0) * vz[j_m]) / dz_ave
        B[j] += -((vz[j] < 0) * vz[j]) / dz_ave
        C[j] += ((vz[j_m] > 0) * vz[j_m]) / dz_ave
        # vertical adection

        # per-layer quantities as columns, broadcasting over species
        dz_c, dzi_c, ysum_c = dz_ave[:, None], dzi[:, None], ysum[:, None]
        Hpi_c, Ti_c, g_c, Tco_c = Hpi[:, None], Ti[:, None], g[:, None], Tco[:, None]

        # Ai in the shape of nz*ni and Ai[j] in the shape of (nz-2)*ni
        # Including the settling velocity of the particles
        Ai[j] = (
            -1.0
            / dz_c
            * (
                Dzz[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / 2.0
                + Dzz[j_m] / dzi_c[j_m] * (ysum_c[j] + ysum_c[j_m]) / 2.0
            )
            / ysum_c[j]
            - ((vs[j] > 0) * vs[j] - (vs[j_m] < 0) * vs[j_m]) / dz_c
        )
        Bi[j] = (
            1.0 / dz_c * Dzz[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / 2.0 / ysum_c[j_p]
            - ((vs[j] < 0) * vs[j]) / dz_c
        )
        Ci[j] = (
            1.0 / dz_c * Dzz[j_m] / dzi_c[j_m] * (ysum_c[j] + ysum_c[j_m]) / 2.0 / ysum_c[j_m]
            + ((vs[j_m] > 0) * vs[j_m]) / dz_c
        )

        Ai[j] += (
            1.0
            / (2.0 * dz_c)
            * (
                Dzz[j]
                * (
                    -1.0 / Hpi_c[j]
                    + ms * g_c[j] / (Navo * kb * Ti_c[j])
                    + alpha / Ti_c[j] * (Tco_c[j_p] - Tco_c[j]) / dzi_c[j]
                )
                - Dzz[j_m]
                * (
                    -1.0 / Hpi_c[j_m]
                    + ms * g_c[j] / (Navo * kb * Ti_c[j_m])
                    + alpha / Ti_c[j_m] * (Tco_c[j] - Tco_c[j_m]) / dzi_c[j_m]
                )
            )
        )  # /ysum[j]
        Bi[j] += (
            1.0
            / (2.0 * dz_c)
            * Dzz[j]
            * (
                -1.0 / Hpi_c[j]
                + ms * g_c[j_p] / (Navo * kb * Ti_c[j])
                + alpha / Ti_c[j] * (Tco_c[j_p] - Tco_c[j]) / dzi_c[j]
            )
        )
        Ci[j] += (
            -1.0
            / (2.0 * dz_c)
            * Dzz[j_m]
            * (
                -1.0 / Hpi_c[j_m]
                + ms * g_c[j_m] / (Navo * kb * Ti_c[j_m])
                + alpha / Ti_c[j_m] * (Tco_c[j] - Tco_c[j_m]) / dzi_c[j_m]
            )
        )

        tmp0 = (A[0] + Ai[0]) * y[0] + (B[0] + Bi[0]) * y[1]  # shape of ni-long 1D array
        tmp1 = np.ndarray.flatten(
            (
                np.vstack(A[1 : nz - 1]) * y[1 : (nz - 1)]
                + np.vstack(B[1 : nz - 1]) * y[1 + 1 : (nz - 1) + 1]
                + np.vstack(C[1 : nz - 1]) * y[1 - 1 : (nz - 1) - 1]
            )
        )
        tmp1 += np.ndarray.flatten(
            Ai[1 : nz - 1] * y[1 : (nz - 1)]
            + Bi[1 : nz - 1] * y[1 + 1 : (nz - 1) + 1]
            + Ci[1 : nz - 1] * y[1 - 1 : (nz - 1) - 1]
        )  # shape of (nz-2,ni)
        tmp2 = (A[nz - 1] + Ai[nz - 1]) * y[nz - 1] + (C[nz - 1] + Ci[nz - 1]) * y[nz - 2]
        diff = np.append(np.append(tmp0, tmp1), tmp2)
        diff = diff.reshape(nz, ni)

        if self.cfg.use_topflux:
            # Don't forget dz!!! -d phi/ dz
            ### the const flux has no contribution to the jacobian ###
            diff[-1] += atm.top_flux / dzi[-1]
        if self.cfg.use_botflux:
            ### the deposition term needs to be included in the jacobian!!!
            diff[0] += (atm.bot_flux - y[0] * atm.bot_vdep) / dzi[0]

        return diff

    def diffdf_settling_vm(self, y, atm):
        """
        Transport tendency with settling and the advective part of molecular diffusion as `vm`.

        As `diffdf_settling`, but the non-gradient part of the molecular flux is an upwind
        advection with the velocity `atm.vm`. Selected only with `Config.use_vm_mol`, which
        `Integration` rejects.

        Parameters
        ----------
        y : np.ndarray
            Number densities, shape (nz, ni) [cm-3].
        atm : store.AtmData
            Atmospheric structure.

        Returns
        -------
        np.ndarray
            Transport tendency -dphi/dz, shape (nz, ni) [cm-3 s-1].
        """

        nz = self.cfg.nz
        y = y.copy()

        if self.cfg.non_gas_sp:
            ysum = np.sum(y[:, atm.gas_indx], axis=1)
        else:
            ysum = np.sum(y, axis=1)

        dzi = atm.dzi.copy()
        Kzz = atm.Kzz.copy()
        vz = atm.vz.copy()
        Dzz = atm.Dzz.copy()
        vs = atm.vs.copy()
        alpha = atm.alpha.copy()
        Tco = atm.Tco.copy()
        ms = atm.ms.copy()
        Hp = atm.Hp.copy()
        g = atm.g
        Ti = atm.Ti
        Hpi = atm.Hpi

        vm = atm.vm
        # shape: nz x ni
        # vm defined in build.py
        # vm = - Dzz_cen * ( ms[np.newaxis,:]*g[:,np.newaxis]/(Navo*kb*Tco[:,np.newaxis]) - 1./Hp[:,np.newaxis] +  alpha/Tco[:,np.newaxis]*(delta_T[:,np.newaxis])/dz[:,np.newaxis]  )

        A, B, C = np.zeros(nz), np.zeros(nz), np.zeros(nz)
        Ai, Bi, Ci = [np.zeros((nz, ni)) for i in range(3)]

        A[0] = -1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[0]
        B[0] = 1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[1]
        C[0] = 0
        A[nz - 1] = (
            -1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / 2.0
            / ysum[nz - 1]
        )
        B[nz - 1] = 0
        C[nz - 1] = (
            1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / 2.0
            / ysum[nz - 2]
        )

        # vertical adection (with closed B.C.)
        A[0] += -((vz[0] > 0) * vz[0]) / dzi[0]
        B[0] += -((vz[0] < 0) * vz[0]) / dzi[0]
        A[-1] += ((vz[-1] < 0) * vz[-1]) / dzi[-1]
        C[-1] += ((vz[-1] > 0) * vz[-1]) / dzi[-1]
        # vertical adection

        # shape of ni-long 1D array
        # Including the settling velocity of the particles and the advective component of molecular diffusion
        Ai[0] = (
            -1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[0]
            - ((vs[0] > 0) * vs[0]) / dzi[0]
        )
        Bi[0] = (
            1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / 2.0 / ysum[1]
            - ((vs[0] < 0) * vs[0]) / dzi[0]
        )
        # Ci[0] = 0
        Ai[nz - 1] = (
            -1.0
            / (dzi[-1])
            * (Dzz[nz - 2] / dzi[-1])
            * (ysum[nz - 1] + ysum[nz - 2])
            / 2.0
            / ysum[nz - 1]
            + ((vm[-1] < 0) * vm[-1]) / dzi[-1]
            + ((vs[-1] < 0) * vs[-1]) / dzi[-1]
        )
        # Bi[nz-1] = 0
        Ci[nz - 1] = (
            1.0
            / (dzi[-1])
            * (Dzz[nz - 2] / dzi[-1])
            * (ysum[nz - 1] + ysum[nz - 2])
            / 2.0
            / ysum[nz - 2]
            + ((vm[-1] > 0) * vm[-1]) / dzi[-1]
            + ((vs[-1] > 0) * vs[-1]) / dzi[-1]
        )

        for j in range(1, nz - 1):
            dz_ave = 0.5 * (dzi[j - 1] + dzi[j])
            A[j] = (
                -1.0
                / dz_ave
                * (
                    Kzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / 2.0
                    + Kzz[j - 1] / dzi[j - 1] * (ysum[j] + ysum[j - 1]) / 2.0
                )
                / ysum[j]
            )
            B[j] = 1.0 / dz_ave * Kzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / 2.0 / ysum[j + 1]
            C[j] = (
                1.0
                / dz_ave
                * Kzz[j - 1]
                / dzi[j - 1]
                * (ysum[j] + ysum[j - 1])
                / 2.0
                / ysum[j - 1]
            )

            # vertical adection
            A[j] += -((vz[j] > 0) * vz[j] - (vz[j - 1] < 0) * vz[j - 1]) / dz_ave
            B[j] += -((vz[j] < 0) * vz[j]) / dz_ave
            C[j] += ((vz[j - 1] > 0) * vz[j - 1]) / dz_ave
            # vertical adection

            # Ai in the shape of nz*ni and Ai[j] in the shape of ni
            # Including the settling velocity of the particles

            # diffusion component
            Ai[j] = (
                -1.0
                / dz_ave
                * (
                    Dzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / 2.0
                    + Dzz[j - 1] / dzi[j - 1] * (ysum[j] + ysum[j - 1]) / 2.0
                )
                / ysum[j]
            )
            Bi[j] = 1.0 / dz_ave * Dzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / 2.0 / ysum[j + 1]
            Ci[j] = (
                1.0
                / dz_ave
                * Dzz[j - 1]
                / dzi[j - 1]
                * (ysum[j] + ysum[j - 1])
                / 2.0
                / ysum[j - 1]
            )
            # diffusion component

            # advective component using upwind (inc. from Dzz and from vs)
            Ai[j] += (
                -((vm[j] > 0) * vm[j] - (vm[j - 1] < 0) * vm[j - 1]) / dz_ave
                - ((vs[j] > 0) * vs[j] - (vs[j - 1] < 0) * vs[j - 1]) / dz_ave
            )
            Bi[j] += -((vm[j] < 0) * vm[j]) / dz_ave - ((vs[j] < 0) * vs[j]) / dz_ave
            Ci[j] += (
                +((vm[j - 1] > 0) * vm[j - 1]) / dz_ave + ((vs[j - 1] > 0) * vs[j - 1]) / dz_ave
            )
            # advective component using upwind

        tmp0 = (A[0] + Ai[0]) * y[0] + (B[0] + Bi[0]) * y[1]  # shape of ni-long 1D array
        tmp1 = np.ndarray.flatten(
            (
                np.vstack(A[1 : nz - 1]) * y[1 : (nz - 1)]
                + np.vstack(B[1 : nz - 1]) * y[1 + 1 : (nz - 1) + 1]
                + np.vstack(C[1 : nz - 1]) * y[1 - 1 : (nz - 1) - 1]
            )
        )
        tmp1 += np.ndarray.flatten(
            Ai[1 : nz - 1] * y[1 : (nz - 1)]
            + Bi[1 : nz - 1] * y[1 + 1 : (nz - 1) + 1]
            + Ci[1 : nz - 1] * y[1 - 1 : (nz - 1) - 1]
        )  # shape of (nz-2,ni)
        tmp2 = (A[nz - 1] + Ai[nz - 1]) * y[nz - 1] + (C[nz - 1] + Ci[nz - 1]) * y[nz - 2]
        diff = np.append(np.append(tmp0, tmp1), tmp2)
        diff = diff.reshape(nz, ni)

        if self.cfg.use_topflux:
            # Don't forget dz!!! -d phi/ dz
            ### the const flux has no contribution to the jacobian ###
            diff[-1] += atm.top_flux / dzi[-1]
        if self.cfg.use_botflux:
            ### the deposition term needs to be included in the jacobian!!!
            diff[0] += (atm.bot_flux - y[0] * atm.bot_vdep) / dzi[0]

        return diff

    def jac_tot(self, var, atm):
        """
        Jacobian J of chemistry plus transport, with molecular diffusion.

        Not called by the current code; the solver builds 1/(r h) I - J directly with
        `lhs_jac_tot`. It no longer runs: it calls the generated `symjac` without `nz`, which
        raises TypeError.

        Parameters
        ----------
        var : store.Variables
            Reads `y` [cm-3] and `k`.
        atm : store.AtmData
            Atmospheric structure.

        Returns
        -------
        np.ndarray
            Shape (nz ni, nz ni).
        """

        nz = self.cfg.nz
        y = var.y.copy()

        # TEST condensation excluding non-gaseous species
        if self.cfg.non_gas_sp:
            ysum = np.sum(y[:, atm.gas_indx], axis=1)
        else:
            ysum = np.sum(y, axis=1)
        # TEST condensation excluding non-gaseous species
        dzi = atm.dzi.copy()
        Kzz = atm.Kzz.copy()
        Dzz = atm.Dzz.copy()
        vz = atm.vz.copy()
        alpha = atm.alpha.copy()
        Tco = atm.Tco
        mu, ms = atm.mu.copy(), atm.ms.copy()
        g = atm.g

        # define T_1/2 for the molecular diffusion
        # Ti = 0.5*(Tco + np.roll(Tco,-1))
        # Ti = Ti[:-1]

        Ti = atm.Ti.copy()
        Hpi = atm.Hpi.copy()

        dfdy = achemjac(y, atm.M, var.k)
        j_indx = []

        for j in range(nz):
            j_indx.append(np.arange(j * ni, j * ni + ni))

        for j in range(1, nz - 1):
            # excluding the buttom and the top cell
            # at j level consists of ni species
            dz_ave = 0.5 * (dzi[j - 1] + dzi[j])
            dfdy[j_indx[j], j_indx[j]] += (
                -1.0
                / dz_ave
                * (
                    Kzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / 2.0
                    + Kzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / 2.0
                )
                / ysum[j]
                - ((vz[j] > 0) * vz[j] - (vz[j - 1] < 0) * vz[j - 1]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j + 1]] += (
                1.0 / dz_ave * (Kzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / (2.0 * ysum[j + 1]))
                - ((vz[j] < 0) * vz[j]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j - 1]] += (
                1.0
                / dz_ave
                * (Kzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / (2.0 * ysum[j - 1]))
                + ((vz[j - 1] > 0) * vz[j - 1]) / dz_ave
            )

            # [j_indx[j], j_indx[j]] has size ni*ni
            dfdy[j_indx[j], j_indx[j]] += -1.0 / dz_ave * (
                Dzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / 2.0
                + Dzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / 2.0
            ) / ysum[j] + 1.0 / (2.0 * dz_ave) * (
                Dzz[j]
                * (
                    -1.0 / Hpi[j]
                    + ms * g[j] / (Navo * kb * Ti[j])
                    + alpha / Ti[j] * (Tco[j + 1] - Tco[j]) / dzi[j]
                )
                - Dzz[j - 1]
                * (
                    -1.0 / Hpi[j - 1]
                    + ms * g[j] / (Navo * kb * Ti[j - 1])
                    + alpha / Ti[j - 1] * (Tco[j] - Tco[j - 1]) / dzi[j - 1]
                )
            )
            dfdy[j_indx[j], j_indx[j + 1]] += 1.0 / dz_ave * (
                Dzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / (2.0 * ysum[j + 1])
            ) + 1.0 / (2.0 * dz_ave) * Dzz[j] * (
                -1.0 / Hpi[j]
                + ms * g[j + 1] / (Navo * kb * Ti[j])
                + alpha / Ti[j] * (Tco[j + 1] - Tco[j]) / dzi[j]
            )
            dfdy[j_indx[j], j_indx[j - 1]] += 1.0 / dz_ave * (
                Dzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / (2.0 * ysum[j - 1])
            ) - 1.0 / (2.0 * dz_ave) * Dzz[j - 1] * (
                -1.0 / Hpi[j - 1]
                + ms * g[j - 1] / (Navo * kb * Ti[j - 1])
                + alpha / Ti[j - 1] * (Tco[j] - Tco[j - 1]) / dzi[j - 1]
            )

        dfdy[j_indx[0], j_indx[0]] += (
            -1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[0])
            - ((vz[0] > 0) * vz[0]) / dzi[0]
        )
        dfdy[j_indx[0], j_indx[0]] += -1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (
            ysum[1] + ysum[0]
        ) / (2.0 * ysum[0]) + 1.0 / (dzi[0]) * Dzz[0] / 2.0 * (
            -1.0 / Hpi[0]
            + ms * g[0] / (Navo * kb * Ti[0])
            + alpha / Ti[0] * (Tco[1] - Tco[0]) / dzi[0]
        )
        # deposition velocity
        if self.cfg.use_botflux:
            dfdy[j_indx[0], j_indx[0]] += -1.0 * atm.bot_vdep / dzi[0]

        dfdy[j_indx[0], j_indx[1]] += (
            1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[1])
            - ((vz[0] < 0) * vz[0]) / dzi[0]
        )
        dfdy[j_indx[0], j_indx[1]] += 1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (
            ysum[1] + ysum[0]
        ) / (2.0 * ysum[1]) + 1.0 / (dzi[0]) * Dzz[0] / 2.0 * (
            -1.0 / Hpi[0]
            + ms * g[1] / (Navo * kb * Ti[0])
            + alpha / Ti[0] * (Tco[1] - Tco[0]) / dzi[0]
        )

        dfdy[j_indx[nz - 1], j_indx[nz - 1]] += (
            -1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[nz - 1])
            + ((vz[-1] < 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[nz - 1]] += -1.0 / (dzi[nz - 2]) * (
            Dzz[nz - 2] / dzi[nz - 2]
        ) * (ysum[nz - 1] + ysum[nz - 2]) / (2.0 * ysum[nz - 1]) - 1.0 / (dzi[-1]) * Dzz[
            -1
        ] / 2.0 * (
            -1.0 / Hpi[-1]
            + ms * g[-1] / (Navo * kb * Ti[-1])
            + alpha / Ti[-1] * (Tco[-1] - Tco[-2]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] += (
            1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[(nz - 1) - 1])
            + ((vz[-1] > 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] += 1.0 / (dzi[nz - 2]) * (
            Dzz[nz - 2] / dzi[nz - 2]
        ) * (ysum[nz - 1] + ysum[nz - 2]) / (2.0 * ysum[(nz - 1) - 1]) - 1.0 / (dzi[-1]) * Dzz[
            -1
        ] / 2.0 * (
            -1.0 / Hpi[-1]
            + ms * g[-2] / (Navo * kb * Ti[-1])
            + alpha / Ti[-1] * (Tco[-1] - Tco[-2]) / dzi[-1]
        )

        return dfdy

    def lhs_jac_tot(self, var, atm):
        """
        Rosenbrock matrix 1/(r h) I - J for chemistry, eddy and molecular diffusion.

        Matches `diffdf`, including the deposition term `bot_vdep`.

        Parameters
        ----------
        var : store.Variables
            Reads `y` [cm-3], `k` and `dt` [s].
        atm : store.AtmData
            Atmospheric structure.

        Returns
        -------
        np.ndarray
            Shape (nz ni, nz ni).
        """

        nz = self.cfg.nz

        y = var.y.copy()
        # TEST condensation excluding non-gaseous species
        if self.cfg.use_condense:
            ysum = np.sum(y[:, atm.gas_indx], axis=1)
            # ysum = np.sum(y, axis=1)
        else:
            ysum = np.sum(y, axis=1)
        # TEST condensation excluding non-gaseous species
        dzi = atm.dzi.copy()
        Kzz = atm.Kzz.copy()
        Dzz = atm.Dzz.copy()
        vz = atm.vz.copy()
        alpha = atm.alpha.copy()
        Tco = atm.Tco
        mu, ms = atm.mu.copy(), atm.ms.copy()
        g = atm.g

        Ti = atm.Ti.copy()
        Hpi = atm.Hpi.copy()

        # c0 = 1./(r*h) where r = 1. + 1./2.**0.5
        r = 1.0 + 1.0 / 2.0**0.5
        c0 = 1.0 / (r * var.dt)
        dfdy = neg_achemjac(y, atm.M, var.k, self.cfg.nz)
        np.fill_diagonal(dfdy, c0 + np.diag(dfdy))
        j_indx = []

        for j in range(nz):
            j_indx.append(np.arange(j * ni, j * ni + ni))

        # interior layers j = 1..nz-2 at once; suffix _m: j-1, _p: j+1. Per-layer
        # quantities are columns that broadcast over species
        j, j_m, j_p = slice(1, nz - 1), slice(0, nz - 2), slice(2, nz)
        dz_c = (0.5 * (dzi[j_m] + dzi[j]))[:, None]
        dzi_c, ysum_c, Kzz_c, vz_c = dzi[:, None], ysum[:, None], Kzz[:, None], vz[:, None]
        Hpi_c, Ti_c, g_c, Tco_c = Hpi[:, None], Ti[:, None], g[:, None], Tco[:, None]

        self.sub_interior(
            dfdy,
            0,
            -1.0
            / dz_c
            * (
                Kzz_c[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / 2.0
                + Kzz_c[j_m] / dzi_c[j_m] * (ysum_c[j_m] + ysum_c[j]) / 2.0
            )
            / ysum_c[j]
            - ((vz_c[j] > 0) * vz_c[j] - (vz_c[j_m] < 0) * vz_c[j_m]) / dz_c,
        )
        self.sub_interior(
            dfdy,
            ni,
            1.0 / dz_c * (Kzz_c[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / (2.0 * ysum_c[j_p]))
            - ((vz_c[j] < 0) * vz_c[j]) / dz_c,
        )
        self.sub_interior(
            dfdy,
            -ni,
            1.0
            / dz_c
            * (Kzz_c[j_m] / dzi_c[j_m] * (ysum_c[j_m] + ysum_c[j]) / (2.0 * ysum_c[j_m]))
            + ((vz_c[j_m] > 0) * vz_c[j_m]) / dz_c,
        )

        # [j_indx[j], j_indx[j]] has size ni*ni
        self.sub_interior(
            dfdy,
            0,
            -1.0
            / dz_c
            * (
                Dzz[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / 2.0
                + Dzz[j_m] / dzi_c[j_m] * (ysum_c[j_m] + ysum_c[j]) / 2.0
            )
            / ysum_c[j]
            + 1.0
            / (2.0 * dz_c)
            * (
                Dzz[j]
                * (
                    -1.0 / Hpi_c[j]
                    + ms * g_c[j] / (Navo * kb * Ti_c[j])
                    + alpha / Ti_c[j] * (Tco_c[j_p] - Tco_c[j]) / dzi_c[j]
                )
                - Dzz[j_m]
                * (
                    -1.0 / Hpi_c[j_m]
                    + ms * g_c[j] / (Navo * kb * Ti_c[j_m])
                    + alpha / Ti_c[j_m] * (Tco_c[j] - Tco_c[j_m]) / dzi_c[j_m]
                )
            ),
        )
        self.sub_interior(
            dfdy,
            ni,
            1.0 / dz_c * (Dzz[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / (2.0 * ysum_c[j_p]))
            + 1.0
            / (2.0 * dz_c)
            * Dzz[j]
            * (
                -1.0 / Hpi_c[j]
                + ms * g_c[j_p] / (Navo * kb * Ti_c[j])
                + alpha / Ti_c[j] * (Tco_c[j_p] - Tco_c[j]) / dzi_c[j]
            ),
        )
        self.sub_interior(
            dfdy,
            -ni,
            1.0
            / dz_c
            * (Dzz[j_m] / dzi_c[j_m] * (ysum_c[j_m] + ysum_c[j]) / (2.0 * ysum_c[j_m]))
            - 1.0
            / (2.0 * dz_c)
            * Dzz[j_m]
            * (
                -1.0 / Hpi_c[j_m]
                + ms * g_c[j_m] / (Navo * kb * Ti_c[j_m])
                + alpha / Ti_c[j_m] * (Tco_c[j] - Tco_c[j_m]) / dzi_c[j_m]
            ),
        )

        dfdy[j_indx[0], j_indx[0]] -= (
            -1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[0])
            - ((vz[0] > 0) * vz[0]) / dzi[0]
        )
        dfdy[j_indx[0], j_indx[0]] -= -1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (
            ysum[1] + ysum[0]
        ) / (2.0 * ysum[0]) + 1.0 / (dzi[0]) * Dzz[0] / 2.0 * (
            -1.0 / Hpi[0]
            + ms * g[0] / (Navo * kb * Ti[0])
            + alpha / Ti[0] * (Tco[1] - Tco[0]) / dzi[0]
        )
        # deposition velocity
        if self.cfg.use_botflux:
            dfdy[j_indx[0], j_indx[0]] -= -1.0 * atm.bot_vdep / dzi[0]

        dfdy[j_indx[0], j_indx[1]] -= (
            1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[1])
            - ((vz[0] < 0) * vz[0]) / dzi[0]
        )
        dfdy[j_indx[0], j_indx[1]] -= 1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (
            ysum[1] + ysum[0]
        ) / (2.0 * ysum[1]) + 1.0 / (dzi[0]) * Dzz[0] / 2.0 * (
            -1.0 / Hpi[0]
            + ms * g[1] / (Navo * kb * Ti[0])
            + alpha / Ti[0] * (Tco[1] - Tco[0]) / dzi[0]
        )

        dfdy[j_indx[nz - 1], j_indx[nz - 1]] -= (
            -1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[nz - 1])
            + ((vz[-1] < 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[nz - 1]] -= -1.0 / (dzi[nz - 2]) * (
            Dzz[nz - 2] / dzi[nz - 2]
        ) * (ysum[nz - 1] + ysum[nz - 2]) / (2.0 * ysum[nz - 1]) - 1.0 / (dzi[-1]) * Dzz[
            -1
        ] / 2.0 * (
            -1.0 / Hpi[-1]
            + ms * g[-1] / (Navo * kb * Ti[-1])
            + alpha / Ti[-1] * (Tco[-1] - Tco[-2]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] -= (
            1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[(nz - 1) - 1])
            + ((vz[-1] > 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] -= 1.0 / (dzi[nz - 2]) * (
            Dzz[nz - 2] / dzi[nz - 2]
        ) * (ysum[nz - 1] + ysum[nz - 2]) / (2.0 * ysum[(nz - 1) - 1]) - 1.0 / (dzi[-1]) * Dzz[
            -1
        ] / 2.0 * (
            -1.0 / Hpi[-1]
            + ms * g[-2] / (Navo * kb * Ti[-1])
            + alpha / Ti[-1] * (Tco[-1] - Tco[-2]) / dzi[-1]
        )

        return dfdy

    def lhs_jac_tot_vm(self, var, atm):
        """
        Rosenbrock matrix as `lhs_jac_tot`, with the molecular advection velocity `atm.vm`.

        Not called by the current code: only `Config.use_vm_mol` selects it, and
        `Integration` rejects that setting. It no longer runs: it calls the generated
        `neg_symjac` without `nz`, which raises TypeError.

        Parameters
        ----------
        var : store.Variables
            Reads `y` [cm-3], `k` and `dt` [s].
        atm : store.AtmData
            Atmospheric structure.

        Returns
        -------
        np.ndarray
            Shape (nz ni, nz ni).
        """
        y = var.y.copy()
        nz = self.cfg.nz

        # TEST condensation excluding non-gaseous species
        if self.cfg.use_condense:
            ysum = np.sum(y[:, atm.gas_indx], axis=1)
            # ysum = np.sum(y, axis=1)
        else:
            ysum = np.sum(y, axis=1)
        # TEST condensation excluding non-gaseous species
        dzi = atm.dzi.copy()
        Kzz = atm.Kzz.copy()
        Dzz = atm.Dzz.copy()
        vz = atm.vz.copy()
        alpha = atm.alpha.copy()
        Tco = atm.Tco.copy()
        mu, ms = atm.mu.copy(), atm.ms.copy()
        g = atm.g
        vm = atm.vm

        Ti = atm.Ti.copy()
        Hpi = atm.Hpi.copy()

        # c0 = 1./(r*h) where r = 1. + 1./2.**0.5
        r = 1.0 + 1.0 / 2.0**0.5
        c0 = 1.0 / (r * var.dt)
        dfdy = neg_achemjac(y, atm.M, var.k)
        np.fill_diagonal(dfdy, c0 + np.diag(dfdy))
        j_indx = []

        for j in range(nz):
            j_indx.append(np.arange(j * ni, j * ni + ni))

        for j in range(1, nz - 1):
            # excluding the buttom and the top cell
            # at j level consists of ni species
            dz_ave = 0.5 * (dzi[j - 1] + dzi[j])
            dfdy[j_indx[j], j_indx[j]] -= (
                -1.0
                / dz_ave
                * (
                    Kzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / 2.0
                    + Kzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / 2.0
                )
                / ysum[j]
                - ((vz[j] > 0) * vz[j] - (vz[j - 1] < 0) * vz[j - 1]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j + 1]] -= (
                1.0 / dz_ave * (Kzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / (2.0 * ysum[j + 1]))
                - ((vz[j] < 0) * vz[j]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j - 1]] -= (
                1.0
                / dz_ave
                * (Kzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / (2.0 * ysum[j - 1]))
                + ((vz[j - 1] > 0) * vz[j - 1]) / dz_ave
            )

            # [j_indx[j], j_indx[j]] has size ni*ni
            dfdy[j_indx[j], j_indx[j]] -= (
                -1.0
                / dz_ave
                * (
                    Dzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / 2.0
                    + Dzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / 2.0
                )
                / ysum[j]
                - ((vm[j] > 0) * vm[j] - (vm[j - 1] < 0) * vm[j - 1]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j + 1]] -= (
                1.0 / dz_ave * (Dzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / (2.0 * ysum[j + 1]))
                - ((vm[j] < 0) * vm[j]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j - 1]] -= (
                1.0
                / dz_ave
                * (Dzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / (2.0 * ysum[j - 1]))
                + ((vm[j - 1] > 0) * vm[j - 1]) / dz_ave
            )

        dfdy[j_indx[0], j_indx[0]] -= (
            -1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[0])
            - ((vz[0] > 0) * vz[0]) / dzi[0]
        )
        dfdy[j_indx[0], j_indx[0]] -= (
            -1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[0])
            - ((vm[0] > 0) * vm[0]) / dzi[0]
        )
        # deposition velocity
        if self.cfg.use_botflux:
            dfdy[j_indx[0], j_indx[0]] -= -1.0 * atm.bot_vdep / dzi[0]
        # diffusion-limited escape
        if self.cfg.diff_esc:  # not empty list
            diff_lim = np.zeros(ni)
            for sp in self.cfg.diff_esc:
                if y[-1, species.index(sp)] > 0:
                    diff_lim[species.index(sp)] += (
                        atm.top_flux[species.index(sp)] / y[-1, species.index(sp)]
                    )
            dfdy[j_indx[-1], j_indx[-1]] -= diff_lim  # negative

        dfdy[j_indx[0], j_indx[1]] -= (
            1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[1])
            - ((vz[0] < 0) * vz[0]) / dzi[0]
        )
        dfdy[j_indx[0], j_indx[1]] -= (
            1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[1])
            - ((vm[0] < 0) * vm[0]) / dzi[0]
        )

        dfdy[j_indx[nz - 1], j_indx[nz - 1]] -= (
            -1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[nz - 1])
            + ((vz[-1] < 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[nz - 1]] -= (
            -1.0
            / (dzi[nz - 2])
            * (Dzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / (2.0 * ysum[nz - 1])
            + ((vm[-1] < 0) * vm[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] -= (
            1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[(nz - 1) - 1])
            + ((vz[-1] > 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] -= (
            1.0
            / (dzi[nz - 2])
            * (Dzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / (2.0 * ysum[(nz - 1) - 1])
            + ((vm[-1] > 0) * vm[-1]) / dzi[-1]
        )

        return dfdy

    def lhs_jac_no_mol(self, var, atm):
        """
        Rosenbrock matrix 1/(r h) I - J for chemistry and eddy diffusion only.

        Matches `diffdf_no_mol`.

        Parameters
        ----------
        var : store.Variables
            Reads `y` [cm-3], `k` and `dt` [s].
        atm : store.AtmData
            Atmospheric structure.

        Returns
        -------
        np.ndarray
            Shape (nz ni, nz ni).
        """

        nz = self.cfg.nz

        y = var.y.copy()
        # TEST condensation excluding non-gaseous species
        if self.cfg.non_gas_sp:
            ysum = np.sum(y[:, atm.gas_indx], axis=1)
        else:
            ysum = np.sum(y, axis=1)
        # TEST condensation excluding non-gaseous species
        dzi = atm.dzi.copy()
        Kzz = atm.Kzz.copy()
        vz = atm.vz.copy()
        Tco = atm.Tco
        mu, ms = atm.mu.copy(), atm.ms.copy()

        r = 1.0 + 1.0 / 2.0**0.5
        c0 = 1.0 / (r * var.dt)
        dfdy = neg_achemjac(y, atm.M, var.k, self.cfg.nz)
        np.fill_diagonal(dfdy, c0 + np.diag(dfdy))
        j_indx = []

        for j in range(nz):
            j_indx.append(np.arange(j * ni, j * ni + ni))

        # interior layers j = 1..nz-2 at once; suffix _m: j-1, _p: j+1. Per-layer
        # quantities are columns that broadcast over species
        j, j_m, j_p = slice(1, nz - 1), slice(0, nz - 2), slice(2, nz)
        dz_c = (0.5 * (dzi[j_m] + dzi[j]))[:, None]
        dzi_c, ysum_c, Kzz_c, vz_c = dzi[:, None], ysum[:, None], Kzz[:, None], vz[:, None]

        self.sub_interior(
            dfdy,
            0,
            -1.0
            / dz_c
            * (
                Kzz_c[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / 2.0
                + Kzz_c[j_m] / dzi_c[j_m] * (ysum_c[j_m] + ysum_c[j]) / 2.0
            )
            / ysum_c[j]
            - ((vz_c[j] > 0) * vz_c[j] - (vz_c[j_m] < 0) * vz_c[j_m]) / dz_c,
        )
        self.sub_interior(
            dfdy,
            ni,
            1.0 / dz_c * (Kzz_c[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / (2.0 * ysum_c[j_p]))
            - ((vz_c[j] < 0) * vz_c[j]) / dz_c,
        )
        self.sub_interior(
            dfdy,
            -ni,
            1.0
            / dz_c
            * (Kzz_c[j_m] / dzi_c[j_m] * (ysum_c[j_m] + ysum_c[j]) / (2.0 * ysum_c[j_m]))
            + ((vz_c[j_m] > 0) * vz_c[j_m]) / dz_c,
        )

        dfdy[j_indx[0], j_indx[0]] -= (
            -1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[0])
            - ((vz[0] > 0) * vz[0]) / dzi[0]
        )
        # deposition velocity
        if self.cfg.use_botflux:
            dfdy[j_indx[0], j_indx[0]] -= -1.0 * atm.bot_vdep / dzi[0]

        dfdy[j_indx[0], j_indx[1]] -= (
            1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[1])
            - ((vz[0] < 0) * vz[0]) / dzi[0]
        )

        dfdy[j_indx[nz - 1], j_indx[nz - 1]] -= (
            -1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[nz - 1])
            + ((vz[-1] < 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] -= (
            1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[(nz - 1) - 1])
            + ((vz[-1] > 0) * vz[-1]) / dzi[-1]
        )

        return dfdy

    def lhs_jac_fix_all_bot(self, var, atm):
        """
        Rosenbrock matrix like `lhs_jac_tot`, with no dependence on the bottom layer.

        Not called by the current code: its only caller, `Ros2.solver_fix_all_bot`, is
        unused. The columns of the bottom layer, its 1/(r h) diagonal included, are zero, so
        the matrix is singular and `band_lu` raises LinAlgError.

        Unlike `lhs_jac_tot`, it adds the diffusion-limited escape term for `Config.diff_esc`
        on the top-layer diagonal and omits the `bot_vdep` deposition term.

        Parameters
        ----------
        var : store.Variables
            Reads `y` [cm-3], `k` and `dt` [s].
        atm : store.AtmData
            Atmospheric structure.

        Returns
        -------
        np.ndarray
            Shape (nz ni, nz ni).
        """

        nz = self.cfg.nz

        y = var.y.copy()
        # TEST condensation excluding non-gaseous species
        if self.cfg.non_gas_sp:
            ysum = np.sum(y[:, atm.gas_indx], axis=1)
        else:
            ysum = np.sum(y, axis=1)
        # TEST condensation excluding non-gaseous species
        dzi = atm.dzi.copy()
        Kzz = atm.Kzz.copy()
        Dzz = atm.Dzz.copy()
        vz = atm.vz.copy()
        alpha = atm.alpha.copy()
        Tco = atm.Tco
        mu, ms = atm.mu.copy(), atm.ms.copy()
        g = atm.g

        Ti = atm.Ti.copy()
        Hpi = atm.Hpi.copy()

        r = 1.0 + 1.0 / 2.0**0.5
        c0 = 1.0 / (r * var.dt)
        dfdy = neg_achemjac(y, atm.M, var.k, self.cfg.nz)
        np.fill_diagonal(dfdy, c0 + np.diag(dfdy))
        j_indx = []

        for j in range(nz):
            j_indx.append(np.arange(j * ni, j * ni + ni))

        for j in range(1, nz - 1):
            # excluding the buttom and the top cell
            # at j level consists of ni species
            dz_ave = 0.5 * (dzi[j - 1] + dzi[j])
            dfdy[j_indx[j], j_indx[j]] -= (
                -1.0
                / dz_ave
                * (
                    Kzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / 2.0
                    + Kzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / 2.0
                )
                / ysum[j]
                - ((vz[j] > 0) * vz[j] - (vz[j - 1] < 0) * vz[j - 1]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j + 1]] -= (
                1.0 / dz_ave * (Kzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / (2.0 * ysum[j + 1]))
                - ((vz[j] < 0) * vz[j]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j - 1]] -= (
                1.0
                / dz_ave
                * (Kzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / (2.0 * ysum[j - 1]))
                + ((vz[j - 1] > 0) * vz[j - 1]) / dz_ave
            )

            # [j_indx[j], j_indx[j]] has size ni*ni
            dfdy[j_indx[j], j_indx[j]] -= -1.0 / dz_ave * (
                Dzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / 2.0
                + Dzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / 2.0
            ) / ysum[j] + 1.0 / (2.0 * dz_ave) * (
                Dzz[j]
                * (
                    -1.0 / Hpi[j]
                    + ms * g[j] / (Navo * kb * Ti[j])
                    + alpha / Ti[j] * (Tco[j + 1] - Tco[j]) / dzi[j]
                )
                - Dzz[j - 1]
                * (
                    -1.0 / Hpi[j - 1]
                    + ms * g[j] / (Navo * kb * Ti[j - 1])
                    + alpha / Ti[j - 1] * (Tco[j] - Tco[j - 1]) / dzi[j - 1]
                )
            )
            dfdy[j_indx[j], j_indx[j + 1]] -= 1.0 / dz_ave * (
                Dzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / (2.0 * ysum[j + 1])
            ) + 1.0 / (2.0 * dz_ave) * Dzz[j] * (
                -1.0 / Hpi[j]
                + ms * g[j + 1] / (Navo * kb * Ti[j])
                + alpha / Ti[j] * (Tco[j + 1] - Tco[j]) / dzi[j]
            )
            dfdy[j_indx[j], j_indx[j - 1]] -= 1.0 / dz_ave * (
                Dzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / (2.0 * ysum[j - 1])
            ) - 1.0 / (2.0 * dz_ave) * Dzz[j - 1] * (
                -1.0 / Hpi[j - 1]
                + ms * g[j - 1] / (Navo * kb * Ti[j - 1])
                + alpha / Ti[j - 1] * (Tco[j] - Tco[j - 1]) / dzi[j - 1]
            )

        # deposition velocity (off with fixed all BC)
        # if self.cfg.use_botflux : dfdy[j_indx[0], j_indx[0]] -= -1.*atm.bot_vdep /dzi[0]

        # diffusion-limited escape
        if self.cfg.diff_esc:  # not empty list
            diff_lim = np.zeros(ni)
            for sp in self.cfg.diff_esc:
                if y[-1, species.index(sp)] > 0:
                    diff_lim[species.index(sp)] += (
                        atm.top_flux[species.index(sp)] / y[-1, species.index(sp)]
                    )
            dfdy[j_indx[-1], j_indx[-1]] -= diff_lim  # negative

        # Fix bottom BC
        dfdy[:, j_indx[0]] = 0.0

        dfdy[j_indx[0], j_indx[1]] -= (
            1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[1])
            - ((vz[0] < 0) * vz[0]) / dzi[0]
        )
        dfdy[j_indx[0], j_indx[1]] -= 1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (
            ysum[1] + ysum[0]
        ) / (2.0 * ysum[1]) + 1.0 / (dzi[0]) * Dzz[0] / 2.0 * (
            -1.0 / Hpi[0]
            + ms * g[1] / (Navo * kb * Ti[0])
            + alpha / Ti[0] * (Tco[1] - Tco[0]) / dzi[0]
        )

        dfdy[j_indx[nz - 1], j_indx[nz - 1]] -= (
            -1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[nz - 1])
            + ((vz[-1] < 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[nz - 1]] -= -1.0 / (dzi[nz - 2]) * (
            Dzz[nz - 2] / dzi[nz - 2]
        ) * (ysum[nz - 1] + ysum[nz - 2]) / (2.0 * ysum[nz - 1]) - 1.0 / (dzi[-1]) * Dzz[
            -1
        ] / 2.0 * (
            -1.0 / Hpi[-1]
            + ms * g[-1] / (Navo * kb * Ti[-1])
            + alpha / Ti[-1] * (Tco[-1] - Tco[-2]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] -= (
            1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[(nz - 1) - 1])
            + ((vz[-1] > 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] -= 1.0 / (dzi[nz - 2]) * (
            Dzz[nz - 2] / dzi[nz - 2]
        ) * (ysum[nz - 1] + ysum[nz - 2]) / (2.0 * ysum[(nz - 1) - 1]) - 1.0 / (dzi[-1]) * Dzz[
            -1
        ] / 2.0 * (
            -1.0 / Hpi[-1]
            + ms * g[-2] / (Navo * kb * Ti[-1])
            + alpha / Ti[-1] * (Tco[-1] - Tco[-2]) / dzi[-1]
        )

        return dfdy

    def lhs_jac_no_mol_fix_all_bot(self, var, atm):
        """
        Rosenbrock matrix as `lhs_jac_no_mol`, with no dependence on the bottom layer.

        Not called by the current code: its only caller, `Ros2.solver_fix_all_bot`, is
        unused. The columns of the bottom layer, its 1/(r h) diagonal included, are zero, so
        the matrix is singular and `band_lu` raises LinAlgError.

        Parameters
        ----------
        var : store.Variables
            Reads `y` [cm-3], `k` and `dt` [s].
        atm : store.AtmData
            Atmospheric structure.

        Returns
        -------
        np.ndarray
            Shape (nz ni, nz ni).
        """

        nz = self.cfg.nz

        y = var.y.copy()
        # TEST condensation excluding non-gaseous species
        if self.cfg.non_gas_sp:
            ysum = np.sum(y[:, atm.gas_indx], axis=1)
        else:
            ysum = np.sum(y, axis=1)
        # TEST condensation excluding non-gaseous species
        dzi = atm.dzi.copy()
        Kzz = atm.Kzz.copy()
        vz = atm.vz.copy()
        Tco = atm.Tco
        mu, ms = atm.mu.copy(), atm.ms.copy()

        r = 1.0 + 1.0 / 2.0**0.5
        c0 = 1.0 / (r * var.dt)
        dfdy = neg_achemjac(y, atm.M, var.k, self.cfg.nz)
        np.fill_diagonal(dfdy, c0 + np.diag(dfdy))
        j_indx = []

        for j in range(nz):
            j_indx.append(np.arange(j * ni, j * ni + ni))

        for j in range(1, nz - 1):
            # excluding the buttom and the top cell
            # at j level consists of ni species
            dz_ave = 0.5 * (dzi[j - 1] + dzi[j])
            dfdy[j_indx[j], j_indx[j]] -= (
                -1.0
                / dz_ave
                * (
                    Kzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / 2.0
                    + Kzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / 2.0
                )
                / ysum[j]
                - ((vz[j] > 0) * vz[j] - (vz[j - 1] < 0) * vz[j - 1]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j + 1]] -= (
                1.0 / dz_ave * (Kzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / (2.0 * ysum[j + 1]))
                - ((vz[j] < 0) * vz[j]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j - 1]] -= (
                1.0
                / dz_ave
                * (Kzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / (2.0 * ysum[j - 1]))
                + ((vz[j - 1] > 0) * vz[j - 1]) / dz_ave
            )

        # dfdy[j_indx[0], j_indx[0]] -= -1./(dzi[0])*(Kzz[0]/dzi[0]) * (ysum[1]+ysum[0])/(2.*ysum[0]) -( (vz[0]>0)*vz[0] )/dzi[0]
        # deposition velocity (off with fixed all BC)
        # if self.cfg.use_botflux : dfdy[j_indx[0], j_indx[0]] -= -1.*atm.bot_vdep /dzi[0]

        # Fix bottom BC
        dfdy[:, j_indx[0]] = 0.0

        dfdy[j_indx[0], j_indx[1]] -= (
            1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[1])
            - ((vz[0] < 0) * vz[0]) / dzi[0]
        )

        dfdy[j_indx[nz - 1], j_indx[nz - 1]] -= (
            -1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[nz - 1])
            + ((vz[-1] < 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] -= (
            1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[(nz - 1) - 1])
            + ((vz[-1] > 0) * vz[-1]) / dzi[-1]
        )

        return dfdy

    def lhs_jac_settling(self, var, atm):
        """
        Rosenbrock matrix as `lhs_jac_tot`, plus gravitational settling of particles.

        Matches `diffdf_settling`.

        Parameters
        ----------
        var : store.Variables
            Reads `y` [cm-3], `k` and `dt` [s].
        atm : store.AtmData
            Atmospheric structure.

        Returns
        -------
        np.ndarray
            Shape (nz ni, nz ni).
        """

        nz = self.cfg.nz

        y = var.y.copy()
        # TEST condensation excluding non-gaseous species
        if self.cfg.non_gas_sp:
            ysum = np.sum(y[:, atm.gas_indx], axis=1)
        else:
            ysum = np.sum(y, axis=1)
        # TEST condensation excluding non-gaseous species
        dzi = atm.dzi.copy()
        Kzz = atm.Kzz.copy()
        Dzz = atm.Dzz.copy()
        vz = atm.vz.copy()
        vs = atm.vs.copy()
        alpha = atm.alpha.copy()
        Tco = atm.Tco
        mu, ms = atm.mu.copy(), atm.ms.copy()
        g = atm.g

        Ti = atm.Ti.copy()
        Hpi = atm.Hpi.copy()

        # c0 = 1./(r*h) where r = 1. + 1./2.**0.5
        r = 1.0 + 1.0 / 2.0**0.5
        c0 = 1.0 / (r * var.dt)
        dfdy = neg_achemjac(y, atm.M, var.k, self.cfg.nz)
        np.fill_diagonal(dfdy, c0 + np.diag(dfdy))
        j_indx = []

        for j in range(nz):
            j_indx.append(np.arange(j * ni, j * ni + ni))

        # interior layers j = 1..nz-2 at once; suffix _m: j-1, _p: j+1. Per-layer
        # quantities are columns that broadcast over species
        j, j_m, j_p = slice(1, nz - 1), slice(0, nz - 2), slice(2, nz)
        dz_c = (0.5 * (dzi[j_m] + dzi[j]))[:, None]
        dzi_c, ysum_c, Kzz_c, vz_c = dzi[:, None], ysum[:, None], Kzz[:, None], vz[:, None]
        Hpi_c, Ti_c, g_c, Tco_c = Hpi[:, None], Ti[:, None], g[:, None], Tco[:, None]

        self.sub_interior(
            dfdy,
            0,
            -1.0
            / dz_c
            * (
                Kzz_c[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / 2.0
                + Kzz_c[j_m] / dzi_c[j_m] * (ysum_c[j_m] + ysum_c[j]) / 2.0
            )
            / ysum_c[j]
            - ((vz_c[j] > 0) * vz_c[j] - (vz_c[j_m] < 0) * vz_c[j_m]) / dz_c,
        )
        self.sub_interior(
            dfdy,
            ni,
            1.0 / dz_c * (Kzz_c[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / (2.0 * ysum_c[j_p]))
            - ((vz_c[j] < 0) * vz_c[j]) / dz_c,
        )
        self.sub_interior(
            dfdy,
            -ni,
            1.0
            / dz_c
            * (Kzz_c[j_m] / dzi_c[j_m] * (ysum_c[j_m] + ysum_c[j]) / (2.0 * ysum_c[j_m]))
            + ((vz_c[j_m] > 0) * vz_c[j_m]) / dz_c,
        )

        # [j_indx[j], j_indx[j]] has size ni*ni
        self.sub_interior(
            dfdy,
            0,
            -1.0
            / dz_c
            * (
                Dzz[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / 2.0
                + Dzz[j_m] / dzi_c[j_m] * (ysum_c[j_m] + ysum_c[j]) / 2.0
            )
            / ysum_c[j]
            + 1.0
            / (2.0 * dz_c)
            * (
                Dzz[j]
                * (
                    -1.0 / Hpi_c[j]
                    + ms * g_c[j] / (Navo * kb * Ti_c[j])
                    + alpha / Ti_c[j] * (Tco_c[j_p] - Tco_c[j]) / dzi_c[j]
                )
                - Dzz[j_m]
                * (
                    -1.0 / Hpi_c[j_m]
                    + ms * g_c[j] / (Navo * kb * Ti_c[j_m])
                    + alpha / Ti_c[j_m] * (Tco_c[j] - Tco_c[j_m]) / dzi_c[j_m]
                )
            )
            - ((vs[j] > 0) * vs[j] - (vs[j_m] < 0) * vs[j_m]) / dz_c,
        )
        self.sub_interior(
            dfdy,
            ni,
            1.0 / dz_c * (Dzz[j] / dzi_c[j] * (ysum_c[j_p] + ysum_c[j]) / (2.0 * ysum_c[j_p]))
            + 1.0
            / (2.0 * dz_c)
            * Dzz[j]
            * (
                -1.0 / Hpi_c[j]
                + ms * g_c[j_p] / (Navo * kb * Ti_c[j])
                + alpha / Ti_c[j] * (Tco_c[j_p] - Tco_c[j]) / dzi_c[j]
            )
            - ((vs[j] < 0) * vs[j]) / dz_c,
        )
        self.sub_interior(
            dfdy,
            -ni,
            1.0
            / dz_c
            * (Dzz[j_m] / dzi_c[j_m] * (ysum_c[j_m] + ysum_c[j]) / (2.0 * ysum_c[j_m]))
            - 1.0
            / (2.0 * dz_c)
            * Dzz[j_m]
            * (
                -1.0 / Hpi_c[j_m]
                + ms * g_c[j_m] / (Navo * kb * Ti_c[j_m])
                + alpha / Ti_c[j_m] * (Tco_c[j] - Tco_c[j_m]) / dzi_c[j_m]
            )
            + ((vs[j_m] > 0) * vs[j_m]) / dz_c,
        )

        dfdy[j_indx[0], j_indx[0]] -= (
            -1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[0])
            - ((vz[0] > 0) * vz[0]) / dzi[0]
        )
        dfdy[j_indx[0], j_indx[0]] -= (
            -1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[0])
            + 1.0
            / (dzi[0])
            * Dzz[0]
            / 2.0
            * (
                -1.0 / Hpi[0]
                + ms * g[0] / (Navo * kb * Ti[0])
                + alpha / Ti[0] * (Tco[1] - Tco[0]) / dzi[0]
            )
            - ((vs[0] > 0) * vs[0]) / dzi[0]
        )
        # deposition velocity
        if self.cfg.use_botflux:
            dfdy[j_indx[0], j_indx[0]] -= -1.0 * atm.bot_vdep / dzi[0]

        dfdy[j_indx[0], j_indx[1]] -= (
            1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[1])
            - ((vz[0] < 0) * vz[0]) / dzi[0]
        )
        dfdy[j_indx[0], j_indx[1]] -= (
            1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[1])
            + 1.0
            / (dzi[0])
            * Dzz[0]
            / 2.0
            * (
                -1.0 / Hpi[0]
                + ms * g[1] / (Navo * kb * Ti[0])
                + alpha / Ti[0] * (Tco[1] - Tco[0]) / dzi[0]
            )
            - ((vs[0] < 0) * vs[0]) / dzi[0]
        )

        dfdy[j_indx[nz - 1], j_indx[nz - 1]] -= (
            -1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[nz - 1])
            + ((vz[-1] < 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[nz - 1]] -= (
            -1.0
            / (dzi[nz - 2])
            * (Dzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / (2.0 * ysum[nz - 1])
            - 1.0
            / (dzi[-1])
            * Dzz[-1]
            / 2.0
            * (
                -1.0 / Hpi[-1]
                + ms * g[-1] / (Navo * kb * Ti[-1])
                + alpha / Ti[-1] * (Tco[-1] - Tco[-2]) / dzi[-1]
            )
            + ((vs[-1] < 0) * vs[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] -= (
            1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[(nz - 1) - 1])
            + ((vz[-1] > 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] -= (
            1.0
            / (dzi[nz - 2])
            * (Dzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / (2.0 * ysum[(nz - 1) - 1])
            - 1.0
            / (dzi[-1])
            * Dzz[-1]
            / 2.0
            * (
                -1.0 / Hpi[-1]
                + ms * g[-2] / (Navo * kb * Ti[-1])
                + alpha / Ti[-1] * (Tco[-1] - Tco[-2]) / dzi[-1]
            )
            + ((vs[-1] > 0) * vs[-1]) / dzi[-1]
        )

        return dfdy

    def lhs_jac_settling_vm(self, var, atm):
        """
        Rosenbrock matrix as `lhs_jac_settling`, with the molecular advection velocity `atm.vm`.

        Not called by the current code: only `Config.use_vm_mol` selects it, and
        `Integration` rejects that setting. It no longer runs: it calls the generated
        `neg_symjac` without `nz`, which raises TypeError. Matches `diffdf_settling_vm`.

        Parameters
        ----------
        var : store.Variables
            Reads `y` [cm-3], `k` and `dt` [s].
        atm : store.AtmData
            Atmospheric structure.

        Returns
        -------
        np.ndarray
            Shape (nz ni, nz ni).
        """
        y = var.y.copy()
        nz = self.cfg.nz

        # TEST condensation excluding non-gaseous species
        if self.cfg.non_gas_sp:
            ysum = np.sum(y[:, atm.gas_indx], axis=1)
        else:
            ysum = np.sum(y, axis=1)
        # TEST condensation excluding non-gaseous species
        dzi = atm.dzi.copy()
        Kzz = atm.Kzz.copy()
        Dzz = atm.Dzz.copy()
        vz = atm.vz.copy()
        vs = atm.vs.copy()
        alpha = atm.alpha.copy()
        Tco = atm.Tco.copy()
        mu, ms = atm.mu.copy(), atm.ms.copy()
        g = atm.g
        vm = atm.vm

        Ti = atm.Ti.copy()
        Hpi = atm.Hpi.copy()

        # c0 = 1./(r*h) where r = 1. + 1./2.**0.5
        r = 1.0 + 1.0 / 2.0**0.5
        c0 = 1.0 / (r * var.dt)
        dfdy = neg_achemjac(y, atm.M, var.k)
        np.fill_diagonal(dfdy, c0 + np.diag(dfdy))
        j_indx = []

        for j in range(nz):
            j_indx.append(np.arange(j * ni, j * ni + ni))

        for j in range(1, nz - 1):
            # excluding the buttom and the top cell
            # at j level consists of ni species
            dz_ave = 0.5 * (dzi[j - 1] + dzi[j])
            dfdy[j_indx[j], j_indx[j]] -= (
                -1.0
                / dz_ave
                * (
                    Kzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / 2.0
                    + Kzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / 2.0
                )
                / ysum[j]
                - ((vz[j] > 0) * vz[j] - (vz[j - 1] < 0) * vz[j - 1]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j + 1]] -= (
                1.0 / dz_ave * (Kzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / (2.0 * ysum[j + 1]))
                - ((vz[j] < 0) * vz[j]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j - 1]] -= (
                1.0
                / dz_ave
                * (Kzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / (2.0 * ysum[j - 1]))
                + ((vz[j - 1] > 0) * vz[j - 1]) / dz_ave
            )

            # [j_indx[j], j_indx[j]] has size ni*ni
            dfdy[j_indx[j], j_indx[j]] -= (
                -1.0
                / dz_ave
                * (
                    Dzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / 2.0
                    + Dzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / 2.0
                )
                / ysum[j]
                - ((vs[j] > 0) * vs[j] - (vs[j - 1] < 0) * vs[j - 1]) / dz_ave
                - ((vm[j] > 0) * vm[j] - (vm[j - 1] < 0) * vm[j - 1]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j + 1]] -= (
                1.0 / dz_ave * (Dzz[j] / dzi[j] * (ysum[j + 1] + ysum[j]) / (2.0 * ysum[j + 1]))
                - ((vs[j] < 0) * vs[j]) / dz_ave
                - ((vm[j] < 0) * vm[j]) / dz_ave
            )
            dfdy[j_indx[j], j_indx[j - 1]] -= (
                1.0
                / dz_ave
                * (Dzz[j - 1] / dzi[j - 1] * (ysum[j - 1] + ysum[j]) / (2.0 * ysum[j - 1]))
                + ((vs[j - 1] > 0) * vs[j - 1]) / dz_ave
                + ((vm[j - 1] > 0) * vm[j - 1]) / dz_ave
            )

        dfdy[j_indx[0], j_indx[0]] -= (
            -1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[0])
            - ((vz[0] > 0) * vz[0]) / dzi[0]
        )
        dfdy[j_indx[0], j_indx[0]] -= (
            -1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[0])
            - ((vs[0] > 0) * vs[0]) / dzi[0]
        )
        # deposition velocity
        if self.cfg.use_botflux:
            dfdy[j_indx[0], j_indx[0]] -= -1.0 * atm.bot_vdep / dzi[0]

        # diffusion-limited escape
        if self.cfg.diff_esc:  # not empty list
            diff_lim = np.zeros(ni)
            for sp in self.cfg.diff_esc:
                if y[-1, species.index(sp)] > 0:
                    diff_lim[species.index(sp)] += (
                        atm.top_flux[species.index(sp)] / y[-1, species.index(sp)]
                    )
            dfdy[j_indx[-1], j_indx[-1]] -= diff_lim  # negative

        dfdy[j_indx[0], j_indx[1]] -= (
            1.0 / (dzi[0]) * (Kzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[1])
            - ((vz[0] < 0) * vz[0]) / dzi[0]
        )
        dfdy[j_indx[0], j_indx[1]] -= (
            1.0 / (dzi[0]) * (Dzz[0] / dzi[0]) * (ysum[1] + ysum[0]) / (2.0 * ysum[1])
            - ((vs[0] < 0) * vs[0]) / dzi[0]
        )

        dfdy[j_indx[nz - 1], j_indx[nz - 1]] -= (
            -1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[nz - 1])
            + ((vz[-1] < 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[nz - 1]] -= (
            -1.0
            / (dzi[nz - 2])
            * (Dzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / (2.0 * ysum[nz - 1])
            + ((vs[-1] < 0) * vs[-1]) / dzi[-1]
            + ((vm[-1] < 0) * vm[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] -= (
            1.0
            / (dzi[nz - 2])
            * (Kzz[nz - 2] / dzi[nz - 2])
            * (ysum[(nz - 1) - 1] + ysum[nz - 1])
            / (2.0 * ysum[(nz - 1) - 1])
            + ((vz[-1] > 0) * vz[-1]) / dzi[-1]
        )
        dfdy[j_indx[nz - 1], j_indx[(nz - 1) - 1]] -= (
            1.0
            / (dzi[nz - 2])
            * (Dzz[nz - 2] / dzi[nz - 2])
            * (ysum[nz - 1] + ysum[nz - 2])
            / (2.0 * ysum[(nz - 1) - 1])
            + ((vs[-1] > 0) * vs[-1]) / dzi[-1]
            + ((vm[-1] > 0) * vm[-1]) / dzi[-1]
        )

        return dfdy

    def clip(self, var, para, atm, pos_cut=0, nega_cut=-1):
        """
        Set small and slightly negative densities to zero and update the element totals.

        Values in [nega_cut, pos_cut) become zero, as do negative values with mixing ratio below
        `Config.mtol`. A negative electron density below `nega_cut` stays, because the charges
        of the step do not balance. Then calls `loss` and recomputes `ymix`.

        Parameters
        ----------
        var : store.Variables
            Updates `y` [cm-3], `ymix`, `atom_sum` and `atom_loss`.
        para : store.Parameters
            Adds the clipped amounts to `small_y` and `nega_y` [cm-3].
        atm : store.AtmData
            Reads `gas_indx`.
        pos_cut : float
            Upper limit of the values set to zero [cm-3].
        nega_cut : float
            Lower limit of the values set to zero [cm-3].

        Returns
        -------
        tuple
            `(var, para)`.
        """
        y, ymix = var.y, var.ymix.copy()

        para.small_y += np.abs(np.sum(y[np.logical_and(y < pos_cut, y >= 0)]))
        para.nega_y += np.abs(np.sum(y[np.logical_and(y > nega_cut, y <= 0)]))
        y[np.logical_and(y < pos_cut, y >= nega_cut)] = 0.0

        # Also setting y=0 when ymix<mtol
        rare = ymix < self.mtol
        if self.cfg.use_ion:  # too few positive ions: `step_ok` refuses the step
            rare[:, species.index('e')] = False
        y[np.logical_and(rare, y < 0)] = 0.0

        var = self.loss(var, atm, para)

        # store y and ymix
        # TEST condensation excluding non-gaseous species
        if self.cfg.non_gas_sp:
            var.y, var.ymix = y, var.y / np.vstack(np.sum(var.y[:, atm.gas_indx], axis=1))
        else:
            var.y, var.ymix = y, y / np.vstack(np.sum(y, axis=1))
        # TEST condensation excluding non-gaseous species

        return var, para

    def loss(self, data_var, atm, para):
        """
        Update the element totals, and add to `atom_loss` what the last step lost or made.

        An exact step leaves `column_atoms` in the column. The rest is the error of the solve and
        of the densities that `clip` set to 0; it is relative to these atoms and a density of
        `Config.atol` in each layer. While a gas of `Config.fix_species` is held, it supplies
        its elements, so for them only a change of `MAX_HELD_SUPPLY` or more counts. Skipped are
        the elements in `Config.loss_ex` and the net charge `e`, because `solver` sets the
        electrons from the charges.

        Parameters
        ----------
        data_var : store.Variables
            Reads `y` [cm-3], `column_atoms` [cm-2] and `atom_loss_prev`; sets `atom_sum`
            [cm-3, summed over all layers] and `atom_loss` [dimensionless].
        atm : store.AtmData
            Reads `dzi` [cm] and `conden_min_lev`.
        para : store.Parameters
            Reads `fix_species_start`.

        Returns
        -------
        store.Variables
            `data_var`.
        """
        total = np.sum(data_var.y, axis=0) @ self.atoms
        heights = layer_heights(atm)
        change = heights @ data_var.y @ self.atoms - data_var.column_atoms
        scale = np.abs(data_var.column_atoms) + self.atol * heights.sum()

        held = self.cfg.fix_species if self.cfg.use_condense and para.fix_species_start else []
        if self.cfg.fix_species_from_coldtrap_lev:  # held below this layer; 0 is in no layer
            held = [sp for sp in held if atm.conden_min_lev[sp] > 0]
        held_atoms = self.atoms[[species.index(sp) for sp in held]].any(axis=0)
        left_out = [*getattr(self.cfg, 'loss_ex', []), 'e']
        for i, atom in enumerate(self.cfg.atom_list):
            if atom not in left_out:
                lost = change[i] / scale[i] if change[i] else 0.0  # an element can be absent
                if held_atoms[i] and abs(lost) < MAX_HELD_SUPPLY:
                    lost = 0.0
                data_var.atom_sum[atom] = total[i]
                data_var.atom_loss[atom] = data_var.atom_loss_prev[atom] + lost

        return data_var

    def step_loss(self, var) -> float:
        """Largest fraction of the atoms of an element in the column that the last step lost or made."""
        loss = np.fromiter(var.atom_loss.values(), float)
        return np.amax(np.abs(loss - np.fromiter(var.atom_loss_prev.values(), float)))

    @staticmethod
    def _valid_state(var, para, gas_indx):
        """Check the linear solve, the densities [cm-3] and the ratios to the gas density."""
        with np.errstate(over='ignore', invalid='ignore'):
            gas = var.y[:, gas_indx].sum(axis=1)
        return (
            not para.solve_refused
            and np.isfinite(para.delta)
            and np.all(np.isfinite(var.y) & (var.y >= 0))
            and np.all(np.isfinite(var.ymix))
            and np.all(np.isfinite(gas) & (gas > 0))
        )

    def step_ok(self, var, para, loss_eps=1e-1, rtol=0.6, gas_indx=slice(None)):
        """
        Check whether the last step can be accepted.

        A valid state needs gas in every layer. The truncation error must be within `rtol`
        and the relative element loss must change by less than `loss_eps` over the step.

        Parameters
        ----------
        var : store.Variables
            Reads `y`, `atom_loss` and `atom_loss_prev`.
        para : store.Parameters
            Reads `delta`.
        loss_eps : float
            Largest allowed change of `atom_loss` per step [dimensionless].
        rtol : float
            Largest allowed relative truncation error [dimensionless].
        gas_indx : list of int or slice
            Gas species, excluding particles.

        Returns
        -------
        bool
        """
        return bool(
            self._valid_state(var, para, gas_indx)
            and self.step_loss(var) < loss_eps
            and para.delta <= rtol
        )

    def step_reject(self, var, para, loss_eps=1e-1, rtol=0.6):
        """
        Reject the step: count the reason, restore the state and reduce the time step.

        The time step is multiplied by `Config.dt_var_min`, down to `Config.dt_min`. A step
        of this length leaves the state as it is for `check_smallest_step`.

        Parameters
        ----------
        var : store.Variables
            Updates `y` [cm-3], `ymix` and `dt` [s].
        para : store.Parameters
            Increments `refused_count`, `delta_count`, `nega_count` or `loss_count`.
        loss_eps : float
            Not used.
        rtol : float
            Largest allowed relative truncation error [dimensionless].

        Returns
        -------
        bool
            True if the time step cannot be reduced, otherwise False.
        """

        if np.isinf(para.delta):  # the linear system has no accurate solution
            para.refused_count += 1

        elif not para.delta <= rtol:  # truncation error above the tolerance, or NaN
            para.delta_count += 1

        elif np.any(var.y < 0):
            para.nega_count += 1
            if self.cfg.use_print_prog:
                self.print_nega(
                    var, para
                )  # print the info for the negative solutions (where y < 0)
            # print input: y, t, count, dt

        else:  # meaning np.amax( np.abs( np.abs(y_loss) - np.abs(loss_prev) ) )<loss_eps
            para.loss_count += 1
            if self.cfg.use_print_prog:
                self.print_lossBig(para)

        if var.dt <= self.cfg.dt_min:
            return True

        # reset the state and dt to the values at previous step
        self.reset_y(var, dt_reduc=self.cfg.dt_var_min)
        var.dt = max(var.dt, self.cfg.dt_min)
        return False

    def check_smallest_step(self, var, para, gas_indx=slice(None)):
        """
        Warn that a step rejected at the smallest time step is kept, or stop the run.

        Such a step can only be kept when its truncation error alone is too large.

        Parameters
        ----------
        var : store.Variables
            Reads `y` [cm-3], `t` and `dt` [s], `atom_loss` and `atom_loss_prev`.
        para : store.Parameters
            Reads `delta` and `solve_refused`.
        gas_indx : list of int or slice
            Gas species, excluding particles.

        Raises
        ------
        RuntimeError
            If the state or the linear solve is invalid, or if the step changes
            the atoms of an element in the column by `Config.loss_eps` or more.
        """
        lost, lowest = self.step_loss(var), np.min(var.y)
        if not (self._valid_state(var, para, gas_indx) and lost < self.cfg.loss_eps):
            raise RuntimeError(
                f'VULCAN stops at t = {var.t:.3e} s: the smallest step, {var.dt:.1e} s, changes '
                f'the atoms of the column by {lost:.1e} (limit {self.cfg.loss_eps:.1e}) with a '
                f'truncation error of {para.delta:.1e} (inf: no accurate linear solve) and a '
                f'smallest density {lowest:.1f} cm-3. Each layer needs a positive gas density '
                'and finite densities and mixing ratios.'
            )
        log.warning(
            'Step of %.1e s at the smallest time step kept with a truncation error of %.1e'
            % (var.dt, para.delta)
        )

    def reset_y(self, var, dt_reduc=0.5):
        """
        Restore y and ymix to the previous step and multiply the time step by `dt_reduc`.

        Parameters
        ----------
        var : store.Variables
            Updates `y` [cm-3], `ymix` and `dt` [s].
        dt_reduc : float
            Factor applied to `dt`.

        Returns
        -------
        store.Variables
            `var`.
        """

        # reset and store y and dt
        var.y = var.y_prev
        var.ymix = var.ymix_prev
        var.dt *= dt_reduc
        # var.dt = np.maximum(var.dt, self.cfg.dt_min)

        return var

    def print_nega(self, data_var, data_para):
        """
        Log where and in which species the solution went negative.

        Parameters
        ----------
        data_var : store.Variables
            Reads `y`, `t` and `dt`.
        data_para : store.Parameters
            Reads `count`.
        """

        nega_i = np.where(data_var.y < 0)
        log.warning(
            'Negative y at time '
            + str('{:.2e}'.format(data_var.t))
            + ' and step: '
            + str(data_para.count)
        )
        log.warning('Negative values:' + str(data_var.y[data_var.y < 0]))
        log.warning('from levels: ' + str(nega_i[0]))
        log.warning('species: ' + str([species[s] for s in nega_i[1]]))
        log.warning('dt= ' + str(data_var.dt))
        log.warning('...reset dt to dt*0.2...')
        log.warning(spacer)

    def print_lossBig(self, para):
        """
        Log that a step is repeated because it changed the atoms of an element too much.

        Parameters
        ----------
        para : store.Parameters
            Reads `count`.
        """

        log.debug(
            'Step %d changes the atoms of an element by more than %.1e and is repeated',
            para.count,
            self.cfg.loss_eps,
        )

    def thomas_vec(a, b, c, d):
        """
        Solve a tridiagonal system for several right-hand sides with the Thomas algorithm.

        Not called by the current code. It has no `self` argument, so it only works when
        called through the class.

        Parameters
        ----------
        a, b, c : np.ndarray
            Sub-, main and super-diagonal, length nf.
        d : np.ndarray
            Right-hand sides, nf rows.

        Returns
        -------
        np.ndarray
            Solution, shape (nf, number of right-hand sides).
        """
        # number of equations
        nf = len(a)
        aa, bb, cc, dd = map(np.copy, (a, b, c, d))
        # d needs to reshape
        dd = dd.reshape(nf, -1)
        # C' and D'
        cp = [cc[0] / bb[0]]
        dp = [dd[0] / bb[0]]
        x = np.zeros((nf, np.shape(dd)[1]))

        for i in range(1, nf - 1):
            cp.append(cc[i] / (bb[i] - aa[i] * cp[i - 1]))
            dp.append((dd[i] - aa[i] * dp[i - 1]) / (bb[i] - aa[i] * cp[i - 1]))

        dp.append(
            (dd[(nf - 1)] - aa[(nf - 1)] * dp[(nf - 1) - 1])
            / (bb[(nf - 1)] - aa[(nf - 1)] * cp[(nf - 1) - 1])
        )  # nf-1 is the last element
        x[nf - 1] = dp[nf - 1] / 1
        for i in range(nf - 2, -1, -1):
            x[i] = dp[i] - cp[i] * x[i + 1]

        return x

    def compute_tau(self, var, atm):
        """
        Compute the vertical optical depth at the interfaces.

        tau[j] sums n sigma dz over the layers from j to the top, for absorption by the
        photodissociating and photoionising species (temperature-dependent cross sections where
        available) and Rayleigh scattering by `Config.scat_sp`; tau is zero at the top.

        Parameters
        ----------
        var : store.Variables
            Reads `y` [cm-3] and the cross sections [cm2]; sets `tau`, shape (nz + 1, nbin)
            [dimensionless].
        atm : store.AtmData
            Reads `dz` [cm].
        """

        nz = self.cfg.nz

        # reset to zero
        var.tau.fill(0)
        # absorption species
        absp_sp = list(dict.fromkeys(var.photo_sp + var.ion_sp))

        for j in range(nz - 1, -1, -1):
            for sp in absp_sp:
                # summing over all T-dependentphoto species
                if sp in self.cfg.T_cross_sp:
                    var.tau[j] += (
                        var.y[j, species.index(sp)] * atm.dz[j] * var.cross_T[sp][j]
                    )  # 1-D shape of nbins from the j level
                else:  # summing over all T-independent photo species
                    var.tau[j] += (
                        var.y[j, species.index(sp)] * atm.dz[j] * var.cross[sp]
                    )  # only the j-th laye

            for sp in self.cfg.scat_sp:  # scat_sp are not necessary photo_sp, e.g. He
                var.tau[j] += var.y[j, species.index(sp)] * atm.dz[j] * var.cross_scat[sp]
            # adding the layer above at the end of species loop
            var.tau[j] += var.tau[j + 1]

    # Lines like chi = zeta_m**2*tran**2 - zeta_p**2 doing large np 2D array multiplication
    # can be sped up with cython
    def compute_flux(self, var, atm):
        """
        Compute the direct and diffuse stellar flux and the actinic flux in each layer.

        The direct beam follows Beer's law along the zenith angle `Config.sl_angle`; the
        diffuse flux comes from a two-stream solution with isotropic Rayleigh scattering and
        no upward diffuse flux at the bottom.

        Parameters
        ----------
        var : store.Variables
            Reads `tau`, `sflux_top` [erg cm-2 s-1 nm-1] and the cross sections [cm2]. Sets
            the direct and diffuse fluxes `sflux`, `dflux_u` and `dflux_d` at the interfaces
            [erg cm-2 s-1 nm-1], the actinic flux `aflux` at the layer centres
            [photons cm-2 s-1 nm-1], and its relative change `aflux_change`.
        atm : store.AtmData
            Not used.
        """
        # change it to stagerred grids
        # top: stellar flux
        # bottom BC: zero upcoming flux

        # Note!!! Matej's mu is defined in the outgoing hemisphere so his mu<0
        # My cos[sl_angle] is always 0<=mu<=1
        # Converting my mu to Matej's mu (e.g. 45 deg -> 135 deg)

        nz = self.cfg.nz

        mu_ang = -1.0 * np.cos(self.cfg.sl_angle)
        edd = self.cfg.edd
        tau = var.tau

        # delta_tau (length nz) is used in the transmission function
        delta_tau = tau - np.roll(
            tau, -1, axis=0
        )  # np.roll(tau,-1,axis=0) are the upper layers
        delta_tau = delta_tau[:-1]

        # single-scattering albedo
        nbins = len(var.bins)
        tot_abs, tot_scat = np.zeros((nz, nbins)), np.zeros((nz, nbins))
        for sp in var.photo_sp:
            tot_abs += np.vstack(var.ymix[:, species.index(sp)]) * var.cross[sp]  # nz * nbins
        for sp in self.cfg.scat_sp:
            tot_scat += np.vstack(var.ymix[:, species.index(sp)]) * var.cross_scat[sp]

        total = tot_abs + tot_scat

        w0 = tot_scat / (tot_abs + tot_scat)  # 2D: nz * nbins
        # tot_abs + tot_scat can be zero when certain gas (e.g. H2) does not exist

        # Replace nan with zero and inf with very large numbers
        w0 = np.nan_to_num(w0)

        # to avoit w0=1
        w0 = np.minimum(w0, 1.0 - 1.0e-8)

        # sflux: the direct beam; dflux: diffusive flux
        """ Beer's law for the intensity"""
        var.sflux = var.sflux_top * np.exp(-1.0 * tau / np.cos(self.cfg.sl_angle))
        # converting the intensity to flux for the raditive transfer calculation
        dir_flux = (
            var.sflux * np.cos(self.cfg.sl_angle)
        )  # need to convert to diffuse flux in the RT definition so it can covert back to total intensity with eps

        # scattering
        # the transmission function (length nz)
        if ag0 == 0:  # to save memory
            tran = np.exp(-1.0 / edd * (1.0 - w0) ** 0.5 * delta_tau)  # 2D: nz * nbins
            zeta_p = 0.5 * (1.0 + (1.0 - w0) ** 0.5)
            zeta_m = 0.5 * (1.0 - (1.0 - w0) ** 0.5)
            ll = -1.0 * w0 / (1.0 / mu_ang**2 - 1.0 / edd**2 * (1.0 - w0))
            g_p = 0.5 * (ll * (1.0 / edd + 1.0 / mu_ang))
            g_m = 0.5 * (ll * (1.0 / edd - 1.0 / mu_ang))

        else:
            tran = np.exp(-1.0 / edd * ((1.0 - w0 * ag0) * (1.0 - w0)) ** 0.5 * delta_tau)
            zeta_p = 0.5 * (1.0 + ((1.0 - w0) / (1 - w0 * ag0)) ** 0.5)
            zeta_m = 0.5 * (1.0 - ((1.0 - w0) / (1 - w0 * ag0)) ** 0.5)
            ll = ((1.0 - w0) * (1 - w0 * ag0) - 1.0) / (
                1.0 / mu_ang**2 - 1.0 / edd**2 * (1.0 - w0) * (1 - w0 * ag0)
            )
            g_p = 0.5 * (
                ll * (1.0 / edd + 1 / (mu_ang * (1.0 - w0 * ag0)))
                + w0 * ag0 * mu_ang / (1.0 - w0 * ag0)
            )
            g_m = 0.5 * (
                ll * (1.0 / edd - 1 / (mu_ang * (1.0 - w0 * ag0)))
                - w0 * ag0 * mu_ang / (1.0 - w0 * ag0)
            )

        # to avoit zero denominator
        ll = np.minimum(ll, 1.0e10)
        ll = np.maximum(ll, -1.0e10)

        # 2D: nz * nbins
        chi = zeta_m**2 * tran**2 - zeta_p**2
        xi = zeta_p * zeta_m * (1.0 - tran**2)
        phi = (zeta_m**2 - zeta_p**2) * tran

        # 2D: nz * nbins
        i_u = phi * g_p * dir_flux[:-1] - (xi * g_m + chi * g_p) * dir_flux[1:]
        i_d = phi * g_m * dir_flux[1:] - (chi * g_m + xi * g_p) * dir_flux[:-1]
        # sflux[1:] are all the layers above and sflux[:-1] are all the layers abelow

        var.zeta_m = zeta_m
        var.zeta_p = zeta_p
        var.tran = tran

        # For testing computating speed
        # starting recording time
        # start_time = timeit.default_timer()

        # propagating downward layer by layer and then upward
        # var.dflux_d and var.dflux_p are defined at the interfaces (staggerred)
        # the rest is defined in the center of the layer
        for j in range(
            nz - 1, -1, -1
        ):  # dflux_d goes from the second top interface (nz+1 interfaces)
            var.dflux_d[j] = (
                1.0
                / chi[j]
                * (phi[j] * var.dflux_d[j + 1] - xi[j] * var.dflux_u[j] + i_d[j] / mu_ang)
            )
        for j in range(1, nz + 1):
            var.dflux_u[j] = (
                1.0
                / chi[j - 1]
                * (
                    phi[j - 1] * var.dflux_u[j - 1]
                    - xi[j - 1] * var.dflux_d[j]
                    + i_u[j - 1] / mu_ang
                )
            )

        # the average flux from the direct beam
        # !!! WITHOUT multiplied by the cos zenith angle (flux per unit area perpendicular to the direction of propagationat) !!!
        ave_dir_flux = 0.5 * (var.sflux[:-1] + var.sflux[1:])
        # devided by the Eddington coefficient to recover the total intensity (integrated over all directions)
        tot_flux = (
            ave_dir_flux
            + 0.5
            * (var.dflux_u[:-1] + var.dflux_u[1:] + var.dflux_d[1:] + var.dflux_d[:-1])
            / edd
        )

        # store the previous actinic flux into prev_aflux
        var.prev_aflux = np.copy(var.aflux)
        # converting to the actinic flux and storing the current flux
        var.aflux = tot_flux / (hc / var.bins)
        # the change of the actinic flux
        var.aflux_change = np.nanmax(
            np.abs(var.aflux - var.prev_aflux)[var.aflux > self.cfg.flux_atol]
            / var.aflux[var.aflux > self.cfg.flux_atol]
        )

    def compute_J(self, var, atm):
        """
        Compute the photodissociation rates and put them into the rate coefficients.

        J is the integral over wavelength of the actinic flux times the cross section of each
        branch. Times `Config.f_diurnal`, it becomes the rate coefficient of the reaction,
        unless the reaction is in `Config.remove_list`.

        Parameters
        ----------
        var : store.Variables
            Reads `aflux` [photons cm-2 s-1 nm-1] and the cross sections [cm2]. Sets
            `J_sp[(sp, branch)]`, shape (nz,) [s-1], with branch 0 the sum over branches,
            and updates `k`.
        atm : store.AtmData
            Not used.
        """
        flux = var.aflux
        nz = self.cfg.nz

        diss_cross = var.cross_J  # use the key (sp, branch index) e.g. ("H2O", 1); 1D array
        diss_cross_T = var.cross_J_T  # 2D array with the shape of nz * bins

        bins = var.bins
        n_branch = var.n_branch

        # reset to zeros every time
        var.J_sp = dict(
            [((sp, bn), np.zeros(nz)) for sp in var.photo_sp for bn in range(n_branch[sp] + 1)]
        )

        for sp in var.photo_sp:
            # shape: flux (nz,nbin) cross (nbin)

            for nbr in range(1, n_branch[sp] + 1):  # axis=1 is to sum over all wavelength
                if sp in self.cfg.T_cross_sp:
                    var.J_sp[(sp, nbr)] = np.sum(
                        flux[:, : var.sflux_din12_indx]
                        * diss_cross_T[(sp, nbr)][:, : var.sflux_din12_indx]
                        * var.dbin1,
                        axis=1,
                    )
                    var.J_sp[(sp, nbr)] -= (
                        0.5
                        * (
                            flux[:, 0] * diss_cross_T[(sp, nbr)][:, 0]
                            + flux[:, var.sflux_din12_indx - 1]
                            * diss_cross_T[(sp, nbr)][:, var.sflux_din12_indx - 1]
                        )
                        * var.dbin1
                    )
                    var.J_sp[(sp, nbr)] += np.sum(
                        flux[:, var.sflux_din12_indx :]
                        * diss_cross_T[(sp, nbr)][:, var.sflux_din12_indx :]
                        * var.dbin2,
                        axis=1,
                    )
                    var.J_sp[(sp, nbr)] -= (
                        0.5
                        * (
                            flux[:, var.sflux_din12_indx]
                            * diss_cross_T[(sp, nbr)][:, var.sflux_din12_indx]
                            + flux[:, -1] * diss_cross_T[(sp, nbr)][:, -1]
                        )
                        * var.dbin2
                    )

                else:
                    var.J_sp[(sp, nbr)] = np.sum(
                        flux[:, : var.sflux_din12_indx]
                        * diss_cross[(sp, nbr)][: var.sflux_din12_indx]
                        * var.dbin1,
                        axis=1,
                    )
                    var.J_sp[(sp, nbr)] -= (
                        0.5
                        * (
                            flux[:, 0] * diss_cross[(sp, nbr)][0]
                            + flux[:, var.sflux_din12_indx - 1]
                            * diss_cross[(sp, nbr)][var.sflux_din12_indx - 1]
                        )
                        * var.dbin1
                    )
                    var.J_sp[(sp, nbr)] += np.sum(
                        flux[:, var.sflux_din12_indx :]
                        * diss_cross[(sp, nbr)][var.sflux_din12_indx :]
                        * var.dbin2,
                        axis=1,
                    )
                    var.J_sp[(sp, nbr)] -= (
                        0.5
                        * (
                            flux[:, var.sflux_din12_indx]
                            * diss_cross[(sp, nbr)][var.sflux_din12_indx]
                            + flux[:, -1] * diss_cross[(sp, nbr)][-1]
                        )
                        * var.dbin2
                    )

                # summing over all branches
                var.J_sp[(sp, 0)] += var.J_sp[(sp, nbr)]
                # incoperating J into rate coefficients
                if var.pho_rate_index[(sp, nbr)] not in self.cfg.remove_list:
                    var.k[var.pho_rate_index[(sp, nbr)]] = (
                        var.J_sp[(sp, nbr)] * self.cfg.f_diurnal
                    )  # f_diurnal = 0.5 for Earth; = 1 for tidally-loced planets

    def compute_Jion(self, var, atm):
        """
        Compute the photoionisation rates and put them into the rate coefficients.

        As `compute_J`, with `cross_Jion` and no temperature dependence.

        Parameters
        ----------
        var : store.Variables
            Reads `aflux` [photons cm-2 s-1 nm-1] and `cross_Jion` [cm2]. Sets
            `Jion_sp[(sp, branch)]`, shape (nz,) [s-1], and updates `k`.
        atm : store.AtmData
            Not used.
        """
        nz = self.cfg.nz
        flux = var.aflux
        ion_cross = var.cross_Jion  # use the key (sp, br) e.g. ("H2O", 1)

        bins = var.bins
        n_branch = var.ion_branch

        # reset to zeros every time
        var.Jion_sp = dict(
            [((sp, bn), np.zeros(nz)) for sp in var.ion_sp for bn in range(n_branch[sp] + 1)]
        )

        for sp in var.ion_sp:
            # shape: flux (nz,nbin) cross (nbin)

            # convert to actinic flux *1/(hc/ld)
            for nbr in range(1, n_branch[sp] + 1):
                # axis=1 is to sum over all wavelength
                var.Jion_sp[(sp, nbr)] = np.sum(
                    flux[:, : var.sflux_din12_indx]
                    * ion_cross[(sp, nbr)][: var.sflux_din12_indx]
                    * var.dbin1,
                    axis=1,
                )
                var.Jion_sp[(sp, nbr)] -= (
                    0.5
                    * (
                        flux[:, 0] * ion_cross[(sp, nbr)][0]
                        + flux[:, var.sflux_din12_indx - 1]
                        * ion_cross[(sp, nbr)][var.sflux_din12_indx - 1]
                    )
                    * var.dbin1
                )
                var.Jion_sp[(sp, nbr)] += np.sum(
                    flux[:, var.sflux_din12_indx :]
                    * ion_cross[(sp, nbr)][var.sflux_din12_indx :]
                    * var.dbin2,
                    axis=1,
                )
                var.Jion_sp[(sp, nbr)] -= (
                    0.5
                    * (
                        flux[:, var.sflux_din12_indx]
                        * ion_cross[(sp, nbr)][var.sflux_din12_indx]
                        + flux[:, -1] * ion_cross[(sp, nbr)][-1]
                    )
                    * var.dbin2
                )

                # 0 is the total dissociation rate
                # summing all branches

                var.Jion_sp[(sp, 0)] += var.Jion_sp[(sp, nbr)]
                # incoperating J into rate coefficients
                if var.ion_rate_index[(sp, nbr)] not in self.cfg.remove_list:
                    var.k[var.ion_rate_index[(sp, nbr)]] = (
                        var.Jion_sp[(sp, nbr)] * self.cfg.f_diurnal
                    )  # f_diurnal = 0.5 for Earth; = 1 for tidally-loced planets
                # end of the loop: for sp in var.photo_sp:


class Ros2(ODESolver):
    """
    Second-order Rosenbrock solver (Verwer et al. 1997) with a banded linear solver.

    With r = 1 + 1/sqrt(2) and the matrix A = 1/(r h) I - J, one step solves
    A k1 = f(y) and A k2 = f(y + k1/r) - 2 k1 / (r h), and sets
    y_new = y + 3/(2r) k1 + 1/(2r) k2. The truncation error is estimated from
    |y_new - (y + k1/r)|.
    """

    def __init__(self, vulcan_cfg: Config):
        """
        Parameters
        ----------
        vulcan_cfg : Config
            Run configuration.
        """
        # ODESolver.__init__(self)
        super().__init__(vulcan_cfg)

    @staticmethod
    def band_lu(a, nb):
        """
        LU-factorise the block-tridiagonal matrix a in LAPACK band storage.

        Chemistry couples the nb species within a layer (|row - col| <= nb - 1), and
        transport couples each species only to itself in the adjacent layers
        (|row - col| = nb), so both the lower and the upper bandwidth are exactly nb.
        The factors are computed once and reused for both Rosenbrock stages.

        Parameters
        ----------
        a : np.ndarray
            Square block-tridiagonal matrix of nb x nb blocks.
        nb : int
            Block size, the number of species.

        Returns
        -------
        tuple
            `(lub, piv, nb)`, the input of `band_solve`.

        Raises
        ------
        ValueError
            If a contains infs or NaNs.
        np.linalg.LinAlgError
            If a is singular.
        """
        n = a.shape[0]
        # dgbtrf stores a[i, j] at ab[2*nb + i - j, j]; the top nb rows hold the fill-in
        # from row interchanges
        ab = np.zeros((3 * nb + 1, n))
        for d in range(-nb, nb + 1):  # d = column - row
            if d >= 0:
                ab[2 * nb - d, d:] = np.diagonal(a, d)
            else:
                ab[2 * nb - d, : n + d] = np.diagonal(a, d)
        if not np.all(np.isfinite(ab)):
            raise ValueError('array must not contain infs or NaNs')

        lub, piv, info = scipy.linalg.lapack.dgbtrf(ab, nb, nb, overwrite_ab=1)
        if info > 0:
            raise np.linalg.LinAlgError('singular matrix')
        if info < 0:
            raise ValueError('illegal value in %d-th argument of internal gbtrf' % -info)
        return lub, piv, nb

    @staticmethod
    def band_solve(lu, b):
        """
        Solve a x = b with the factors returned by `band_lu`.

        Parameters
        ----------
        lu : tuple
            Output of `band_lu`.
        b : np.ndarray
            Right-hand side.

        Returns
        -------
        np.ndarray
            Solution x.
        """
        lub, piv, nb = lu
        b = np.asarray_chkfinite(b)
        x, info = scipy.linalg.lapack.dgbtrs(lub, nb, nb, b, piv)
        if info < 0:
            raise ValueError('illegal value in %d-th argument of internal gbtrs' % -info)
        return x

    def solver(self, var, atm, para):
        """
        Take one Rosenbrock step of chemistry and transport.

        The transport terms and matrix depend on `Config.use_moldiff` and `use_settling`.
        Species in `fix_species` and, with `use_ion`, the electron are kept out of the
        update; the species in `use_fix_sp_bot` are reset to their bottom mixing ratios.
        With `use_ion`, the electron density is then set by charge balance.

        With `use_fix_H2He`, once t > 1e6 s, it adds H2 and He to `Config.use_fix_sp_bot`,
        which changes the shared Config for the rest of the run.

        Parameters
        ----------
        var : store.Variables
            Reads `y`, `ymix`, `dt` [s] and `k`; sets `y` [cm-3], `ymix` and `column_atoms`
            [cm-2].
        atm : store.AtmData
            Atmospheric structure.
        para : store.Parameters
            Sets `delta` [dimensionless], inf when no solution of the linear system was accurate;
            adds to `repeat_count`.

        Returns
        -------
        tuple
            `(var, para)`.
        """

        nz = self.cfg.nz
        y, ymix, h, k = var.y, var.ymix, var.dt, var.k
        M, dzi, Kzz = atm.M, atm.dzi, atm.Kzz

        if not self.cfg.use_vm_mol:
            if self.cfg.use_moldiff and not self.cfg.use_settling:
                diffdf = self.diffdf
                jac_tot = self.lhs_jac_tot
            elif self.cfg.use_moldiff and self.cfg.use_settling:
                diffdf = self.diffdf_settling
                jac_tot = self.lhs_jac_settling
            else:
                diffdf = self.diffdf_no_mol
                jac_tot = self.lhs_jac_no_mol
        else:  # vulcan_cfg.use_vm_mol :
            if self.cfg.use_moldiff and not self.cfg.use_settling:
                diffdf = self.diffdf_vm
                jac_tot = self.lhs_jac_tot_vm
            elif self.cfg.use_moldiff and self.cfg.use_settling:
                diffdf = self.diffdf_settling_vm
                jac_tot = self.lhs_jac_settling_vm
            else:
                diffdf = self.diffdf_no_mol
                jac_tot = self.lhs_jac_no_mol

        r = 1.0 + 1.0 / 2.0**0.5

        df = chemdf(y, M, k).flatten() + diffdf(y, atm).flatten()
        lhs = jac_tot(var, atm)

        # Fixed species including only below the cold trap # TEST 2022
        if self.cfg.use_condense and para.fix_species_start:
            for sp in self.cfg.fix_species:
                if (
                    not self.cfg.fix_species_from_coldtrap_lev
                ):  # if Ptop is not specified, fix the whole column # TEST2022
                    pass
                else:
                    pfix_indx = atm.conden_min_lev[sp]
                    atm.fix_sp_indx[sp] = np.arange(
                        species.index(sp), species.index(sp) + ni * (pfix_indx), ni
                    )

                df[atm.fix_sp_indx[sp]] = 0
                lhs[atm.fix_sp_indx[sp], :] = 0
                lhs[atm.fix_sp_indx[sp], atm.fix_sp_indx[sp]] = (
                    1.0 / (r * h)
                )  # cuz the jacobian func is directly outputing 1./(r*h)*sparse.identity(ni*nz) - dfdy

        if self.cfg.use_ion:
            df[atm.fix_e_indx] = 0
            lhs[atm.fix_e_indx, :] = 0
            lhs[atm.fix_e_indx, atm.fix_e_indx] = 1.0 / (r * h)

        solve = LinearSolve(
            lhs, ni, self.atol / (r * h), lambda b: self.band_solve(self.band_lu(lhs, ni), b)
        )
        k1_flat = solve(df)
        k1 = k1_flat.reshape(y.shape)

        yk2 = y + k1 / r
        df = chemdf(yk2, M, k).flatten() + diffdf(yk2, atm).flatten()

        # TEST condensation
        # Fixed species
        if self.cfg.use_condense and para.fix_species_start:
            for sp in self.cfg.fix_species:
                df[atm.fix_sp_indx[sp]] = 0
        if self.cfg.use_ion:
            df[atm.fix_e_indx] = 0

        rhs = df - 2.0 / (r * h) * k1_flat
        k2 = solve(rhs)
        k2 = k2.reshape(y.shape)
        para.repeat_count += solve.repeats

        sol = y + 3.0 / (2.0 * r) * k1 + 1 / (2.0 * r) * k2
        gain = self.boundary_gain(y, k1, k2, atm, h)

        ### for Hycean ###
        if (
            getattr(self.cfg, 'use_fix_H2He', False)
            and 'H2' not in self.cfg.use_fix_sp_bot
            and var.t > 1e6
        ):
            self.cfg.use_fix_sp_bot['H2'] = var.ymix[0, species.index('H2')]
            self.cfg.use_fix_sp_bot['He'] = var.ymix[0, species.index('He')]
            print(
                'After 1e6 sec, H2 and He are fixed at '
                + str((var.ymix[0, species.index('H2')], var.ymix[0, species.index('He')]))
            )

            self.fix_sp_bot_index = [species.index(sp) for sp in self.cfg.use_fix_sp_bot.keys()]
            self.fix_sp_bot_mix = np.array(
                [self.cfg.use_fix_sp_bot[sp] for sp in self.cfg.use_fix_sp_bot.keys()]
            )
        ### for Hycean ###

        # setting particles on the surace = 0
        heights = layer_heights(atm)
        if self.cfg.use_fix_sp_bot:  # if use_fix_sp_bot = {} (empty), it returns false
            fixed = self.fix_sp_bot_mix * atm.n_0[0]
            gain[self.fix_sp_bot_index] += heights[0] * (fixed - sol[0, self.fix_sp_bot_index])
            sol[0, self.fix_sp_bot_index] = fixed
        var.column_atoms = (heights @ y + gain) @ self.atoms

        delta = np.abs(sol - yk2)
        delta[ymix < self.mtol] = 0
        delta[sol < self.atol] = 0

        # neglecting the errors at the surface
        if self.cfg.use_botflux or self.cfg.use_fix_sp_bot:
            delta[0] = 0

        # TEST condensation 2022
        if self.cfg.use_condense:
            delta[:, self.non_gas_sp_index] = 0
            delta[:, self.condense_sp_index] = 0

            if para.fix_species_start:
                for sp in self.cfg.fix_species:
                    if (
                        not self.cfg.fix_species_from_coldtrap_lev
                    ):  # if Ptop is not specified, fix the whole column # TEST2022
                        sol[:, species.index(sp)] = var.fix_y[sp].copy()
                    else:
                        # pfix_indx = min( range(len(atm.pco)), key=lambda i: abs(atm.pco[i]- self.cfg.fix_species_Ptop[0] ))
                        pfix_indx = atm.conden_min_lev[sp]
                        sol[:pfix_indx, species.index(sp)] = var.fix_y[sp].copy()[:pfix_indx]

                    delta[:, species.index(sp)] = 0

        if self.cfg.use_print_delta and para.count % self.cfg.print_prog_num == 0:
            max_indx = np.nanargmax(delta / sol, axis=1)
            max_lev_indx = np.nanargmax(delta / sol)
            log.info(
                'Largest delta (truncation error) from nz = ' + str(int(max_lev_indx / ni))
            )
            log.info(np.array(species)[max_indx])
            log.info(
                'Largest delta (truncation error) from '
                + species[max_indx % ni]
                + ' at nz = '
                + str(int(max_indx / ni))
            )

        # `step_reject` counts an infinite error as a refused solve and shortens the step
        para.solve_refused = solve.refused
        delta = np.inf if solve.refused else np.max(delta[sol > 0] / sol[sol > 0], initial=0.0)

        var.y = sol

        # use charge balance to obtain the number density of electrons (such that [ions] = [e])
        if self.cfg.use_ion:
            # clear e
            var.y[:, species.index('e')] = 0
            # set e such that the net chare is zero
            for sp in var.charge_list:
                var.y[:, species.index('e')] -= (
                    compo[compo_row.index(sp)]['e'] * var.y[:, species.index(sp)]
                )

        # # TEST condensation excluding non-gaseous species
        if self.cfg.non_gas_sp:
            var.ymix = var.y / np.vstack(np.sum(var.y[:, atm.gas_indx], axis=1))
        else:
            var.ymix = var.y / np.vstack(np.sum(var.y, axis=1))
        # TEST condensation excluding non-gaseous species

        para.delta = delta

        return var, para

    def boundary_gain(self, y, k1, k2, atm, h):
        """
        Molecules that the boundary fluxes bring into the column in one step of `solver`.

        The deposition uses the density that the 2 stages of the step give the bottom layer:
        y + ((1 + 1/r) k1 + k2) / 2 with r = 1 + 1/sqrt(2).

        Parameters
        ----------
        y : np.ndarray
            Number densities at the start of the step, shape (nz, ni) [cm-3].
        k1, k2 : np.ndarray
            Stages of the step, same shape [cm-3].
        atm : store.AtmData
            Reads `top_flux` and `bot_flux` [cm-2 s-1] and `bot_vdep` [cm s-1].
        h : float
            Time step [s].

        Returns
        -------
        np.ndarray
            Shape (ni,) [cm-2].
        """
        gain = np.zeros(ni)
        if self.cfg.use_topflux:
            gain += h * atm.top_flux
        if self.cfg.use_botflux:
            r = 1.0 + 1.0 / 2.0**0.5
            deposited = y[0] + 0.5 * (
                (1.0 + 1.0 / r) * k1[0] + k2[0]
            )  # mean density in the step
            gain += h * (atm.bot_flux - atm.bot_vdep * deposited)
        return gain

    def solver_fix_all_bot(self, var, atm, para):
        """
        Take one Rosenbrock step with the bottom-layer composition held fixed.

        Not called by the current code: `naming_solver` always selects `solver`. It would
        fail anyway, because the matrix from `lhs_jac_*_fix_all_bot` is singular and
        `band_lu` raises LinAlgError.

        Like `solver`, with the bottom mixing ratios reset after the step, but without
        `fix_species`, `use_fix_sp_bot` or settling.

        Parameters
        ----------
        var : store.Variables
            Reads `y`, `ymix`, `dt` [s] and `k`; sets `y` [cm-3] and `ymix`.
        atm : store.AtmData
            Atmospheric structure.
        para : store.Parameters
            Sets `delta` [dimensionless].

        Returns
        -------
        tuple
            `(var, para)`.
        """

        nz = self.cfg.nz

        y, ymix, h, k = var.y, var.ymix, var.dt, var.k
        M, dzi, Kzz = atm.M, atm.dzi, atm.Kzz

        # store the fixed bottom level
        bottom = np.copy(ymix[0])

        if self.cfg.use_moldiff:
            diffdf = self.diffdf
            jac_tot = self.lhs_jac_fix_all_bot
        else:
            diffdf = self.diffdf_no_mol
            jac_tot = self.lhs_jac_no_mol_fix_all_bot

        r = 1.0 + 1.0 / 2.0**0.5

        df = chemdf(y, M, k).flatten() + diffdf(y, atm).flatten()
        lhs = jac_tot(var, atm)

        lhs_lu = self.band_lu(lhs, ni)
        k1_flat = self.band_solve(lhs_lu, df)

        k1 = k1_flat.reshape(y.shape)

        yk2 = y + k1 / r
        df = chemdf(yk2, M, k).flatten() + diffdf(yk2, atm).flatten()

        rhs = df - 2.0 / (r * h) * k1_flat
        k2 = self.band_solve(lhs_lu, rhs)
        k2 = k2.reshape(y.shape)

        sol = y + 3.0 / (2.0 * r) * k1 + 1 / (2.0 * r) * k2

        # fixed the bottom layer to yini (in chemical EQ)
        sol[0] = bottom * atm.n_0[0]

        delta = np.abs(sol - yk2)
        delta[ymix < self.mtol] = 0
        delta[sol < self.atol] = 0

        delta = np.amax(delta[sol > 0] / sol[sol > 0])

        var.y = sol

        # # TEST condensation excluding non-gaseous species
        if self.cfg.non_gas_sp:
            var.ymix = var.y / np.vstack(np.sum(var.y[:, atm.gas_indx], axis=1))
        else:
            var.ymix = var.y / np.vstack(np.sum(var.y, axis=1))
        # TEST condensation excluding non-gaseous species

        para.delta = delta

        # use charge balance to obtain the number density of electrons (such that [ions] = [e])
        if self.cfg.use_ion:
            # clear e
            var.y[:, species.index('e')] = 0
            # set e such that the net chare is zero
            for sp in var.charge_list:
                var.y[:, species.index('e')] -= (
                    compo[compo_row.index(sp)]['e'] * var.y[:, species.index(sp)]
                )

        return var, para

    def naming_solver(self, para):
        """
        Set `para.solver_str` to the solver method used by `one_step` (always 'solver').

        Parameters
        ----------
        para : store.Parameters
            Sets `solver_str`.
        """
        if self.cfg.use_moldiff:
            log.info('Include molecular diffusion.')
        else:
            log.info('No molecular diffusion.')
        para.solver_str = 'solver'

    def one_step(self, var, atm, para):
        """
        Take solver steps until one is accepted.

        After each step, `clip` cleans the densities. The loop ends when `step_ok` accepts the
        step, or with `check_smallest_step` when `step_reject` reaches `Config.dt_min`; otherwise
        the step is repeated with a smaller time step.

        Parameters
        ----------
        var : store.Variables
            State, updated in place.
        atm : store.AtmData
            Atmospheric structure.
        para : store.Parameters
            Counters, updated in place.

        Returns
        -------
        tuple
            `(var, para)`.
        """

        while True:
            var, para = getattr(self, para.solver_str)(var, atm, para)

            # clipping small negative values and also calculating atomic loss (atom_loss)
            var, para = self.clip(
                var,
                para,
                atm,
                pos_cut=self.cfg.pos_cut,
                nega_cut=self.cfg.nega_cut,
            )

            if self.step_ok(
                var, para, loss_eps=self.cfg.loss_eps, rtol=self.cfg.rtol, gas_indx=atm.gas_indx
            ):
                break
            elif self.step_reject(var, para, loss_eps=self.cfg.loss_eps, rtol=self.cfg.rtol):
                self.check_smallest_step(var, para, atm.gas_indx)
                break

        return var, para

    def step_size(self, var, para, dt_var_min=2, dt_var_max=0.5, dt_min=1e-10, dt_max=1e18):
        """
        Set the next time step from the truncation error and the atom loss of the last step.

        h_new = h * 0.9 (rtol / delta)^(1/2), with the factor limited to
        [`dt_var_min`, `dt_var_max`] and h_new to [`dt_min`, `dt_max`]; a zero delta counts as
        0.01 rtol. The loss counts as an error that reaches rtol at `Config.loss_eps`.

        Parameters
        ----------
        var : store.Variables
            Reads `atom_loss` and `atom_loss_prev`; updates `dt` [s].
        para : store.Parameters
            Reads `delta` [dimensionless].
        dt_var_min, dt_var_max : float
            Smallest and largest factor applied to the time step.
        dt_min, dt_max : float
            Smallest and largest time step [s].

        Returns
        -------
        store.Variables
            `var`.
        """
        h = var.dt
        rtol = self.cfg.rtol
        delta = max(para.delta, rtol * self.step_loss(var) / self.cfg.loss_eps)

        if delta == 0:
            delta = 0.01 * rtol
        h_factor = 0.9 * (rtol / delta) ** 0.5  # 0.9 is simply a safety factor
        h_factor = np.maximum(h_factor, dt_var_min)
        h_factor = np.minimum(h_factor, dt_var_max)

        h *= h_factor
        h = np.maximum(h, dt_min)
        h = np.minimum(h, dt_max)

        # store the adopted dt
        var.dt = h

        return var


class Output(object):
    """
    Progress messages and output files of a run.

    The formats in `Config.save_type` are 'netcdf' (`.nc`), 'pickle' (`.pkl`) and 'plain'
    (`.var`, `.atm` and `.par` text files), named from `Config.out_name` in
    `Config.output_dir`.
    """

    SAVE_TYPES = ('netcdf', 'pickle', 'plain')
    EXTENSIONS = {'netcdf': ['.nc'], 'pickle': ['.pkl'], 'plain': ['.var', '.atm', '.par']}

    def __init__(self, vulcan_cfg: Config):
        """
        Prepare the output folders.

        With `Config.clean_output`, deletes `output_dir` first (see `safe_rm`). Creates
        `output_dir` and `plot_dir`, and removes existing output files of the requested formats.

        Parameters
        ----------
        vulcan_cfg : Config
            Run configuration.

        Raises
        ------
        ValueError
            If `save_type` names an unknown format.
        """

        self.cfg = vulcan_cfg
        self.save_types = self._save_types()

        if self.cfg.clean_output:
            safe_rm(self.cfg.output_dir)

        if not os.path.exists(self.cfg.output_dir):
            os.makedirs(self.cfg.output_dir)

        if not os.path.exists(self.cfg.plot_dir):
            os.makedirs(self.cfg.plot_dir)

        for save_type in self.save_types:
            for ext in self.EXTENSIONS[save_type]:
                outfile = self._out_path(ext)
                if os.path.isfile(outfile):
                    log.warning(f'Output file {outfile} already exists. Removing.')
                    safe_rm(outfile)

    def _save_types(self):
        """Return the list of output formats requested by cfg.save_type."""

        # get from config
        save_type = self.cfg.save_type

        # just one, as a string
        if isinstance(save_type, str):
            save_type = [save_type]

        # otherwise, assume it's a list of strings
        types = []
        for st in save_type:
            st = str(st).lower()
            if st not in self.SAVE_TYPES:  # validate
                raise ValueError(
                    f"Invalid save_type '{st}'; options are {', '.join(self.SAVE_TYPES)}"
                )
            if st not in types:
                types.append(st)

        # deprecated option, replaced by save_type='plain'
        if getattr(self.cfg, 'output_humanread', False):
            log.warning("output_humanread is deprecated; use save_type='plain' instead")
            if 'plain' not in types:
                types.append('plain')

        # return types of output requested
        return types

    def _out_path(self, ext):
        """Path of an output file, from out_name with any known extension replaced."""
        stem = self.cfg.out_name
        for known in ('.pkl', '.nc'):
            if stem.endswith(known):
                stem = stem[: -len(known)]
        return os.path.join(self.cfg.output_dir, stem + ext)

    def print_prog(self, var, para):
        """
        Log the progress of the integration.

        Logs the time, the step number, `longdy`, `longdydt`, `dt`, and the species and
        layer where the composition changes most.

        Parameters
        ----------
        var : store.Variables
            Reads `t`, `longdy`, `longdydt` and `dt`.
        para : store.Parameters
            Reads `count` and `where_varies_most`.
        """
        indx_max = np.nanargmax(para.where_varies_most)
        log.info(
            'Elapsed time: '
            + '{:.2e}'.format(var.t)
            + ' || Step number: '
            + str(para.count)
            + '/'
            + str(self.cfg.count_max)
        )
        log.info(
            'longdy = '
            + '{:.2e}'.format(var.longdy)
            + '      || longdy/dt = '
            + '{:.2e}'.format(var.longdydt)
            + '  || dt = '
            + '{:.2e}'.format(var.dt)
        )
        log.info('from nz = ' + str(int(indx_max / ni)) + ' and ' + species[indx_max % ni])
        log.info(spacer)

    def print_end_msg(self, var, para):
        """
        Log the final element loss, the counts of rejected steps and of repeated linear solves.

        Parameters
        ----------
        var : store.Variables
            Reads `atom_loss`.
        para : store.Parameters
            Reads `nega_count`, `loss_count`, `delta_count`, `refused_count` and `repeat_count`.
        """
        log.info('Total atom loss:')
        for atom in self.cfg.atom_list:
            log.info(atom + ': ' + str(var.atom_loss[atom]) + ' ')

        log.debug('negative solution counter: ' + str(para.nega_count))
        log.debug('loss rejected counter: ' + str(para.loss_count))
        log.debug('delta rejected counter: ' + str(para.delta_count))
        log.info(
            'Linear solves repeated with row exchange: %d; steps refused for their solve: %d'
            % (para.repeat_count, para.refused_count)
        )
        log.info('------ Live long and prosper \\V/ ------')

    def save_out(self, var, atm, para):
        """
        Make the final plots and write the output files.

        Plots the evolution (`Config.use_plot_evo`) and the final mixing ratios
        (`use_plot_end`), then writes the formats in `save_type` to `output_dir`. With
        `save_evolution`, the time series are kept every `save_evo_frq` steps.

        Parameters
        ----------
        var : store.Variables
            Final state; its time series are converted to arrays in place and, with
            `save_evolution`, thinned in place to every `save_evo_frq`-th entry.
        atm : store.AtmData
            Atmospheric structure.
        para : store.Parameters
            Counters.
        """
        output_dir = self.cfg.output_dir

        if not os.path.exists(output_dir):
            log.debug('The output directory assigned in vulcan_cfg.py does not exist.')
            log.debug(f'Directory {output_dir} created.')
            os.makedirs(output_dir)

        # convert lists into numpy arrays
        for key in var.var_evol_save:
            as_nparray = np.array(getattr(var, key))
            setattr(var, key, as_nparray)

        # plotting
        if self.cfg.use_plot_evo:
            plot.plot_evo(self.cfg, species, var, atm)
        if self.cfg.use_plot_end:
            plot.plot_update(
                self.cfg,
                species,
                var,
                atm,
                para,
                fpath=os.path.join(self.cfg.plot_dir, f'mix.{self.cfg.plot_fmt}'),
            )
        plt.close('all')

        # making the save dict (for pickle and plain)
        var_save = {'species': species, 'nr': nr}

        for key in var.var_save:
            var_save[key] = getattr(var, key)
        if self.cfg.save_evolution:
            # slicing time-sequential data to reduce ouput filesize
            fq = self.cfg.save_evo_frq
            for key in var.var_evol_save:
                as_nparray = getattr(var, key)[::fq]
                setattr(var, key, as_nparray)
                var_save[key] = getattr(var, key)

        if 'netcdf' in self.save_types:
            # self-describing NetCDF4 file
            from vulcan.netcdf import write_netcdf

            write_netcdf(
                self._out_path('.nc'),
                var,
                atm,
                para,
                self.cfg,
                species=species,
                nr=nr,
                re_wM_dict=re_wM_dict,
            )

        if 'plain' in self.save_types:
            # human-readable form, less efficient
            for ext, data in (('.var', var_save), ('.atm', vars(atm)), ('.par', vars(para))):
                fpath = self._out_path(ext)
                log.info(f'Writing plain output to {fpath}')
                with open(fpath, 'w') as outfile:
                    for key in data.keys():
                        outfile.write(f'# {key} \n')
                        outfile.write(str(data[key]) + '\n')

        if 'pickle' in self.save_types:
            # pickled form, less safe
            from pickle import dump

            fpath = self._out_path('.pkl')
            log.info(f'Writing pickle output to {fpath}')

            with open(fpath, 'wb') as outfile:
                dump(
                    {'variable': var_save, 'atm': vars(atm), 'parameter': vars(para)},
                    outfile,
                    protocol=4,
                )
