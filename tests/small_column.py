"""Run columns of H2, H and He; `tests/test_mixing_law.py` starts this file as a program.

usage: python small_column.py <folder> <run> [<run> ...], with a run `name:column[:option=value ...]`

Each column is isothermal and has 1 reaction, H + H + M = H2 + M, with rates that the column sets. In
the column `condensing`, water also forms ice.
A run goes through the real loop of `op.Integration` and leaves `<folder>/<name>.npz`. The
compiled network goes into the installed package, so a program needs its own copy of it.
"""

from __future__ import annotations

import ast
import sys
from pathlib import Path

import numpy as np

import vulcan
from vulcan.make_chem_funs import make_all
from vulcan.phy_const import kb

DATA = Path(__file__).parent / 'validation' / 'data'
NETWORK = """# H2, H and He
1 [ He -> He ] 0.0 0.0 0.0

# 3-body and Disscoiation Reactions
3 [ H + H + M -> H2 + M ] 1.0E-32 0.0 0.0
"""
ICE = """
# condensation
5 [ H2O -> H2O_l_s ]
"""
JOIN, SPLIT = 1e-32, 1e-18  # H + H + M -> H2 + M [cm6 s-1] and its reverse [cm3 s-1]


def start(folder, name, **settings):
    """Integration and state of a column with `settings` of `vulcan.Config` and the mixture `x`."""
    from vulcan import build_atm, op, store

    cfg = vulcan.Config()
    cfg.network, cfg.atom_list = str(folder / 'network.txt'), ['H']
    cfg.output_dir = cfg.plot_dir = f'{folder}/{name}/'
    cfg.atm_type, cfg.Kzz_prof, cfg.ini_mix, cfg.rocky = (
        'isothermal',
        'const',
        'const_mix',
        True,
    )
    cfg.Rp = 1e14  # cm: gravity is the same in all layers
    cfg.use_photo = cfg.use_moldiff = cfg.plot_TP = cfg.use_live_plot = False
    cfg.use_print_prog = cfg.use_adapt_rtol = False
    cfg.diff_esc, cfg.trun_min = [], np.inf  # a run ends at `runtime` or at `count_max` steps
    cfg.count_max = 2000
    cfg.dttry, cfg.dt_max, cfg.rtol = 1e-6, 1e17, 0.05
    cfg.mtol, cfg.atol, cfg.loss_eps = 1e-8, 1e-3, 1e-6
    for key, value in settings.items():
        assert hasattr(cfg, key), key
        setattr(cfg, key, value)
    var, atm, para = store.Variables(cfg), store.AtmData(cfg), store.Parameters(cfg)
    para.start_time = 0.0
    make_atm, output = build_atm.Atm(cfg), op.Output(cfg)
    atm = make_atm.load_TPK(make_atm.f_pico(atm))
    make_atm.mol_diff(atm)
    if cfg.use_condense:
        make_atm.sp_sat(atm)
    ini = build_atm.InitialAbun(cfg)
    var = ini.ele_sum(ini.ini_y(var, atm))
    atm = make_atm.f_mu_dz(var, atm, output)
    var.k = {i: np.zeros(cfg.nz) for i in range(1, 7)}
    solver = op.Ros2(cfg)
    solver.naming_solver(para)
    return op.Integration(solver, output, cfg), var, atm, para, make_atm


def set_rate_constants(var, atm):
    """Split and join H2 in every layer with fixed rate constants."""
    var.k[3], var.k[4] = np.full_like(atm.M, JOIN), np.full_like(atm.M, SPLIT)


def split_at_the_top(folder, name, **options):
    """H2 splits only in the top layer, H joins only in the bottom layer, He does not react."""
    settings = {'nz': 40, 'P_b': 1e4, 'P_t': 10.0, 'Tiso': 1500.0, 'const_Kzz': 1e9, 'gs': 1e3}
    settings |= {'const_mix': {'H2': 0.85, 'He': 0.15}, 'runtime': 1e13} | options
    column = start(folder, name, **settings)
    _, var, atm, *_ = column
    var.k[3][0], var.k[4][-1] = 1e-3 / atm.M[0] ** 2, 1e-3 / atm.M[-1]  # 1e-3 s-1 at the start
    return column


def condensing(folder, name, water=1e-3, **options):
    """Water forms ice in the cold upper half, and the ice sublimes in the lower half.

    The saturation ratio falls from 4 to 0.2 times the mixing ratio of the water, as in a gas that
    cools upward. The grains take 1e5 s to grow, and the steps are shorter.
    """
    settings = {'nz': 40, 'P_b': 1e6, 'P_t': 1e3, 'Tiso': 250.0, 'const_Kzz': 1e8, 'gs': 1e3}
    settings |= {'const_mix': {'H2': 0.9 - water, 'H2O': water, 'He': 0.1}, 'runtime': 3e7}
    settings |= {'use_condense': True, 'condense_sp': ['H2O'], 'non_gas_sp': ['H2O_l_s']}
    settings |= {'fix_species': [], 'use_relax': [], 'atom_list': ['H', 'O'], 'dt_max': 1e4}
    column = start(folder, name, **settings | options)
    _, var, atm, *_ = column
    atm.Dzz[:], atm.r_p['H2O_l_s'] = 1e-3 / water, 0.2  # cm2 s-1, cm: growth of the grains
    atm.sat_p['H2O'] = 0.2 * water * 20 ** np.linspace(1, 0, atm.pco.size) * atm.pco
    var.conden_re_list, var.Rf = [5], {5: 'H2O -> H2O_l_s'}
    return column


def joining(folder, name, **options):
    """Layers of H without mixing, in which H joins with a rate of 1e-3 s-1 at the start."""
    settings = {'nz': 3, 'P_b': 1e4, 'P_t': 1e2, 'Tiso': 1500.0, 'const_Kzz': 1e-20, 'gs': 1e3}
    settings |= {'const_mix': {'H': 1.0}, 'runtime': 1e3, 'dt_max': 2.0}
    column = start(folder, name, **settings | options)
    _, var, atm, *_ = column
    var.k[3] = 1e-3 / atm.M**2
    return column


def photochem(folder, name, **options):
    """The heights, densities, gravity and diffusion of a run of the code Photochem."""
    mol = options.get('use_moldiff', False)
    file = DATA / f'photochem_h2_h_he_{"molecular" if mol else "eddy"}.csv'
    grid = np.genfromtxt(file, delimiter=',', names=True)
    n, t, dz = grid['n_total_cm3'], grid['T_K'][0], grid['dz_cm'][0]
    settings = {'nz': n.size, 'Tiso': t, 'const_Kzz': grid['Kzz_cm2_s'][0], 'runtime': 1e12}
    settings |= {'const_mix': {'H2': 0.85, 'He': 0.15}, 'gs': 2e3}
    column = start(folder, name, **settings | options)
    integ, var, atm, *_ = column
    integ.update_mu_dz = lambda var, atm, make_atm: atm  # the heights are those of the file
    atm.n_0, atm.M, atm.g = n.copy(), n.copy(), grid['g_cm_s2'].copy()
    var.y = n[:, None] * var.ymix
    atm.dzi = np.full(n.size - 1, dz)
    set_rate_constants(var, atm)
    # masses and diffusion coefficients of that run: b_i = 1.52e18 (1/m_i + 1/mu)^0.5 T^0.5
    atm.ms = np.array([{'H2': 2.0, 'H': 1.0, 'He': 4.0}[sp] for sp in names()])
    if mol:
        mu, density = (0.5 * (a[1:] + a[:-1])[:, None] for a in (grid['mubar'], n))
        atm.Dzz = 1.52e18 * np.sqrt((1 / atm.ms + 1 / mu) * t) / density
        atm.alpha, atm.Ti = np.zeros(3), np.full(n.size - 1, t)
        atm.Hpi = dz / np.log(n[:-1] / n[1:])
    return column


def loss_at_the_top(folder, name, **options):
    """1e14 atoms of H per cm2 and s leave at the top; the lowest layer is held."""
    settings = {'nz': 40, 'P_b': 1e4, 'P_t': 2.0, 'Tiso': 2e3, 'const_Kzz': 1e10, 'gs': 2e3}
    mix = {'H2': 0.8, 'He': 0.15, 'H': 0.05}
    settings |= {'const_mix': mix, 'use_fix_sp_bot': dict(mix), 'use_topflux': True}
    column = start(folder, name, **settings | {'runtime': 1e12} | options)
    _, var, atm, *_ = column
    atm.top_flux[names().index('H')] = -1e14
    set_rate_constants(var, atm)
    return column


def strong_loss(folder, name, **options):
    """Hot H2 with 1 ppm of He in 1 layer that loses 2e17 H2 per cm2 and s at the top."""
    settings = {'nz': 40, 'P_b': 1e4, 'P_t': 2.0, 'Tiso': 2e3, 'const_Kzz': 1e10, 'gs': 2e3}
    settings |= {'const_mix': {'H2': 1.0}, 'use_fix_sp_bot': {'H2': 1.0}, 'use_topflux': True}
    column = start(folder, name, **settings | {'runtime': 1e6} | options)
    _, var, atm, *_ = column
    atm.top_flux[names().index('H2')] = -2e17
    var.y[20, names().index('He')] = 1e-6 * atm.n_0[20]
    var.ymix = var.y / var.y.sum(axis=1)[:, None]
    return column


def uneven_helium(folder, name, **options):
    """Closed column with molecular diffusion that starts with 6 times more He at the top."""
    settings = {'nz': 40, 'P_b': 1e4, 'P_t': 10.0, 'Tiso': 1500.0, 'const_Kzz': 1e9, 'gs': 1e3}
    settings |= {'const_mix': {'H2': 1.0}, 'use_moldiff': True, 'runtime': 1e13} | options
    column = start(folder, name, **settings)
    integ, var, atm, _, make_atm = column
    he = np.linspace(0.05, 0.30, integ.cfg.nz)
    mix = {'H2': 1 - he - 1e-6, 'H': np.full_like(he, 1e-6), 'He': he}
    var.ymix = np.transpose([mix[sp] for sp in names()])
    var.y = atm.n_0[:, None] * var.ymix
    integ.update_mu_dz(var, atm, make_atm)
    set_rate_constants(var, atm)
    return column


def names():
    """Gases of the network, in the order of the arrays."""
    from vulcan.chem_funs import spec_list

    return list(spec_list)


def main(folder, *runs):
    """Compile the network and make each run."""
    folder = Path(folder)
    ice = any(run.split(':')[1] == 'condensing' for run in runs)
    (folder / 'network.txt').write_text(NETWORK + ICE * ice)
    cfg = vulcan.Config()
    cfg.network, cfg.use_photo = str(folder / 'network.txt'), False
    make_all(cfg)
    from vulcan.water_hold import layer_heights

    for text in runs:
        name, column, *options = text.split(':')
        options = {k: ast.literal_eval(v) for k, v in (o.split('=') for o in options)}
        integ, var, atm, para, make_atm = globals()[column](folder, name, **options)
        scaled, one_step, y_start = [], integ.odesolver.one_step, var.y.copy()

        def step(var, atm, para):
            """The real step; note by how much it changes the density of a layer."""
            result = one_step(var, atm, para)
            scaled.append(np.abs(var.y[:, atm.gas_indx].sum(axis=1) / atm.n_0 - 1).max())
            return result

        integ.odesolver.one_step = step
        integ(var, atm, para, make_atm)
        np.savez(
            folder / f'{name}.npz',
            species=names(),
            x=var.ymix,
            y_start=y_start,
            y=var.y,
            mass=atm.ms,  # g/mol
            pressure=atm.pco,  # dyn cm-2, layer centres
            edges=atm.pico,  # dyn cm-2, layer faces
            heights=layer_heights(atm),  # cm
            dzi=atm.dzi,  # cm
            kzz=atm.Kzz,  # cm2 s-1
            split=var.k[4] * atm.M,  # s-1
            # water to ice [cm-3 s-1], 0 in a network without ice
            condenses=var.k[5] * var.y[:, -2] - var.k[6] * var.y[:, -1],
            kt=kb * atm.Tco[0],  # erg
            g=atm.gs,  # cm s-2
            top_flux=atm.top_flux,  # cm-2 s-1, below 0 for a loss
            scaled=scaled,
            steps=para.count,
            time=var.t,  # s
            last_step=var.dt,  # s
            negative=para.nega_count,
        )
        print(
            f'{name}: {para.count} steps, t = {var.t:.1e} s, last step {var.dt:.1e} s',
            flush=True,
        )


if __name__ == '__main__':
    main(*sys.argv[1:])
