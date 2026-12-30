"""
Plot the volume mixing ratios of a VULCAN run against pressure, or against height with `-h`.

The script reads the pickle output (`.pkl`) and shows the mixing ratios at the start of the run
as dotted lines. With `-h` both use the heights stored in the output. It saves a PNG file in
`Config.plot_dir`, by default `output/plot/`; the third argument is its name without `.png`.
"""

from __future__ import annotations

import os
import pickle
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from vulcan.config import Config


def initial_ratios(source, atm, densities):
    """Recover the initial mixing ratios from a saved column.

    Parameters
    ----------
    source : Path
        Pickle file of the run.
    atm : dict
        Atmospheric data from the pickle.
    densities : ndarray
        Initial number densities [cm-3] by layer and species.

    Returns
    -------
    ndarray
        Initial mixing ratios [1] by layer and species.

    Raises
    ------
    ValueError
        If particles are present and the condensation setting cannot be determined.
    """
    gas = densities[:, atm['gas_indx']].sum(axis=1, keepdims=True)
    no_particles = not np.delete(densities, atm['gas_indx'], axis=1).any()
    if no_particles or any(atm.get(key) for key in ('r_p', 'rho_p', 'sat_mix')):
        return densities / gas

    settings = source.with_name('vulcan_cfg.txt')
    if settings.is_file():
        fields = (line.split(maxsplit=1) for line in settings.read_text().splitlines())
        cfg = {pair[0]: pair[1].strip() for pair in fields if len(pair) == 2}
        stem = cfg.get('out_name', '').removesuffix('.pkl').removesuffix('.nc')
        if stem == source.stem and cfg.get('use_condense') in ('True', 'False'):
            if cfg['use_condense'] == 'True':
                return densities / gas
            return densities / densities.sum(axis=1, keepdims=True)
    raise ValueError(
        f'Keep the matching vulcan_cfg.txt beside {source} for the initial ratios.'
    )


vulcan_cfg = Config()

# swtich for plot
if '-h' in sys.argv:
    use_height = True
else:
    use_height = False

# Setting the 2nd input argument as the filename of vulcan output
vul_data = sys.argv[1]
# Setting the 3rd input argument as the species names to be plotted (separated by ,)
plot_spec = sys.argv[2]
# Setting the 4th input argument as the output eps filename
plot_name = sys.argv[3]

plot_dir = vulcan_cfg.plot_dir
# Checking if the plot folder exsists
if not os.path.exists(plot_dir):
    print('The folder `Config.plot_dir` does not exist.')
    print('Directory ', plot_dir, ' created.')
    os.makedirs(plot_dir)

# taking user input species and splitting into separate strings and then converting the list to a tuple
plot_spec = tuple(plot_spec.split(','))
nspec = len(plot_spec)

# These are the "Tableau 20" colors as RGB.
tableau20 = [
    (31, 119, 180),
    (255, 127, 14),
    (44, 160, 44),
    (214, 39, 40),
    (148, 103, 189),
    (140, 86, 75),
    (227, 119, 194),
    (127, 127, 127),
    (188, 189, 34),
    (23, 190, 207),
    (174, 199, 232),
    (255, 187, 120),
    (152, 223, 138),
    (255, 152, 150),
    (197, 176, 213),
    (196, 156, 148),
    (247, 182, 210),
    (199, 199, 199),
    (219, 219, 141),
    (158, 218, 229),
]


# Scale the RGB values to the [0, 1] range, which is the format matplotlib accepts.
for i in range(len(tableau20)):
    r, g, b = tableau20[i]
    tableau20[i] = (r / 255.0, g / 255.0, b / 255.0)

# tex labels for plotting
tex_labels = {
    'H': 'H',
    'H2': 'H$_2$',
    'O': 'O',
    'OH': 'OH',
    'H2O': 'H$_2$O',
    'CH': 'CH',
    'C': 'C',
    'CH2': 'CH$_2$',
    'CH3': 'CH$_3$',
    'CH4': 'CH$_4$',
    'HCO': 'HCO',
    'H2CO': 'H$_2$CO',
    'C4H2': 'C$_4$H$_2$',
    'C2': 'C$_2$',
    'C2H2': 'C$_2$H$_2$',
    'C2H3': 'C$_2$H$_3$',
    'C2H': 'C$_2$H',
    'CO': 'CO',
    'CO2': 'CO$_2$',
    'He': 'He',
    'O2': 'O$_2$',
    'CH3OH': 'CH$_3$OH',
    'C2H4': 'C$_2$H$_4$',
    'C2H5': 'C$_2$H$_5$',
    'C2H6': 'C$_2$H$_6$',
    'CH3O': 'CH$_3$O',
    'CH2OH': 'CH$_2$OH',
    'N2': 'N$_2$',
    'NH3': 'NH$_3$',
    'NO2': 'NO$_2$',
    'HCN': 'HCN',
    'NO': 'NO',
}


with open(vul_data, 'rb') as handle:
    data = pickle.load(handle)

# pressure [bar] or height [km] of the layer centres
vertical = data['atm']['zmco'] / 1e5 if use_height else data['atm']['pco'] / 1e6
vulcan_spec = data['variable']['species']
y_ini = data['variable']['y_ini']
ymix_ini = initial_ratios(Path(vul_data), data['atm'], y_ini)
for color_index, sp in enumerate(plot_spec):
    if color_index == len(tableau20):  # when running out of colors
        tableau20.append(tuple(np.random.rand(3)))

    if sp in tex_labels:
        sp_lab = tex_labels[sp]
    else:
        sp_lab = sp

    column = vulcan_spec.index(sp)
    colour = tableau20[color_index]
    plt.plot(data['variable']['ymix'][:, column], vertical, color=colour, label=sp_lab, lw=1.5)
    plt.plot(ymix_ini[:, column], vertical, color=colour, ls=':', lw=2.5)


plt.ylabel('Height (km)' if use_height else 'Pressure (bar)')
if not use_height:
    plt.gca().set_yscale('log')
plt.ylim((vertical[0], vertical[-1]))
plt.xlabel('Mixing ratio')

peaks = []
for line in plt.gca().lines:
    ratios = line.get_xdata()
    positive = ratios[np.isfinite(ratios) & (ratios > 0)]
    if positive.size:
        peaks.append(positive.max())
if not peaks:
    raise ValueError('The log axis needs a positive mixing ratio in a requested profile.')
plt.gca().set_xscale('log')
plt.xlim(left=min(1e-14, 1e-4 * min(peaks)))
plt.legend(frameon=0, prop={'size': 12}, loc='best')
# handles, labels = plt.gca().get_legend_handles_labels()
# display = range(len(sp_list))
# #Create custom artists
# art0 = plt.Line2D((0,0),(0,0), ls='None')
# Artist1 = plt.Line2D(range(10),range(10), color='black')
# Artist2 = plt.Line2D((0,1),(0,0), color='black', ls='--',lw=1.5)
# plt.legend([Artist1,Artist2],['Equilibrium','Kinetics'], frameon=False, prop={'size':12}, loc='best')

plt.savefig(os.path.join(plot_dir, plot_name + '.png'))
# plt.savefig(plot_dir + plot_name + '.eps')
plt.show()
