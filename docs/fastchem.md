<div style="display: flex; align-items: center; gap: 2rem; margin-bottom: 1.5rem;">
  <img src="assets/fastchem_logo_dark.png" width="180" alt="FastChem logo"/>
  <div>
    <h1>FastChem</h1>
    <p>
      VULCAN uses <a href="https://github.com/NewStrangeWorlds/FastChem">FastChem</a>
      to set up the initial chemical composition of the atmosphere before the
      kinetics calculation begins. This page gives a short overview of what
      FastChem is, how it works, and how it is integrated into VULCAN.
    </p>
  </div>
</div>

!!! info "PROTEUS fork"
    A separate fork of FastChem, used elsewhere in the PROTEUS framework (e.g. by AGNI), is maintained at [FormingWorlds/FastChem](https://github.com/FormingWorlds/FastChem).
    VULCAN currently relies on its own embedded copy of FastChem, adapted from FastChem 2.0, rather than this fork. VULCAN may switch to the PROTEUS fork in a future release.


## What is FastChem?

FastChem is an **open-source equilibrium chemistry code** developed by
Daniel Kitzmann, Joachim W. Stock and collaborators. It computes the chemical equilibrium composition of a gas given a temperature, a pressure, and a set of elemental abundances. 

Rather than performing a direct Gibbs free energy minimisation, FastChem
solves the coupled system of equations formed by the **law of mass action**
for every molecule/ion together with the **element conservation equations**. This system is decomposed into a series of one-dimensional non-linear equations which are solved analytically wherever possible and iterated until the whole system converges. This semi-analytical approach makes FastChem fast and numerically robust, even at the low temperatures and high pressures typical of rocky-planet atmospheres.

FastChem is written in object-oriented C++, with a Python wrapper
(`pyFastChem`) for scripting, and is released under the **GNU General Public
License v3.0**.

### Versions

FastChem has been developed through several major versions, each documented
in its own paper:

- **FastChem 1** (Stock et al. (2018)[^cite-stock2018]): the original release, solving the gas-phase equilibrium for neutral and ionised species.
- **FastChem 2** (Stock et al. (2022)[^cite-stock2022]): extended the code from atmospheres with a significant amount of hydrogen to mixtures dominated by other species, such as CO$_2$ or N$_2$, and added an optional Python module.
- **FastChem Cond** (Kitzmann et al. (2024)[^cite-kitzmann2024]): added equilibrium condensation and a rainout approximation, together with thermochemical data for roughly 290 condensate species, enabling cloud-relevant chemistry for cool planets and brown dwarfs.
- **FastChem 4** (Kitzmann et al. (2026)[^cite-kitzmann2026]): a major update focused on robustness and coverage. The thermochemical database is expanded to 800 gas-phase molecules/ions and 511 condensates across 44 elements, adding elements detected in ultra-hot Jupiters such as Sc, Y, Ba and Sr. 

## How VULCAN uses FastChem

VULCAN ships with its own bundled, modified copy of FastChem in the
[`fastchem_vulcan/`](https://github.com/FormingWorlds/VULCAN/tree/main/fastchem_vulcan)
directory. This version is based on the FastChem 2.0 formalism (arbitrary
element compositions), but has been adapted so that its
equilibrium constants are computed from **NASA-9 polynomials**, the form of the
thermochemical data that VULCAN uses for the chemical kinetics network. The 2 codes
read separate files, `fastchem_vulcan/input/nasa9_logK_*.dat` and `thermo/NASA9/`. The
coefficients are the same for most species. They differ for C$_4$, C$_4$H$_2$, HO$_2$, HNO$_3$ and,
with `use_ion = True`, PH$_3$, so for these gases the start is not exactly the equilibrium of the kinetics.

Before running VULCAN for the first time, this bundled copy of FastChem must
be compiled with a C++ compiler:

```bash
cd fastchem_vulcan/
make
```

### Relevant configuration options

| `config.py` option | Description |
| --- | --- |
| `ini_mix = 'eq'` | Use FastChem to compute the initial composition (default). The other options (`const_mix`, `const_lowt`, `vulcan_ini`, `table`) do not run FastChem. |
| `use_solar` | If `True`, use the protosolar elemental abundances of Lodders et al. (2009)[^cite-lodders2009] as they are. If `False`, use the custom abundances below. |
| `O_H`, `C_H`, `N_H`, `S_H`, `He_H`, ... | Elemental abundance ratios (relative to H) for the elements in `atom_list`, used when `use_solar = False`. |
| `fastchem_met_scale` | Scaling factor applied to the solar abundances of elements known to FastChem but not in `atom_list` (e.g. Si, Mg, Ti), used when `use_solar = False`. A value of `0.1` gives these elements 0.1x solar abundance. Helium is not scaled. |
| `use_ion` | Whether ionised species are included in the equilibrium calculation (selects `parameters_ion.dat` vs `parameters_wo_ion.dat`). |
| `atom_list` | The elements that the run tracks. With `use_solar = False`, FastChem takes the abundance of each of them, except hydrogen, from its `*_H` value. |

## Acknowledgements and citation

If you use VULCAN, please also acknowledge FastChem. Depending on which aspects of FastChem are relevant to your work, cite some or all of the papers listed on the [publications page](Reference/bibliography.md).

The FastChem source code is hosted at
[github.com/NewStrangeWorlds/FastChem](https://github.com/NewStrangeWorlds/FastChem) and is
released under the GNU General Public License v3.0 or later. VULCAN uses version 3 of the same licence.

[^cite-stock2018]: J. W. Stock, D. Kitzmann, A. B. C. Patzer, E. Sedlmayr, *[FastChem: A computer program for efficient complex chemical equilibrium calculations in the neutral/ionized gas phase with applications to stellar and planetary atmospheres](https://doi.org/10.1093/mnras/sty1531)*, Monthly Notices of the Royal Astronomical Society, 479, 865-874, 2018. [SciX](https://scixplorer.org/abs/2018MNRAS.479..865S/abstract).
[^cite-stock2022]: J. W. Stock, D. Kitzmann, A. B. C. Patzer, *[FastChem 2: an improved computer program to determine the gas-phase chemical equilibrium composition for arbitrary element distributions](https://doi.org/10.1093/mnras/stac2623)*, Monthly Notices of the Royal Astronomical Society, 517, 4070-4080, 2022. [SciX](https://scixplorer.org/abs/2022MNRAS.517.4070S/abstract).
[^cite-kitzmann2024]: D. Kitzmann, J. W. Stock, A. B. C. Patzer, *[FastChem Cond: equilibrium chemistry with condensation and rainout for cool planetary and stellar environments](https://doi.org/10.1093/mnras/stad3515)*, Monthly Notices of the Royal Astronomical Society, 527, 7263-7283, 2024. [SciX](https://scixplorer.org/abs/2024MNRAS.527.7263K/abstract).
[^cite-kitzmann2026]: D. Kitzmann, J. W. Stock, A. B. C. Patzer, *[FastChem 4: New chemical elements and improved convergence behaviour](https://doi.org/10.48550/arXiv.2605.18264)*, accepted for publication in Astronomy & Astrophysics, arXiv:2605.18264, 2026. [SciX](https://scixplorer.org/abs/2026arXiv260518264K/abstract).
[^cite-lodders2009]: K. Lodders, H. Palme, H. P. Gail, *[Abundances of the elements in the Solar System](https://doi.org/10.1007/978-3-540-88055-4_34)*, Landolt-Börnstein, Group VI Astronomy and Astrophysics, Solar System, 4B, 712-770, 2009. [SciX](https://scixplorer.org/abs/2009LanB...4B..712L/abstract).
