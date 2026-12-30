# Photochemical haze precursors

Clouds and photochemical hazes are ubiquitous across planetary atmospheres, but their
microphysical formation is complex and uncertain. Rather than model particle growth directly,
VULCAN tracks a set of gas-phase **precursor species** as proxies for haze formation
(Section 2.8 of Tsai et al. (2021)[^cite-tsai2021]).

## Precursor selection

The model preferentially considers precursors related to polycyclic aromatic hydrocarbon
(PAH) or nitrile formation. The full precursor set is:

$$\mathrm{C_2H_2,\ C_2H_6,\ C_4H_2,\ C_6H_6,\ HCN,\ HC_3N,\ H_2CN,\ CH_2NH,\ CH_3CN,\ CS_2}$$

- **Benzene (C$_6$H$_6$)** is treated as the key PAH proxy: once the first aromatic ring forms,
  the thermodynamics of attaching further rings changes little, and benzene formation is
  argued to be the rate-limiting step in building complex hydrocarbons.
- **Nitriles** are represented by HCN together with the less abundant H$_2$CN, CH$_2$NH,
  CH$_3$CN, and HC$_3$N. HCN itself is rarely the limiting factor, so the rarer nitriles are
  more indicative of complex-nitrile formation.
- **CS$_2$** represents sulfur-bearing haze precursors, following laboratory work
  (He et al. (2020)[^cite-he2020]).

## Benzene mechanism

The simplified benzene-forming pathway uses propargyl recombination (Frenklach (2002)[^cite-frenklach2002]),

$$\mathrm{C_3H_3 + C_3H_3 \xrightarrow{M} C_6H_6}$$

with $\mathrm{C_3H_3}$ produced from $\mathrm{CH_3 + C_2H \rightarrow C_3H_3 + H}$. The intention is to capture the main
formation pathway at minimum network cost. The networks also hold the supporting species C$_3$H$_2$, C$_3$H$_4$ and
C$_6$H$_5$, for the steps in which a hydrogen atom is removed. The 2025 sulfur network has 2 isomers in place of C$_3$H$_4$.

Light splits benzene along 2 branches, which are poorly constrained. The dominant one is assumed to yield phenyl (C$_6$H$_5$), with
a small share to C$_3$H$_3$ (estimated from Kislov et al. (2004)[^cite-kislov2004]). The file
`thermo/photo_cross/C6H6/C6H6_branch.csv` gives the branching ratio of each. That of the C$_3$H$_3$ branch is 0.15 up to 157 nm, falls to
0.005 at 193 nm and is zero from 206.3 nm on. From 155 to 157 nm the 2 ratios add up to 1.14, and VULCAN does not scale them to 1, so benzene there splits 14 % faster than it absorbs photons. The
excess falls to zero at 193 nm. Below 155 nm the file of the cross sections holds no splitting at all.

## Diagnostic: column density above 1 mbar

The model does not grow particles; instead the **column number density of each precursor
above 1 mbar** is used as the diagnostic of haze-forming potential. Across the irradiated H$_2$-dominated atmospheres studied, HCN is consistently the most
abundant precursor, but this does not by itself imply complex-nitrile formation. HC$_3$N,
C$_4$H$_2$, and C$_6$H$_6$ tend to increase with decreasing temperature, while CH$_3$CN shows
the opposite trend; CS$_2$ (containing no hydrogen) is most favored in hot Jupiter conditions.

## Implementation in VULCAN

As with the [Ti/V chemistry](titanium_vanadium.md), haze precursors require no dedicated code
path: the precursor species and the benzene mechanism are part of the network file and are
integrated like any other species through `chemdf`, and those with cross sections (C$_2$H$_2$, C$_2$H$_6$, C$_4$H$_2$, C$_6$H$_6$, HCN and CS$_2$)
through the photolysis routines. The benzene
cross sections (Boechat-Roberty et al. (2004)[^cite-boechatroberty2004]; Capalbo et al.
(2016)[^cite-capalbo2016]) and photodissociation branches (estimated from Kislov et al.
(2004)[^cite-kislov2004]) are read by [`op.ReadRate.make_bins_read_cross`](../Reference/api/op.md#vulcan.op.ReadRate.make_bins_read_cross) and applied in `compute_J`.


!!! note "Caveat"
    Benzene's photodissociation branches are poorly constrained across their various products, and the predicted abundances of  C$_4$H$_2$ and
    C$_6$H$_6$ are not considered accurate. They serve to assess relative haze-precursor
    trends rather than to predict haze mass.

[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
[^cite-he2020]: C. He, S. M. Hörst, N. K. Lewis, X. Yu, J. I. Moses, P. McGuiggan, M. S. Marley, E. M. R. Kempton, S. E. Moran, C. V. Morley, V. Vuitton, *[Sulfur-driven haze formation in warm CO2-rich exoplanet atmospheres](https://doi.org/10.1038/s41550-020-1072-9)*, Nature Astronomy, 4, 986-993, 2020. [SciX](https://scixplorer.org/abs/2020NatAs...4..986H/abstract).
[^cite-frenklach2002]: M. Frenklach, *[Reaction mechanism of soot formation in flames](https://doi.org/10.1039/b110045a)*, Physical Chemistry Chemical Physics, 4, 2028-2037, 2002. [SciX](https://scixplorer.org/abs/2002PCCP....4.2028F/abstract).
[^cite-kislov2004]: V. V. Kislov, T. L. Nguyen, A. M. Mebel, S. H. Lin, S. C. Smith, *[Photodissociation of benzene under collision-free conditions: An ab initio/Rice-Ramsperger-Kassel-Marcus study](https://doi.org/10.1063/1.1676275)*, The Journal of Chemical Physics, 120, 7008-7017, 2004. [SciX](https://scixplorer.org/abs/2004JChPh.120.7008K/abstract).
[^cite-boechatroberty2004]: H. M. Boechat-Roberty, M. L. M. Rocco, C. A. Lucas, G. G. B. de Souza, *[Absolute differential cross sections for elastic and inelastic electron scattering from benzene with 1 keV impact energy](https://doi.org/10.1088/0953-4075/37/7/008)*, Journal of Physics B: Atomic, Molecular and Optical Physics, 37, 1467-1476, 2004. [SciX](https://scixplorer.org/abs/2004JPhB...37.1467B/abstract).
[^cite-capalbo2016]: F. J. Capalbo, Y. Bénilan, N. Fray, M. Schwell, N. Champion, E. Es-sebbar, T. T. Koskinen, I. Lehocki, R. V. Yelle, *[New benzene absorption cross sections in the VUV, relevance for Titan’s upper atmosphere](https://doi.org/10.1016/j.icarus.2015.10.006)*, Icarus, 265, 95-109, 2016. [SciX](https://scixplorer.org/abs/2016Icar..265...95C/abstract).
