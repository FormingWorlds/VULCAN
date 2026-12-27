# Condensation and rainout

Where a gas is colder than its saturation point, part of it turns into drops or ice. These particles fall and leave a drier gas above the cloud. With less gas
there, light splits less of it. VULCAN computes the growth and evaporation of particles of a fixed size, and lets them fall (Section 2.6 of Tsai et al. (2021)[^cite-tsai2021]).

The tutorial [a water cloud](../Tutorials/water_cloud.md) runs a column with condensation. For water that a climate model has already rained out, see [held water](held_water.md).

## Growth rate

For the schematic condensation/evaporation reaction
$A_\mathrm{(gas)} \leftrightarrow A_\mathrm{(particle)}$, the growth rate in the
**continuum regime** (particles larger than the mean free path, Knudsen number $\mathrm{Kn} < 1$)
follows the mass-balance expression (Seinfeld & Pandis (2016)[^cite-seinfeld2016]):

$$\frac{\mathrm{d}n_A}{\mathrm{d}t} = -\frac{D_A\,m_A}{\rho_\text{p}\,r_\text{p}^{2}}\left(n_A - n_A^\mathrm{sat}\right) n_A \tag{20}$$

where $D_A$ and $m_A$ are the molecular diffusion coefficient and mass of gas $A$, $\rho_\text{p}$ and
$r_\text{p}$ the particle density and radius, and $n_A^\mathrm{sat}$ the saturation number density.
A negative value (when $n_A > n_A^\mathrm{sat}$) is condensation; a positive value
(when $n_A < n_A^\mathrm{sat}$) is evaporation.

The rates follow the gas and the temperature. VULCAN computes them before each step, from the state in which the step starts, and after each update of a [climate model](proteus_coupling.md). They need the
diffusion coefficient $D_A$: with `use_moldiff = False` it is 0, and no particle grows or evaporates.

!!! note "Difference from earlier models"
    Hu et al. (2012)[^cite-hu2012] and Rimmer & Helling (2016)[^cite-rimmer2016] use the *kinetic*-regime
    growth rate. VULCAN uses the **continuum** form because, for most applications,
    condensation occurs in the lower atmosphere with micron-size or larger particles.

## Particle settling

Once gas condenses to particles, they fall at the terminal velocity from Stokes' law:

$$v_\text{s} = \frac{2\,r_\text{p}^{2}\,\rho_\text{p}\,g}{9\,\mu} \tag{21}$$

with $\mu$ the atmospheric dynamic viscosity. The slip-correction factor is taken as unity
(large-particle limit).

The code takes $\mu$ in g/(cm s) for the background gas (`atm_base`) and the temperature $T$ in K of the layer:

| Background gas | Viscosity | Source | Range |
|---|---|---|---|
| H$_2$ | $A\,T^{n}/(B+T)$ | Cloutman (2000)[^cite-cloutman2000], Table 1 | 89 to 1098 K |
| N$_2$ | $A\,T^{n}/(B+T)$ | Cloutman (2000), Table 1 | 251 to 1098 K |
| O$_2$ | $A\,T^{n}/(B+T)$ | Cloutman (2000), Table 1 | 273 to 1102 K |
| CO$_2$ | the values of N$_2$ | not in the table of Cloutman (2000) | none |
| H$_2$O | limit of low density | IAPWS release R12-08[^cite-iapws2008], Eq. 11 | 250 to 2500 K |

- **CO$_2$:** the values of N$_2$ are 24 % above the viscosity at low density in the NIST Chemistry WebBook[^cite-nist] at 250 K,
  7 % above it at 500 K and 5 % below it at 1100 K. A viscosity that is 24 % too high makes the fall velocity 1.24 times too low.
- **H$_2$O:** the release holds from 273.16 to 1173.15 K and calls this limit reasonable from 250 to 2500 K. The code adds no
  change with the density and refuses a layer colder than 250 K. No run uses this law at present, because particles cannot
  fall through steam (see the box below). The case
  [particles fall through steam](../Validation/settling_and_escape.md#particles-fall-through-steam-at-the-speed-of-the-standard-viscosity)
  checks the values.

!!! warning "Settling needs molecular diffusion"
    The solver moves particles only together with molecular diffusion. A run with `use_settling = True`, `use_moldiff = False` and
    a species in `non_gas_sp` stops with an error before it starts. The code has no molecular diffusion
    coefficients for a background of H$_2$O, and a run with `atm_base = 'H2O'` and `use_moldiff = True` stops. Particles
    therefore cannot fall through a background of steam in a run.

## Saturation vapor pressures

A gas condenses where it has more molecules than fit beside its own liquid or ice. This limit is the saturation pressure, and it rises steeply with the temperature:
for water by a factor of 22,000 between 200 and 300 K. With an error of 20 % in it, the gas in a cloud holds 20 % too much or too little.

VULCAN uses the curves of AGNI, the climate model of PROTEUS, so that both codes put a cloud at the same height. They are stored in `thermo/saturation/`, 1 file per gas,
with the heat of evaporation beside the pressure. VULCAN does not use the heat. H$_2$SO$_4$ and graphite, which AGNI does not have in this form, keep a formula.

| Gas | Source | Range |
|---|---|---|
| H$_2$O | Wagner & Pruss (2002)[^cite-wagner2002], liquid and ice | 100 to 647.1 K |
| NH$_3$ | liquid: CoolProp (Bell et al. (2014)[^cite-bell2014]); ice: Fray & Schmitt (2009)[^cite-fray2009] | 100 to 405.6 K |
| H$_2$S | the same 2 sources | 100 to 373.1 K |
| S$_2$ | Zahnle et al. (2016)[^cite-zahnle2016] up to 717 K, then the NIST-JANAF tables[^cite-janaf] of S and S$_2$ | 100 to 1313 K |
| S$_8$ | Zahnle et al. (2016) | 100 to 717.2 K |
| H$_2$SO$_4$ | Ayers et al. (1980)[^cite-ayers1980], Eq. 5 for the pure acid | measured from 338 to 445 K |
| C (graphite) | fit to data of NIST for the pressure of C atoms | 500 to 3500 K |

### Limits of the curves

- **Between 2 rows** VULCAN takes the logarithm of the pressure as linear in $1/T$. The rows are closer together where the curve bends, so the pressure changes by at most 0.02 %.
  In gas colder than 100 K the curve goes on with the slope of its first 2 rows.
- **H$_2$O below 190 K:** the ice equation of Wagner & Pruss (2002) holds from 190 K. The standard for colder ice, IAPWS release R14-08[^cite-iapws2011], gives a lower pressure:
  the curve is 0.9 % above it at 150 K, 11 % at 120 K and 41 % at 100 K.
- **S$_2$ and S$_8$ in cold gas:** below 218.7 K for S$_2$ and 152.1 K for S$_8$ the curve stays at 10$^{-20}$ Pa, the lowest pressure of AGNI.
- **H$_2$SO$_4$** is an extrapolation outside its range. Eq. 33 of Kulmala & Laaksonen (1990)[^cite-kulmala1990] includes a larger heat of evaporation in colder gas.
  It gives 0.59 times the value of the code at 250 K and 0.22 times at 200 K.
- **Graphite** agrees within 9 % with the NASA polynomials of C and graphite in `thermo/NASA9/` over the range of the table. The fit is 33 % too high at 5000 K.
- **S$_8$ at 413 K** changes from the solid to the liquid. The 2 formulas do not meet there, as in AGNI: the pressure falls by 0.8 % between 413.0 and 413.1 K, and at 413.3 K it has its value of 413.0 K again.
- **S$_2$:** the curve is the partial pressure of S$_2$ alone above solid or liquid sulfur. The vapour also holds S$_8$ and other molecules.

**Where this is checked.** The page [saturation pressures](../Validation/saturation.md) compares the 5 tables with AGNI, water and H$_2$S with reference data, and a cold steam column with AGNI.

### Gas that is too hot to condense

Above its critical temperature a gas has no liquid, at any pressure. For water this is 647.1 K. The curve of a gas therefore ends at its last temperature, and in a hotter layer
the gas does not condense. Particles that fall into such a layer evaporate as if the gas around them were empty.

S$_2$ would condense strongly just below 1313 K and not at all just above. This jump lets no column settle. As in AGNI, the pressure therefore rises from the curve at 1263 K to
10,000 bar at 1313 K, which ends the condensation gradually. This is a numerical rule and no property of sulfur.

### The same quantity in other PROTEUS modules

| Module | Difference from VULCAN |
|---|---|
| AGNI, commit `a0647c83` | below 0.1 %, tested each night |
| AGNI, commit `ecf205c5` (the version PROTEUS installs) | H$_2$O, S$_2$ and S$_8$: none; H$_2$S: up to 5 %; NH$_3$: 2.7 times higher at 150 K, 19 % lower at 200 K and 72 % lower at 400 K |
| JANUS | H$_2$O: below 3 % from 180 to 300 K, 13 % higher at 350 K, 82 % at 500 K, 136 % at 600 K; NH$_3$: 6 % higher at 200 K, 146 % at 300 K |

JANUS assumes a constant heat of evaporation, which fails near the critical point.

### H2S at the start of a run

H$_2$S has no condensation reaction in the networks of VULCAN. Its saturation pressure is used only with
`use_condense = True` and H$_2$S in `condense_sp`. With `use_ini_cold_trap = True` it then changes the gas at the start of a run,
in 3 steps. A composition from a table or an earlier run stays as it is.

1. It lowers the abundance in each saturated layer to the saturation mixing ratio $p_\mathrm{sat}(T)/p$.
2. It takes the saturated layer with the smallest such ratio, the cold trap, and gives this ratio to every layer above it.
3. It raises the other gases of the layer by the same factor, so that they fill the layer up to its pressure.

Equal parts of H$_2$S and H$_2$ at 170 K and 1 bar become 0.052 of H$_2$S, the limit, and 0.948 of H$_2$. With several gases in `condense_sp`, step 3 of a later gas also raises an earlier one.
VULCAN therefore repeats the 3 steps for all of them in turn, 50 times. Each gas then starts at or below its limit, to 0.01 % in a layer where the limits add up to less than 0.9.
In a layer closer to 1, a gas can start up to 11 % above its limit, and the first steps condense the excess.

With H$_2$S in `fix_species` and `fix_species_from_coldtrap_lev = True`, the saturation pressure also selects, later in the run,
the layers in which H$_2$S is held fixed.

## Implementation in VULCAN

Condensation is driven from [`op.Integration`](../Reference/api/op.md#vulcan.op.Integration) and applied within the transport operator:

- `Integration.conden` updates the rate coefficients of condensation and evaporation before each step
  with Eq. (20), from the gas that the step starts with, and with the masses of `thermo/all_compose.txt`. It does so for each condensation reaction of the network: `H2O -> H2O_l_s`, `NH3 -> NH3_l_s`,
  `H2SO4 -> H2SO4_l`, `S2 -> S2_l_s`, `S8 -> S8_l_s` and `C -> C_s`. A reaction in `remove_list` stays off.
- Settling enters the transport operator and Jacobian through the
  `diffdf_settling` / `lhs_jac_settling` variants when `use_settling` and `use_moldiff` are both `True`; the settling
  velocity is stored in `atm.vs` (computed in `f_mu_dz`).
- An alternative **relaxation** scheme (`h2o_conden_evap_relax`, `nh3_conden_evap_relax`) is
  used for the species in `use_relax`. An implicit Euler step moves super-saturated vapour to the condensate. In a layer below saturation, the same step
  evaporates the condensate, up to saturation or until none is left. The step counts that the condensed gas leaves the layer: of 90 % steam with a limit of 10 %, it takes 89 % of the molecules
  of the layer and not 80 %, so that 10 % of the remaining gas is steam. With both H$_2$O and NH$_3$ in `use_relax`, H$_2$O relaxes first. NH$_3$ that then condenses raises the share of H$_2$O again,
  and the next steps condense this excess.
- Because condensation operates on a short timescale, the code can fix the condensing species
  and condensates after dynamic equilibrium is reached (`fix_species`,
  `fix_species_from_coldtrap_lev`), a quasi-steady-state approach that decouples fast and
  slow processes. By default the whole column of a species in `fix_species` is held fixed; with
  `fix_species_from_coldtrap_lev = True` a gas is held only below its cold trap, and in no layer if it is nowhere saturated,
  while a condensate (a species in `non_gas_sp`) is held in all layers.

### The cold trap of a held gas

With `fix_species_from_coldtrap_lev = True`, which layers does VULCAN hold?

Gas that rises passes every layer of the cloud. Where condensation is fast, a layer lets through at most its saturation mixing ratio. The layer with the
smallest ratio is the cold trap, and it limits the gas above. When VULCAN starts to hold a gas, it takes the saturated layer with the smallest ratio as the trap and holds the
layers below it. The trap layer itself is free. After this moment nothing condenses, evaporates or falls. Without other sources and sinks, the gas above then takes the ratio of the
highest held layer, one layer below the trap. This ratio is larger than that of the trap.

- **Saturated** means a mixing ratio at or above saturation before the relaxation of that step. A fast relaxation puts all layers of the cloud at saturation, where round-off would
  select the layer. Before it, the trap is usually above saturation, because mixing brings gas in from richer layers.
- **The held amounts** are those after the relaxation. The held gas is at saturation only if the time step is much longer than the relaxation time. NH$_3$ relaxes to the condensate
  only up to the layer with its smallest saturation ratio; above this layer the excess stays in the gas.
- **The other gases** mix as before and fill the rest of each held layer.
- **A layer below saturation between 2 saturated layers** does not count. A warm one has a large ratio and is not the trap. The coldest one can be slightly below saturation, for
  example when the time step comes near the mixing time of a layer. The trap is then the saturated layer with the next smallest ratio. If this layer is higher up, the coldest layer is
  held, and it still limits the gas above. If it is lower down, the coldest layer is free, and the gas above takes the larger ratio of a layer further down.

### Limits of a condensing column

A mixing ratio is a number density divided by that of the gas, for a particle as well. The mean molar mass includes the particles, because the gas carries their weight.

- **Each layer has a fixed pressure.** When its gas condenses, the layer shrinks until the gas has the density $p/(k_B T)$ again, with the pressure $p$ and the temperature $T$ of the layer and
  the Boltzmann constant $k_B$. The particles come closer together by the same factor, so a layer keeps its mass and its atoms. In closed layers of 90 % steam at 300 K the ratio of O to H stays the same.
  The atoms of this column change by 0.12 % on a planet of the size of the Earth, because gravity falls with the height.
- **Nearly pure steam reacts to 0.1 K.** The temperature of a layer does not follow the heat of condensation. At 300 K, steam with 0.1 % of another gas loses 85 % of its molecules when the layer
  is only 0.1 K colder than its saturation temperature, and pure steam loses all. VULCAN stops with an error when the particles of a layer hold more than 10$^6$ times the molecules of its gas.
- **Particles that fall out take mass with them.** VULCAN keeps the pressure and fills the layer with its own gas. `atom_loss` is computed before this step and does not count it. A planet that loses a large part of its
  steam as rain has a lower surface pressure afterwards; take that pressure from a climate model, and its cloud with [`hold_water_clouds`](held_water.md).
- **The steady state is that of the gas.** The test for a steady state leaves out the species in `non_gas_sp`. Where nothing carries the particles away, a cloud can still grow
  when the gas is steady and the run ends.

### Relevant parameters

| Parameter | Meaning |
|---|---|
| `use_condense` | enable condensation chemistry |
| `use_settling` | enable gravitational settling |
| `condense_sp` | species allowed to condense |
| `non_gas_sp` | condensate (non-gaseous) species |
| `r_p`, `rho_p` | per-condensate particle radius (cm) and density (g cm$^{-3}$) |
| `humidity` | relative-humidity multiplier applied to the H$_2$O saturation |
| `fix_species`, `start_conden_time`, `stop_conden_time` | quasi-steady-state fixing controls |

[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
[^cite-seinfeld2016]: J. H. Seinfeld, S. N. Pandis, *Atmospheric Chemistry and Physics: From Air Pollution to Climate Change*, 3rd ed., Wiley, 2016.
[^cite-hu2012]: R. Hu, S. Seager, W. Bains, *[Photochemistry in Terrestrial Exoplanet Atmospheres. I. Photochemistry Model and Benchmark Cases](https://doi.org/10.1088/0004-637x/761/2/166)*, The Astrophysical Journal, 761, 166, 2012. [SciX](https://scixplorer.org/abs/2012ApJ...761..166H/abstract).
[^cite-rimmer2016]: P. B. Rimmer, C. Helling, *[A Chemical Kinetics Network for Lightning and Life in Planetary Atmospheres](https://doi.org/10.3847/0067-0049/224/1/9)*, The Astrophysical Journal Supplement Series, 224, 9, 2016. [SciX](https://scixplorer.org/abs/2016ApJS..224....9R/abstract).
[^cite-zahnle2016]: K. Zahnle, M. S. Marley, C. V. Morley, J. I. Moses, *[Photolytic Hazes in the Atmosphere of 51 Eri b](https://doi.org/10.3847/0004-637x/824/2/137)*, The Astrophysical Journal, 824, 137, 2016. [SciX](https://scixplorer.org/abs/2016ApJ...824..137Z/abstract).
[^cite-wagner2002]: W. Wagner, A. Pruß, *[The IAPWS Formulation 1995 for the Thermodynamic Properties of Ordinary Water Substance for General and Scientific Use](https://doi.org/10.1063/1.1461829)*, Journal of Physical and Chemical Reference Data, 31, 387-535, 2002. [SciX](https://scixplorer.org/abs/2002JPCRD..31..387W/abstract).
[^cite-bell2014]: I. H. Bell, J. Wronski, S. Quoilin, V. Lemort, *[Pure and Pseudo-pure Fluid Thermophysical Property Evaluation and the Open-Source Thermophysical Property Library CoolProp](https://doi.org/10.1021/ie4033999)*, Industrial & Engineering Chemistry Research, 53, 2498-2508, 2014.
[^cite-janaf]: *[NIST-JANAF Thermochemical Tables](https://doi.org/10.18434/T42S31)*, NIST Standard Reference Database 13, National Institute of Standards and Technology, 2013. Tables S-004 (liquid S) and S-012 (S$_2$ gas).
[^cite-fray2009]: N. Fray, B. Schmitt, *[Sublimation of ices of astrophysical interest: A bibliographic review](https://doi.org/10.1016/j.pss.2009.09.011)*, Planetary and Space Science, 57, 2053-2080, 2009. [SciX](https://scixplorer.org/abs/2009P%26SS...57.2053F/abstract).
[^cite-ayers1980]: G. P. Ayers, R. W. Gillett, J. L. Gras, *[On the vapor pressure of sulfuric acid](https://doi.org/10.1029/GL007i006p00433)*, Geophysical Research Letters, 7, 433-436, 1980. [SciX](https://scixplorer.org/abs/1980GeoRL...7..433A/abstract).
[^cite-iapws2008]: International Association for the Properties of Water and Steam, *[Release on the IAPWS Formulation 2008 for the Viscosity of Ordinary Water Substance](https://iapws.org/relguide/viscosity.html)*, IAPWS R12-08, 2008.
[^cite-iapws2011]: International Association for the Properties of Water and Steam, *[Revised Release on the Pressure along the Melting and Sublimation Curves of Ordinary Water Substance](https://iapws.org/relguide/MeltSub.html)*, IAPWS R14-08(2011), 2011.
[^cite-kulmala1990]: M. Kulmala, A. Laaksonen, *[Binary nucleation of water-sulfuric acid system: Comparison of classical theories with different H2SO4 saturation vapor pressures](https://doi.org/10.1063/1.459519)*, The Journal of Chemical Physics, 93, 696-701, 1990. [SciX](https://scixplorer.org/abs/1990JChPh..93..696K/abstract).
[^cite-nist]: E. W. Lemmon, I. H. Bell, M. L. Huber, M. O. McLinden, *[Thermophysical Properties of Fluid Systems](https://doi.org/10.18434/T4D303)*, in NIST Chemistry WebBook, NIST Standard Reference Database Number 69, P. J. Linstrom, W. G. Mallard (eds.), National Institute of Standards and Technology, read on 24 December 2026.
[^cite-cloutman2000]: L. D. Cloutman, *[A Selected Library of Transport Coefficients for Combustion and Plasma Physics Applications](https://doi.org/10.2172/793685)*, Lawrence Livermore National Laboratory report UCRL-ID-139893, 2000.
