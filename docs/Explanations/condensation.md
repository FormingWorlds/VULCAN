# Condensation and rainout

VULCAN treats condensation and evaporation through a particle growth rate, and lets the
resulting particles fall under gravity (Section 2.6 of Tsai et al. (2021)[^cite-tsai2021]). For water that a climate model has
already rained out, see [held water](held_water.md).

## Growth rate

For the schematic condensation/evaporation reaction
$A_\mathrm{(gas)} \leftrightarrow A_\mathrm{(particle)}$, the growth rate in the
**continuum regime** (particles larger than the mean free path, Knudsen number $\mathrm{Kn} < 1$)
follows the mass-balance expression (Seinfeld & Pandis (2016)[^cite-seinfeld2016]):

$$\frac{\mathrm{d}n_A}{\mathrm{d}t} = -\frac{D_A\,m_A}{\rho_\text{p}\,r_\text{p}^{2}}\left(n_A - n_A^\mathrm{sat}\right) n_A \tag{20}$$

where $D_A$ and $m_A$ are the molecular diffusion coefficient and mass of gas $A$, $\rho_\text{p}$ and
$r_\text{p}$ the particle density and radius, and $n_A^\mathrm{sat}$ the saturation number density.
A negative value (when $n_A > n_A^\mathrm{sat}$) is condensation; a positive value
(when $n_A < n_A^\mathrm{sat}$) is evaporation. For evaporation the code multiplies by the number density of the
condensate in place of the last factor $n_A$, so evaporation stops when no condensate is left.

!!! note "Difference from earlier models"
    Hu et al. (2012)[^cite-hu2012] and Rimmer & Helling (2016)[^cite-rimmer2016] use the *kinetic*-regime
    growth rate. VULCAN uses the **continuum** form because, for most applications,
    condensation occurs in the lower atmosphere with micron-size or larger particles. The
    code also contains the kinetic-regime expression (`rate_c`) for reference, and does not use it.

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

[`build_atm.Atm.sp_sat`](../Reference/api/build_atm.md#vulcan.build_atm.Atm.sp_sat) precomputes the saturation vapor pressure (dyne cm$^{-2}$) for each
condensable species:

| Species | Parameterization |
|---|---|
| H$_2$O | Ackerman & Marley (2001)[^cite-ackerman2001], separate ice ($T<273.0$ K) and liquid branches |
| NH$_3$ | Weast (1971)[^cite-weast1971], as fitted by Ackerman & Marley (2001) |
| H$_2$SO$_4$ | Ayers et al. (1980)[^cite-ayers1980], Eq. 5 for the pure acid, measured from 338 to 445 K |
| S$_2$, S$_8$ | Zahnle et al. (2016)[^cite-zahnle2016], refit from Lyons (2008)[^cite-lyons2008]; piecewise at 413 K |
| C | NIST fit |
| H$_2$S | Giauque & Blue (1936)[^cite-giauque1936], ice from 164.9 to 187.6 K and liquid from 187.6 to 213.2 K |

The H$_2$SO$_4$ law is an extrapolation outside its range. In colder gas the heat of vaporization is larger than in the
measurements. Eq. 33 of Kulmala & Laaksonen (1990)[^cite-kulmala1990] estimates this effect: the pressure becomes 0.59 times the value of the code at 250 K and 0.22 times at 200 K.

The H$_2$S law of the paper gives the pressure in cm Hg, and the code converts it with 76 cm Hg for 1 atm. The case
[saturation pressure of H$_2$S](../Validation/saturation.md#h2s-has-the-saturation-pressure-of-the-reference-data) compares it with
reference data. The code uses the law of the ice up to 187.6 K and that of the liquid at every higher temperature. Above the
critical temperature of H$_2$S, 373 K, no liquid exists; the law still gives a pressure there, and above 596 K this pressure
falls with temperature. Do not list H$_2$S in `condense_sp` for a column with layers hotter than 373 K.

### H2S at the start of a run

H$_2$S has no condensation reaction in the networks of VULCAN. Its saturation pressure is used only with
`use_condense = True` and H$_2$S in `condense_sp`. With `use_ini_cold_trap = True` it then changes the gas at the start of a run,
in 3 steps. If the composition comes from a table or an earlier run, or without `use_ini_cold_trap`, VULCAN does only step 3.

1. It lowers the abundance in each saturated layer to the saturation mixing ratio $p_\mathrm{sat}(T)/p$.
2. It takes the saturated layer with the smallest such ratio, the cold trap, and gives this ratio to every layer above it.
3. It divides the mixing ratios of each layer by the sum of the gases, so that the gases add up to 1 again.

Step 3 raises the ratios of a layer that lost gas, so the layer can end above its saturation mixing ratio. The effect is small for a trace gas and large for a
main gas: equal parts of H$_2$S and H$_2$ at 170 K and 1 bar become 0.095 of H$_2$S, and the limit is 0.053.

With H$_2$S in `fix_species` and `fix_species_from_coldtrap_lev = True`, the saturation pressure also selects, later in the run,
the layers in which H$_2$S is held fixed.

## Implementation in VULCAN

Condensation is driven from [`op.Integration`](../Reference/api/op.md#vulcan.op.Integration) and applied within the transport operator:

- `Integration.conden` updates the rate coefficients of condensation and evaporation with the continuum form of Eq. (20).
  It acts on gases in `condense_sp` outside `use_relax`. With `use_moldiff = False` the rates are zero without a warning.
  It runs after
  each step that began at `start_conden_time` or later, until the species in `fix_species` are held. With the default, an empty
  `fix_species`, it runs to the end. It has one branch per species
  (`H2O → H2O_l_s`, `H2SO4 → H2SO4_l`, `S2/S8 → *_l_s`, `C → C_s`).
  With `S4` in `condense_sp`, the run stops before condensation with `No saturation vapor data for S4`.
  The code for NH$_3$ looks for a
  reaction `NH3 → NH3_l`, but the network with ammonia clouds names the condensate `NH3_l_s`. NH$_3$ therefore
  condenses only with the relaxation scheme below.
- Settling enters the transport operator and Jacobian through the
  `diffdf_settling` / `lhs_jac_settling` variants when `use_settling` and `use_moldiff` are both `True`; the settling
  velocity is stored in `atm.vs` (computed in `f_mu_dz`).
- An alternative **relaxation** scheme (`h2o_conden_evap_relax`, `nh3_conden_evap_relax`) is
  used for the species in `use_relax`. An implicit Euler step moves super-saturated vapor to the condensate. In a layer below saturation, the same step
  evaporates the condensate, up to saturation or until none is left.
- Because condensation operates on a short timescale, the code can fix the condensing species
  and condensates after dynamic equilibrium is reached (`fix_species`,
  `fix_species_from_coldtrap_lev`), a quasi-steady-state approach that decouples fast and
  slow processes. By default the whole column of a species in `fix_species` is held fixed; with
  `fix_species_from_coldtrap_lev = True` a gas is held only below its cold trap, and in no layer if it is nowhere saturated,
  while a condensate (a species in `non_gas_sp`) is held in all layers.

### The cold trap of a held gas

Gas that rises passes every layer of the cloud. Where condensation is fast, a layer lets through at most its saturation mixing ratio, so the layer with the
smallest ratio, the cold trap, limits the gas above. When VULCAN starts to hold a gas, it takes the saturated layer with the smallest ratio as the trap
and holds the layers below it. The trap layer itself is free. With `use_relax` nothing condenses after this moment. Without other sources and
sinks, the gas above then takes the ratio of the highest held layer, one layer below the trap, and this ratio is larger than that of the trap.

- **Saturated** means a mixing ratio at or above saturation before the relaxation of that step. A relaxation that is fast compared with the time step puts all layers of the cloud at
  saturation, where round-off would select the layer. Before it, the trap is usually above saturation, because mixing brings gas in from richer layers.
- **The held amounts** are those after the relaxation, which moves the fraction $a/(1+a)$ of the excess gas to the condensate, with $a$ the time step divided by
  the relaxation time. The held gas is at saturation only if the time step is much longer than the relaxation time. NH$_3$ relaxes to the condensate
  only up to the layer with its smallest saturation ratio; above this layer the excess stays in the gas.
- **A layer below saturation between 2 saturated layers** does not count. A warm one has a large ratio and is not the trap. The coldest one can be
  slightly below saturation, for example when the time step comes near the mixing time of a layer. The trap is then the saturated layer with the
  next smallest ratio. If this layer is higher up, the coldest layer is held, and it still limits the gas above. If it is lower down, the coldest
  layer is free, and the gas above takes the larger ratio of a layer further down.

Non-gaseous (condensate) species are excluded when forming mixing ratios from number
densities (`atm.gas_indx`), so hydrostatic balance is maintained over the gas phase only.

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
[^cite-ackerman2001]: A. S. Ackerman, M. S. Marley, *[Precipitating Condensation Clouds in Substellar Atmospheres](https://doi.org/10.1086/321540)*, The Astrophysical Journal, 556, 872-884, 2001. [SciX](https://scixplorer.org/abs/2001ApJ...556..872A/abstract).
[^cite-weast1971]: R. C. Weast (ed.), *Handbook of Chemistry and Physics*, 52nd ed., CRC Press, 1971.
[^cite-zahnle2016]: K. Zahnle, M. S. Marley, C. V. Morley, J. I. Moses, *[Photolytic Hazes in the Atmosphere of 51 Eri b](https://doi.org/10.3847/0004-637x/824/2/137)*, The Astrophysical Journal, 824, 137, 2016. [SciX](https://scixplorer.org/abs/2016ApJ...824..137Z/abstract).
[^cite-lyons2008]: J. R. Lyons, *[An estimate of the equilibrium speciation of sulfur vapor over solid sulfur and implications for planetary atmospheres](https://doi.org/10.1080/17415990802195615)*, Journal of Sulfur Chemistry, 29, 269-279, 2008.
[^cite-giauque1936]: W. F. Giauque, R. W. Blue, *[Hydrogen Sulfide. The Heat Capacity and Vapor Pressure of Solid and Liquid. The Heat of Vaporization. A Comparison of Thermodynamic and Spectroscopic Values of the Entropy](https://doi.org/10.1021/ja01296a045)*, Journal of the American Chemical Society, 58, 831-837, 1936. [SciX](https://scixplorer.org/abs/1936JAChS..58..831G/abstract).
[^cite-ayers1980]: G. P. Ayers, R. W. Gillett, J. L. Gras, *[On the vapor pressure of sulfuric acid](https://doi.org/10.1029/GL007i006p00433)*, Geophysical Research Letters, 7, 433-436, 1980. [SciX](https://scixplorer.org/abs/1980GeoRL...7..433A/abstract).
[^cite-iapws2008]: International Association for the Properties of Water and Steam, *[Release on the IAPWS Formulation 2008 for the Viscosity of Ordinary Water Substance](https://iapws.org/relguide/viscosity.html)*, IAPWS R12-08, 2008.
[^cite-kulmala1990]: M. Kulmala, A. Laaksonen, *[Binary nucleation of water-sulfuric acid system: Comparison of classical theories with different H2SO4 saturation vapor pressures](https://doi.org/10.1063/1.459519)*, The Journal of Chemical Physics, 93, 696-701, 1990. [SciX](https://scixplorer.org/abs/1990JChPh..93..696K/abstract).
[^cite-nist]: E. W. Lemmon, I. H. Bell, M. L. Huber, M. O. McLinden, *[Thermophysical Properties of Fluid Systems](https://doi.org/10.18434/T4D303)*, in NIST Chemistry WebBook, NIST Standard Reference Database Number 69, P. J. Linstrom, W. G. Mallard (eds.), National Institute of Standards and Technology, read on 24 December 2026.
[^cite-cloutman2000]: L. D. Cloutman, *[A Selected Library of Transport Coefficients for Combustion and Plasma Physics Applications](https://doi.org/10.2172/793685)*, Lawrence Livermore National Laboratory report UCRL-ID-139893, 2000.
