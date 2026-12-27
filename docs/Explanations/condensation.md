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
(when $n_A < n_A^\mathrm{sat}$) is evaporation.

!!! note "Difference from earlier models"
    Hu et al. (2012)[^cite-hu2012] and Rimmer & Helling (2016)[^cite-rimmer2016] use the *kinetic*-regime
    growth rate. VULCAN uses the **continuum** form because, for most applications,
    condensation occurs in the lower atmosphere with micron-size or larger particles. The
    code does contain a commented-out kinetic-regime expression (`rate_c`) for reference.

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
| H$_2$O | Ackerman & Marley (2001)[^cite-ackerman2001], separate ice ($T<0$ °C) and liquid branches |
| NH$_3$ | Weast (1971)[^cite-weast1971], as fitted by Ackerman & Marley (2001) |
| H$_2$SO$_4$ | Ayers et al. (1980)[^cite-ayers1980], Eq. 5 for the pure acid, measured from 338 to 445 K |
| S$_2$, S$_8$ | Zahnle et al. (2016)[^cite-zahnle2016], refit from Lyons (2008)[^cite-lyons2008]; piecewise at 413 K |
| S$_4$ | Lyons (2008) |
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
in 3 steps. If the composition comes from a table or an earlier run, VULCAN does only step 3.

1. It lowers the abundance in each saturated layer to the saturation mixing ratio $p_\mathrm{sat}(T)/p$.
2. It takes the saturated layer with the smallest such ratio, the cold trap, and gives this ratio to every layer above it.
3. It divides the mixing ratios of each layer by their sum, so that they add up to 1 again.

Step 3 raises the ratios of a layer that lost gas, so the layer can end above its saturation mixing ratio. The effect is small for a trace gas and large for a
main gas: equal parts of H$_2$S and H$_2$ at 170 K and 1 bar become 0.095 of H$_2$S, and the limit is 0.053.

With H$_2$S in `fix_species` and `fix_species_from_coldtrap_lev = True`, the saturation pressure also selects, later in the run,
the layers in which H$_2$S is held fixed.

## Long steps

How long can a time step be before the gas above a cloud is wrong?

With relaxation (`use_relax`) VULCAN finds the length of the steps itself. With growth rates it does this too, as long as the drops fall much faster than the eddies mix. If the eddies hold the drops up, growth rates can give an amount of gas above the cold trap that is wrong by a factor of 10 or more. VULCAN then writes a warning at the start of the run.

**What happens in a step.** With growth rates VULCAN solves mixing, chemistry and condensation together, but the growth rate keeps the value from the end of the step before. If there was too much gas at that moment, the large rate goes on after the gas has reached its limit, and the layer ends with too little gas. Drops that are still there evaporate in the next steps and bring the gas back. If the drops have left the layer, it stays too dry until mixing fills it again.

With relaxation the solver mixes the gases first, and after the step the excess condenses in 1 move: nearly all of it if the step is much longer than the relaxation time, and only a part if it is not. This move cannot take the gas below its limit.

### Which layers set the length of a step

VULCAN takes a shorter step when the [error of a step](time_steps.md) is too large. Inside a cloud the error of a condensing gas does not count, because condensation and evaporation bring the gas back to its limit. A layer belongs to the cloud if gas and drops together have at least 99 % of the saturation density at the end of the step. For H$_2$O this density includes `humidity`. So a layer that lost its drops and dried out in a long step is no longer a cloud. Its error counts, and VULCAN repeats the step with a shorter one if the error is above the tolerance. With growth rates a layer in which nothing condenses or evaporates is no cloud either.

The error counts in all other layers, also in those above the cold trap. It counts everywhere for a gas in `condense_sp` that has neither relaxation nor a condensation reaction in the network. NH$_3$ that relaxes does not condense above its cold trap, so its error counts there while it is above its limit. If H$_2$O and NH$_3$ relax together, VULCAN looks for the cloud of NH$_3$ before the water leaves the gas; in a layer with much steam it can then leave out an error of NH$_3$ that must count. While VULCAN holds a gas (`fix_species`), its error is left out in the held layers only. With `use_botflux` or `use_fix_sp_bot` VULCAN leaves out the errors of all gases in the lowest layer. The error of particles never counts.

This rule is made for the steady state. While a cloud still changes, steps that are shorter than the relaxation time or the growth time can have an error that VULCAN does not see. Use a small `dt_max` if you need the way to the steady state and not only its end.

### When the eddies hold the drops up

The cold trap is the layer with the smallest saturation mixing ratio. All gas on its way up passes this layer. Its drops fall into the layer below in the time

$$t_\text{fall} = \frac{\Delta z}{|v_\text{s}|} \tag{22}$$

with $\Delta z$ the distance between the 2 layers in cm and $v_\text{s}$ the fall velocity of Eq. 21 in cm/s. Eddies mix the 2 layers in the time

$$t_\text{mix} = \frac{\Delta z^2}{K_{zz}} \tag{23}$$

with $K_{zz}$ the mixing coefficient between them in cm$^2$/s. If $t_\text{mix}$ is much longer than $t_\text{fall}$, the drops leave the layer before the eddies can lift them. If it is shorter, the eddies carry the drops up as fast as they fall. The cloud then holds so many drops that 1 step with an old growth rate can condense or evaporate far too much gas, and the test of the error does not see this, because the layer is still a cloud. Two examples:

- **Weak mixing:** layers 17.5 km apart in H$_2$ at 200 K, a gravity of 10 m/s$^2$, drops of 10 µm with 1 g/cm$^3$, and $K_{zz}$ = 10$^5$ cm$^2$/s. The drops fall 3.3 cm in 1 s, so $t_\text{fall}$ = 5.3×10$^5$ s, 6 days, and $t_\text{mix}$ = 3.1×10$^7$ s, 58 times longer.
- **Strong mixing:** the same layers and drops with $K_{zz}$ = 10$^7$ cm$^2$/s. Now $t_\text{mix}$ = 3.1×10$^5$ s is shorter than $t_\text{fall}$.

### Two test columns

The table shows the water vapour of 2 test columns in the layers above the cold trap, for steps without any limit. The numbers are mixing ratios divided by the limit of the trap, its saturation mixing ratio. The column with 50 % steam above a surface at 200 bar has the layers of the [validation case](../Validation/cold_trap.md). The other has 10 % steam above a surface at 10 bar. All runs start with the water above the trap cut to the limit of the trap (`use_ini_cold_trap`). VULCAN then brings the sum of the gases back to its old value, so 1.1 times (10 % steam) and 2 times (50 % steam) this limit stays there. The validation case starts with steam in every layer.

| Column | $K_{zz}$ (cm$^2$/s) | Drop radius (µm) | $t_\text{mix}/t_\text{fall}$ | Right value | Relaxation | Relaxation, `rtol` 0.02 | Growth rates |
|---|---|---|---|---|---|---|---|
| 50 % steam | 10$^5$ | 20 | 223 | 1.01 | 0.66 to 1.23 | 1.09 to 1.11 | 0.85 to 0.96 * |
| 10 % steam | 10$^5$ | 20 | 217 | 1.00 | 1.02 to 1.10 | 1.02 to 1.10 | 0.98 to 1.08 |
| 50 % steam | 10$^5$ | 10 | 56 | 1.03 | 0.66 to 1.23 | 1.07 to 1.09 | 0.93 to 0.94 |
| 10 % steam | 10$^5$ | 10 | 54 | 1.00 | 1.01 to 1.09 | 1.01 to 1.09 | 1.00 to 1.02 * |
| 50 % steam | 10$^5$ | 5 | 14 | 1.15 | 0.66 to 1.23 | 1.15 | 1.03 to 1.41 * |
| 50 % steam | 10$^6$ | 10 | 5.6 | 1.23 to 1.27 | 0.68 to 1.23 | 1.22 to 1.26 | 1.17 to 1.20 * |
| 10 % steam | 10$^6$ | 10 | 5.4 | 1.10 | 1.10 | 1.10 | 1.02 to 1.03 |
| 50 % steam | 1.5×10$^6$ | 10 | 3.7 | 1.23 to 1.37 | 0.73 to 1.23 | 1.22 to 1.38 | 1.22 to 1.24 * |
| 10 % steam | 1.5×10$^6$ | 10 | 3.6 | 1.22 to 1.23 | 1.22 | 1.22 | 1.02 * |
| 50 % steam | 1.75×10$^6$ | 10 | 3.2 | 1.23 to 1.45 | 0.77 to 1.23 | 5.04 to 12 * | 1.23 to 1.29 * |
| 10 % steam | 1.75×10$^6$ | 10 | 3.1 | 1.22 to 1.25 | 1.22 to 1.25 | 1.22 to 1.25 | 1.02 * |
| 50 % steam | 2×10$^6$ | 10 | 2.8 | 1.23 to 1.52 | 0.83 to 1.23 | 5.79 to 12 * | 1.23 to 1.36 * |
| 10 % steam | 2×10$^6$ | 10 | 2.7 | 1.22 to 1.29 | 1.22 to 1.29 | 1.22 to 1.29 | 1.05 * |
| 50 % steam | 2.4×10$^6$ | 10 | 2.3 | 1.23 to 1.60 | 1.23 to 1.50 | 7.00 to 14 * | 0.59 to 1.46 * |
| 10 % steam | 2.4×10$^6$ | 10 | 2.3 | 1.22 to 1.39 | 1.22 to 1.39 | 1.22 to 1.39 | 1.18 to 1.19 * |
| 10 % steam | 3×10$^6$ | 10 | 1.8 | 1.22 to 1.55 | 1.22 to 1.55 | 1.22 to 1.55 | 0.07 to 1.48 * |
| 10 % steam | 10$^6$ | 5 | 1.4 | 1.22 to 1.91 | 1.22 to 1.92 | 1.22 to 1.92 | 0.00 to 2.03 * |
| 10 % steam | 10$^7$ | 10 | 0.5 | 1.22 to 4.97 | 1.22 to 4.95 | 1.22 to 4.95 | 0.00 to 683 |

A star marks a run that did not reach a steady state in 20,000 steps. The run with growth rates in the third row needed 56,655 steps. "Relaxation" and "Growth rates" are runs with the default tolerance; the column "`rtol` 0.02" also has `use_adapt_rtol = False`.

**What the right value is.** It comes from an equation and not from a run. Almost no water forms or is lost near the trap. So in a steady state no net amount of water passes the edge between 2 layers: what the eddies carry up as gas and drops falls down again as drops. With $x$ the gas and $q$ the drops as mixing ratios, $j$ the lower and $j+1$ the upper layer, this gives

$$q_{j+1} = \frac{x_j + q_j - x_{j+1}}{1 + f_j\,t_\text{mix}/t_\text{fall}} \tag{24}$$

with $f_j$ the gas density of the upper layer divided by the mean density of both, and the layers of the start of the run. If $x_j + q_j$ is above the limit of the upper layer, the gas there is at its limit and Eq. 24 gives the drops. If not, all drops evaporate: $x_{j+1} = x_j + q_j$ and $q_{j+1} = 0$. Start at the surface without drops and go up layer by layer; drops at the surface hardly change the result above the trap. If no drops rise above the trap, the result there is 1. If the eddies lift drops, they evaporate there, and the result is larger. In the last row the drops reach every layer above the trap, and the water is at the limit of each layer: 5 times the limit of the trap at the top.

**What relaxation gives.** In the column with 10 % steam it is within 11 % of the right value. In the column with 50 % steam it is between 47 % too low and 22 % too high with the default tolerance, and within 11 % with `rtol` = 0.02, as long as the drops do not pile up.

**Drops can pile up.** VULCAN counts the drops in the weight of a layer. A layer with many drops is thinner, and by Eqs. 22 and 23 the eddies then mix it faster compared with the fall of the drops. So they lift more drops, and the layers above get thinner too. The error of particles never counts, so VULCAN does not see this. In the 3 runs with a star in the column "`rtol` 0.02" the drops reach about 50 times the amount of gas, the steps get shorter and shorter, and the water above the trap is 4 to 8 times the right value. Two more runs of this column ended as steady with a wrong value: with `rtol` = 0.005 the run of the third row had about 70 % too much water at the top, and with `rtol` = 0.02, drops of 5 µm and $K_{zz}$ = 10$^6$ cm$^2$/s there was up to 3.5 times the right value. The weight of the drops is the cause: 3 of these 5 runs, repeated without it, ended as steady within 8.4 % of the right value.

**What growth rates give.** Where $t_\text{mix}$ is at least 3 times $t_\text{fall}$, the water above the trap is within 23 % of the right value, also in the runs that are not steady. In the 2 rows between 2.5 and 3 it still is. In the 2 rows at 2.3, 1 run has 52 % too little water in a layer. Below 2, layers above the trap lose nearly all their water or get far too much, and the run can still end as steady. So the limit of 3 has only a small margin; it is a rule from these runs and not a law. Short steps do not repair this: in the column of the last row, with steps of at most 10$^3$ s, the water at the trap was 14 times too much after 20,000 steps. Inside the cloud the gas swings also in the good runs: at the end of the 2 runs with $K_{zz}$ = 1.5×10$^6$ cm$^2$/s, 1 and 3 cloud layers have less than 5 % of their limit.

### What to set

- **Relaxation** (H$_2$O and NH$_3$): `dt_max` can keep its default. The default tolerance is enough for the column with 10 % steam. For a column with as much steam as the other one, set `rtol` = 0.02 and `use_adapt_rtol = False` if you need the water above the cloud. Then compare this water with Eq. 24, because the drops can pile up. A smaller `rtol` is not always better.
- **Growth rates** (H$_2$O, H$_2$SO$_4$, S$_2$, S$_8$ and C, if the network has their condensation reaction; the last 4 have no relaxation): `dt_max` can keep its default if there is no warning. VULCAN refuses nearly as many steps as it accepts, so a run can need a larger `count_max`. A smaller `dt_max` does not change this: with steps of at most $t_\text{fall}$, VULCAN accepted 9,991 steps and refused 8,481 in the column of the fourth row. Set `trun_min` to about 10 $t_\text{mix}$, so that the eddies have time to act: with the default, 1 of the test runs ended as steady after 0.6 $t_\text{mix}$, before the eddies could change the water above the trap.
- **Read the messages.** At the start of a run VULCAN writes 1 warning with the name of each gas with a growth rate for which $t_\text{mix}$ is less than 3 $t_\text{fall}$ at the cold trap. It takes the layers and gases of the start and does not change `dt_max`. Then use relaxation for H$_2$O and NH$_3$, and do not trust the amount of another gas above its cold trap.
- **Test the result.** Compare the water above the trap with the limit of the trap. If $t_\text{mix}$ is more than 10 times $t_\text{fall}$, the right value is at most 1.2 times this limit in the test columns; for stronger mixing use Eq. 24. This holds for a gas that has no source above the trap.

**PROTEUS** keeps this condensation off by default: its climate model rains the water out, and VULCAN [holds this water](held_water.md). With its option `atmos_chem.vulcan.use_condense = true` every gas in `condense_sp` uses growth rates.

**Where this is checked.** [Water above a cloud](../Validation/cold_trap.md) checks relaxation.

## Implementation in VULCAN

Condensation is driven from [`op.Integration`](../Reference/api/op.md#vulcan.op.Integration) and applied within the transport operator:

- `Integration.conden` updates the condensation/evaporation rate coefficients each step
  using the continuum form of Eq. (20), one branch per species
  (`H2O → H2O_l_s`, `NH3 → NH3_l`, `H2SO4 → H2SO4_l`, `S2/S4/S8 → *_l_s`, `C → C_s`).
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
| `use_relax` | species that relax to saturation after each step, in place of a growth rate (H$_2$O and NH$_3$ only) |
| `dt_max` | longest time step (s); condensation can keep the default, see [long steps](#long-steps) |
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
