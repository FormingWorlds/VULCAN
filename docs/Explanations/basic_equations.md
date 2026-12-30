# Basic equations and numerics

VULCAN computes how much of each gas sits at each height of an atmosphere. For each species it solves the one-dimensional Eulerian
continuity equation for the number density (Section 2.1 of Tsai et al. (2021)[^cite-tsai2021]): chemistry makes and destroys
molecules, and transport carries them up and down. This page covers the transport flux, its spatial discretization, the time
integration, the step size and the test for a steady state.

## Continuity equation

For each species $\text{i}$,

$$\frac{\partial n_{\text{i}}}{\partial t} = P_{\text{i}} - L_{\text{i}} - \frac{\partial \Phi_{\text{i}}}{\partial z} \tag{1}$$

with $n_{\text{i}}$ the number density (cm$^{-3}$), $P_{\text{i}}$ and $L_{\text{i}}$ the chemical production and
loss rates (cm$^{-3}$ s$^{-1}$), and $\Phi_{\text{i}}$ the vertical transport flux. $P_{\text{i}} - L_{\text{i}}$
is evaluated by `chemdf` in the generated module `chem_funs.py`; see
[chemical networks](chemical_networks.md).

## Transport flux

Assuming hydrostatic balance, the flux combines advection, eddy diffusion, and molecular
plus thermal diffusion (following Chamberlain & Hunten (1987)[^cite-chamberlain1987]):

$$\Phi_{\text{i}} = n_{\text{i}} v
\;-\; K_{zz}\,n_\mathrm{tot}\,\frac{\partial X_{\text{i}}}{\partial z}
\;-\; D_{\text{i}}\left[\frac{\partial n_{\text{i}}}{\partial z}
+ n_{\text{i}}\left(\frac{1}{H_{\text{i}}} + \frac{1+\alpha_T}{T}\frac{\mathrm{d}T}{\mathrm{d}z}\right)\right] \tag{2}$$

where $v$ is the vertical wind, $K_{zz}$ the eddy diffusion coefficient, $D_{\text{i}}$ the molecular
diffusion coefficient, $X_{\text{i}} = n_{\text{i}}/n_\mathrm{tot}$ the mixing ratio, $H_{\text{i}} = k_B T/(m_{\text{i}} g)$ the
species scale height, and $\alpha_T$ the thermal diffusion factor. The four contributions are,
in order: advection along the wind, eddy diffusion smearing out compositional gradients,
molecular diffusion driving each species toward its own diffusive equilibrium, and thermal
diffusion (a secondary effect except for light species in the thermosphere). In a cloud whose
water is held, eddy and molecular mixing act on the ratio to the gas without water, see
[held water](held_water.md#rule-2-dry-gas-mixes-by-its-ratio-to-the-dry-gas).

!!! info "Two forms of Equation 2"
    Eq. 2 given above is the version as published in Tsai et al. (2021)[^cite-tsai2021]. In the code, the first term in square brackets is $n_\mathrm{tot}\,\partial X_{\text{i}}/\partial z$ in place of $\partial n_{\text{i}}/\partial z$, and the term in round brackets is $-1/H_0 + 1/H_{\text{i}} + (\alpha_T/T)\,\mathrm{d}T/\mathrm{d}z$, where $H_0 = k_B T/(\bar m g)$ is the
    atmospheric (mean) scale height. The two forms are related by the hydrostatic identity
    $\,n_\mathrm{tot}^{-1}\,\partial n_\mathrm{tot}/\partial z = -1/H_0 - T^{-1}\,\mathrm{d}T/\mathrm{d}z\,$.

## Spatial discretization

The diffusive terms use a **second-order central difference** and the advective term a
**first-order upwind** scheme (Brasseur & Jacob (2017)[^cite-brasseur2017]). On the staggered grid the
flux divergence in layer $\text{j}$ is

$$\frac{\partial \Phi_{\text{i}}}{\partial z}\bigg|_{\text{j}} \approx \frac{\Phi_{\text{i},\,\text{j}+1/2} - \Phi_{\text{i},\,\text{j}-1/2}}{\Delta z_{\text{j}}} \tag{3}$$

Substituting Eq. (2) into Eq. (1) gives a system of ordinary differential equations (ODEs) in time, one per species in each layer.
For a species with number density $y_{\text{j}}$ in layer $\text{j}$, the transport contribution to $\mathrm{d}y_{\text{j}}/\mathrm{d}t$ has the form

$$A_{\text{j}} y_{\text{j}} + B_{\text{j}+1} y_{\text{j}+1} + C_{\text{j}-1} y_{\text{j}-1}$$

The coefficients $A$, $B$ and $C$ multiply the densities in the layer itself, the layer above and the layer below, respectively.
See [boundary conditions](boundary_conditions.md) for the first and last layers.

### Implementation in VULCAN

The transport operator is assembled in [`op.ODESolver`](../Reference/api/op.md#vulcan.op.ODESolver), with 3 variants selected at
runtime in [`Ros2.solver`](../Reference/api/op.md#vulcan.op.Ros2.solver) according to the [config flags](../Reference/config.md):

| Method | `use_moldiff` | `use_settling` | `use_vm_mol` |
|---|---|---|---|
| `diffdf_no_mol` | `False` | `False`, or `True` with an empty `non_gas_sp` | `False` |
| `diffdf` | `True` | `False` | `False` |
| `diffdf_settling` | `True` | `True` | `False` |

A run with `use_vm_mol = True`, the upwind scheme for molecular diffusion, stops with an error before it integrates, because this scheme is still in development. So does a run with `use_settling = True`, `use_moldiff = False` and a species in `non_gas_sp`.

The upwind advection uses the `(vz>0)` and `(vz<0)` masks.
[`build_atm.Atm.f_mu_dz`](../Reference/api/build_atm.md) computes the interface spacing $\Delta z_{\text{i}}$ (`dzi`).
With molecular diffusion it also computes the interface temperature $T_{\text{i}}$ (`Ti`) and pressure scale height $H_{p,\text{i}}$ (`Hpi`).
Here the subscript $\text{i}$ denotes an interface.

### Molecular and thermal diffusion coefficients

[`build_atm.Atm.mol_diff`](../Reference/api/build_atm.md) computes the molecular diffusion coefficients $D_{zz}$ ($D_{\text{i}}$ for species $\text{i}$ in Eq. 2)
and the thermal diffusion factors $\alpha_T$. It scales a reference binary diffusion coefficient of the background gas
`atm_base` (H$_2$, N$_2$, O$_2$ or CO$_2$) by molecular mass.
Appendix A of Tsai et al. (2021)[^cite-tsai2021] takes this reference from Marrero & Mason (1972)[^cite-marrero1972]
for H$_2$ and from Banks & Kockarts (1973)[^cite-banks1973] for N$_2$ and CO$_2$. The code differs in 2 places: an O$_2$ background takes
the coefficient of the CO$_2$ case of the paper, $7.51\times10^{16}\,T^{0.759}$, and a CO$_2$ background takes $2.15\times10^{17}\,T^{0.750}$.

The thermal diffusion factor $\alpha_T$ says how strongly a temperature gradient moves a gas. With the sign used in the code, a gas with a positive factor moves towards the colder side. The factor depends on the background gas:

| Gas | H$_2$ background | N$_2$, O$_2$ or CO$_2$ background |
|---|---|---|
| H | $-0.1$ | $-0.25$ |
| H$_2$ | 0 | $-0.25$ |
| He | 0.145 | $-0.25$ |
| Ar | 0.25 | 0.17 |
| every other gas heavier than He | 0.25 | 0 |

Appendix A of Tsai et al. (2021)[^cite-tsai2021] gives the value for He in H$_2$.

### The molecular flux at an interface

How does the code make sure that 2 neighbouring layers agree on the molecular flux between them? Each interface flux enters 2 equations, that of the layer below with a minus sign and that of the layer above with a plus sign, so both must use the same numbers.

For the interface $\text{j}+1/2$ between layers $\text{j}$ and $\text{j}+1$, the gravity part of the upward flux of Eq. (2) pairs the density of each layer with the gravity $g$ of that layer:

$$-\frac{D_{\text{i}}}{2\,k_B T_{\text{j}+1/2}}\left(n_{\text{i},\text{j}}\, m_{\text{i}}\, g_{\text{j}} + n_{\text{i},\text{j}+1}\, m_{\text{i}}\, g_{\text{j}+1}\right)$$

Here $m_{\text{i}}$ is the mass of one molecule, as in $H_{\text{i}}$ above (the code stores the molar mass in g/mol and divides it by the Avogadro number $N_A$), and $T_{\text{j}+1/2}$ is the interface temperature. The minus sign means that gravity pulls the gas down. The same rule holds in the first and the last layer pair. Tsai et al. (2021)[^cite-tsai2021] Eq. 5, as printed, multiplies this term by the interface mixing ratio $X_{\text{i},\text{j}+1/2}$ alone, which lacks the total density that a number flux needs. The code uses the number densities $n_{\text{i},\text{j}}$, which give the flux its units of molecules cm$^{-2}$ s$^{-1}$, and it averages the products of density and gravity of the 2 layers instead of multiplying interface means.

For transport alone and with no flux through the top and the bottom, the sum of $w_{\text{j}}\,\mathrm{d}n_{\text{i},\text{j}}/\mathrm{d}t$ over all layers is then zero for every species. Here $w_{\text{j}}$ is the width that the transport equations give layer $\text{j}$. It is the mean distance from its centre to the centres of its 2 neighbours. At either end it is the distance to the only neighbouring centre. These widths differ from the layer thicknesses of the grid, most near the ends of the column, so this sum is not the column over the layer thicknesses.

**Where this is checked.** [Atoms in a closed column](../Validation/molecular_diffusion.md).

## Time integration

The stiff ODE system is integrated with a **second-order Rosenbrock** method of Verwer et al. (1999)[^cite-verwer1999] in
[`op.Ros2.solver`](../Reference/api/op.md#vulcan.op.Ros2.solver). For $\mathrm{d}n/\mathrm{d}t = f(n)$,
explicit (forward-Euler) differencing is cheap but unstable at the large steps stiff chemistry
needs, while fully implicit (backward-Euler) differencing is stable but requires an expensive
Newton-Raphson iteration for $n_{\text{k}+1}$. The Rosenbrock method is *linearly implicit*: it uses
the Jacobian $J \equiv \partial f/\partial n$ directly, avoiding iteration. The two-stage,
second-order scheme is

$$n_{\text{k}+1} = n_{\text{k}} + \tfrac{3}{2}\Delta t\, g_1 + \tfrac{1}{2}\Delta t\, g_2 \tag{4}$$

$$(I - \gamma \Delta t J)\,g_1 = f(n_{\text{k}}), \qquad
(I - \gamma \Delta t J)\,g_2 = f(n_{\text{k}} + \Delta t\, g_1) - 2 g_1 \tag{5}$$

with $\gamma = 1 + 1/\sqrt{2}$. Verwer et al. (1999)[^cite-verwer1999] recommend this method for
its stability over large stepsizes, which suits the needs of chemical kinetics. Both stages
share the same left-hand-side matrix

$$\mathrm{LHS} = \frac{1}{\gamma\,\Delta t}\,I - J \tag{6}$$

so it is factored only once per step. The chemical part of $J$ is **analytic** (generated
symbolically by [`make_chem_funs.make_jac`/`make_neg_jac`](../Reference/api/make_chem_funs.md#vulcan.make_chem_funs.make_jac)
into `chem_funs.symjac`/`neg_symjac`); the transport part is added in the `lhs_jac_*` methods.
The combined block-tridiagonal matrix is stored in banded form. `Ros2.band_lu` factors it with
the LAPACK routine `dgbtrf`, and `Ros2.band_solve` solves each of the 2 stages with `dgbtrs`.

## Step-size control

How long can one time step be? VULCAN lengthens the step when the error of the last step is small, and shortens it when the
error is large. It repeats a step that fails a check.

The step size adapts to the relative truncation error $\mathcal{E} = \max_{\text{i},\text{j}} |n_{\text{k}+1} - n^*_{\text{k}+1}| / n_{\text{k}+1}$, where
$n^*_{\text{k}+1} = n_{\text{k}} + \Delta t\, g_1$ is the embedded first-order estimate. The maximum leaves out

- species with a mixing ratio below `mtol` or a number density below `atol`,
- the bottom layer, when a bottom flux or a fixed bottom mixing ratio is set, and
- with condensation, the condensable gases, their condensates and the species held by `fix_species`.

The step size follows from this error in [`Ros2.step_size`](../Reference/api/op.md#vulcan.op.Ros2.step_size):
 
$$\Delta t_{\text{k}+1} = \Delta t_{\text{k}} \cdot \mathrm{clamp}\!\left(0.9\,(\mathrm{rtol}/\mathcal{E})^{1/2},\ r_{\min},\ r_{\max}\right) \tag{7}$$
 
where `rtol` is the desired relative tolerance and 0.9 is a safety factor. The step-change
factor is bounded to $[r_{\min}, r_{\max}] = [0.5,\ 2]$ (the config parameters `dt_var_min`
and `dt_var_max`) and the step itself to $[10^{-8},\ 10^{18}]$ s (`dt_min`, `dt_max`).

After each step the code sets the negative number densities to zero in each layer whose gas has a positive total density; with
ions, a negative density of the electrons can stay. It then rejects the step and repeats it with a smaller step size if

- $\mathcal{E} > \mathrm{rtol}$,
- a negative number density is left, or
- the total of an element changed in this step by `loss_eps` times its amount at the start of the run, or more. A climate update
  scales this start amount with the density of the gas.

If the smaller step size falls below `dt_min`, the run stops for a non-finite error or a shortage of water below a held cloud.
Otherwise the code warns, keeps the mixing ratios of the rejected step and advances the time by `dt_min`. A run with many of these warnings is not reliable.

## When a run is steady

When can the integration stop? VULCAN compares the gas now with the gas at an earlier step. The run is steady when the mixing ratios
changed little, and slowly, in between.

The test is in [`op.Integration`](../Reference/api/op.md#vulcan.op.Integration.conv) and follows the criteria of
Tsai et al. (2017)[^cite-tsai2017]. It starts after the time `trun_min` and after `count_min` steps. The look-back window runs
from $f\tau$ to the current integration time $\tau$, with $f$ set by `st_factor`:

$$\Delta\hat{n} \equiv \max_{\text{i},\text{j}} \frac{|n_{\text{i},\text{j},\text{k}} - n_{\text{i},\text{j},\text{k}'}|}{n_{\text{i},\text{j},\text{k}}},
\qquad \Delta t \equiv t_{\text{k}} - t_{\text{k}'} \tag{8}$$

Here $\text{k}$ is the current step and $\text{k}'$ the earlier step whose time is nearest to $f\tau$, with 2 limits:

- it is one of the last `conv_step` steps,
- it is not before the last climate update that changed the temperature by more than `agni_T_rtol`.

$\Delta t$ is the length of the look-back window, not the step size of Eq. (7). The maximum leaves out

- species with a mixing ratio below `mtol_conv` or a number density below `atol`, so that traces do not decide,
- the species in `conver_ignore`, and
- with condensation, the species in `non_gas_sp`.

The variation $\Delta\hat{n}$ and its rate $\Delta\hat{n}/\Delta t$ must both fall below one pair of limits:

| Pair | Limit of $\Delta\hat{n}$ | Limit of $\Delta\hat{n}/\Delta t$ |
|---|---|---|
| primary | `yconv_cri` | `slope_cri` |
| relaxed | `yconv_min` | $\min_{\text{j}} K_{zz,\text{j}}/(0.1\,H_{p,\text{j}})^2$, kept between $10^{-10}$ and $10^{-8}$ s$^{-1}$ |

Here $H_{p,\text{j}}$ is the pressure scale height of layer $\text{j}$, so the rate limit of the relaxed pair follows the timescale of the vertical mixing. With photochemistry, the change of the actinic flux must also be below `flux_cri`.

[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
[^cite-chamberlain1987]: J. W. Chamberlain, D. M. Hunten, *Theory of Planetary Atmospheres: An Introduction to Their Physics and Chemistry*, 2nd ed., International Geophysics Series, 36, Academic Press, 1987. [SciX](https://scixplorer.org/abs/1987InGeo..36.....C/abstract).
[^cite-brasseur2017]: G. P. Brasseur, D. J. Jacob, *[Modeling of Atmospheric Chemistry](https://doi.org/10.1017/9781316544754)*, Cambridge University Press, 2017. [SciX](https://scixplorer.org/abs/2017mac..book.....B/abstract).
[^cite-marrero1972]: T. R. Marrero, E. A. Mason, *[Gaseous Diffusion Coefficients](https://doi.org/10.1063/1.3253094)*, Journal of Physical and Chemical Reference Data, 1, 3-118, 1972. [SciX](https://scixplorer.org/abs/1972JPCRD...1....3M/abstract).
[^cite-banks1973]: P. M. Banks, G. Kockarts, *Aeronomy*, Academic Press, 1973. [SciX](https://scixplorer.org/abs/1973aero.book.....B/abstract).
[^cite-verwer1999]: J. G. Verwer, E. J. Spee, J. G. Blom, W. Hundsdorfer, *[A Second-Order Rosenbrock Method Applied to Photochemical Dispersion Problems](https://doi.org/10.1137/s1064827597326651)*, SIAM Journal on Scientific Computing, 20, 1456-1480, 1999. [SciX](https://scixplorer.org/abs/1999SJSC...20.1456V/abstract).
[^cite-tsai2017]: S.-M. Tsai, J. R. Lyons, L. Grosheintz, P. B. Rimmer, D. Kitzmann, K. Heng, *[VULCAN: An Open-source, Validated Chemical Kinetics Python Code for Exoplanetary Atmospheres](https://doi.org/10.3847/1538-4365/228/2/20)*, The Astrophysical Journal Supplement Series, 228, 20, 2017. [SciX](https://scixplorer.org/abs/2017ApJS..228...20T/abstract).
