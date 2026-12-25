# Validation

This tab lists the tests that compare VULCAN with an independent result: a published benchmark, an analytical limit or a second implementation. Each case gives its reference, its tolerance, its test id and the command that runs it.

## Cases by process

| Process | Case | Test id | Reference | Status |
|---|---|---|---|---|
| [Stellar irradiation](stellar_irradiation.md) | Top-of-atmosphere flux | `tests/test_integration_quick.py::test_top_of_atmosphere_flux_is_diluted_stellar_spectrum` | stellar input file diluted by (R_star / a)^2, interpolated with numpy | integration tier; plot pair |
| [Molecular diffusion](molecular_diffusion.md#the-column-keeps-its-molecules-when-gravity-falls-with-height) | Column budget with gravity that falls with height | `tests/test_op.py::test_molecular_diffusion_conserves_column_variable_gravity` | flux form of the transport equations, zero-flux boundaries | unit tier; plot pair |
| [Molecular diffusion](molecular_diffusion.md#the-flux-vanishes-in-diffusive-equilibrium) | Flux in diffusive equilibrium | `tests/test_op.py::test_molecular_flux_vanishes_in_diffusive_equilibrium` | analytical isothermal equilibrium, second-order convergence | unit tier; plot pair |
| [Molecular diffusion](molecular_diffusion.md#a-heavy-gas-sinks-at-the-measured-rate) | Loss of CO from the top layer of a mixed column | `tests/test_op_smoke.py::test_molecular_diffusion_lets_the_heavy_gas_sink_at_the_known_rate` | diffusion coefficient of Marrero & Mason (1972)[^cite-marrero1972] | smoke tier; one number, no plot |
| [Molecular diffusion](molecular_diffusion.md#pressure-weighted-changes-in-a-chemistry-replay) | Pressure-weighted changes | `tests/test_moldiff_long_runs.py::test_the_replay_pressure_weighted_changes` | chemistry replay with three transport choices | unit tier, stored data, plot pair |
| [Molecular diffusion](molecular_diffusion.md#atom-ratios-in-coupled-runs) | H/O and C/O in coupled runs | `tests/test_moldiff_long_runs.py::test_the_coupled_atom_ratios_at_two_step_limits` | initial atmosphere and stored final ratios | unit tier, stored data, plot pair |
| [Settling](settling_and_escape.md#a-drop-falls-at-the-velocity-of-stokes) | Fall velocity of a drop in H$_2$ | `tests/test_op.py::test_a_particle_falls_at_the_stokes_velocity` | law of Stokes, viscosity from the NIST Chemistry WebBook[^cite-nist] | unit tier; one number, no plot |
| [Escape](settling_and_escape.md#hydrogen-escapes-as-fast-as-it-can-diffuse) | Diffusion-limited escape of H | `tests/test_op.py::test_diffusion_limited_escape_takes_the_values_of_the_top_layer` | limiting flux of Hunten (1973)[^cite-hunten1973] | unit tier; one number, no plot |
| [Chemical rates](chemical_rates.md#reactions-balance-at-chemical-equilibrium) | Forward and reverse rates at equilibrium | `tests/test_make_chem_funs.py::test_net_rates_vanish_at_chemical_equilibrium` | detailed balance with the NASA Gibbs energies | unit tier; plot pair |
| [Chemical rates](chemical_rates.md#hnco-breaks-up-at-the-measured-rate) | Break-up of HNCO | `tests/test_make_chem_funs.py::test_hnco_dissociation_follows_the_shock_tube_rate` | shock tube rate of Wu et al. (1990)[^cite-wu1990] | unit tier; plot pair |
| [Chemical rates](chemical_rates.md#ch2cn-and-hydrogen-form-ch3cn-at-the-rate-of-a-second-code) | Recombination of CH2CN and H | `tests/test_make_chem_funs.py::test_ch2cn_hydrogen_addition_follows_kinetics` | network of the KINETICS code, archived with Tsai et al. (2023)[^cite-tsai2023] | unit tier; plot pair |
| [Rare gases](rare_gases.md#a-rare-gas-in-steam-has-the-exact-solution) | One step of a layer with 57 % water | `tests/test_linear_solve.py::test_rare_gases_of_a_steam_layer_have_the_exact_solution` | the same system solved with 50 digits | unit tier; plot pair |
| [Rare gases](rare_gases.md#rare-gases-balance-the-reactions-that-control-them) | HC$_3$N and C$_6$H$_6$ in the deep layers | `tests/test_column_runs.py::test_rare_gases_balance_the_fast_reaction_pair_that_controls_them` | detailed balance | slow tier; plot pair |
| [Long runs](rare_gases.md#starts-that-differ-by-round-off-end-in-the-same-state) | 3 starts that differ by round-off, and a column with 5 % water | `tests/test_column_runs.py::test_starts_that_differ_by_round_off_have_the_same_end`, `::test_a_column_with_5_percent_water_reaches_its_steady_state` | end state of the same column | slow tier; plot pair |
| [Long runs](rare_gases.md#the-end-state-does-not-depend-on-the-step-tolerance) | `rtol` 0.1 and 0.9 | `tests/test_column_runs.py::test_the_end_state_does_not_depend_on_the_step_tolerance` | end state of the same column | slow tier; plot pair |
| [Long runs](rare_gases.md#the-end-state-does-not-depend-on-the-length-of-the-steps) | Free steps and short steps | `tests/test_column_runs.py::test_the_end_state_does_not_depend_on_the_length_of_the_steps` | end state of the same column | slow tier; plot pair |
| [Long runs](rare_gases.md#a-run-keeps-the-atoms-of-its-column) | Atoms of 9 runs | `tests/test_column_runs.py::test_the_solve_keeps_the_atoms_of_each_column` | conservation of the atoms, counted in 2 ways | slow tier; plot pair |
| [Abundance profiles](hd189733b.md#the-main-gases-have-the-published-abundances) | 13 gases of HD 189733 b | `tests/test_column_runs.py::test_hd189733b_has_the_published_abundances` | table of Tsai et al. (2021)[^cite-tsai2021] | slow tier; plot pair |

## Numerical checks

Two tests compare the linear solvers with `numpy.linalg.solve` on the same matrices, to `rtol=1e-12` (the Thomas test also with `atol=1e-12`, the band test with `atol=0`). They check the numerics of the solver, not the physics, and are not marked as validation cases:

- `tests/test_op.py::test_thomas_vec_matches_dense_solve`: the Thomas algorithm for a tridiagonal system with several right-hand sides.
- `tests/test_op.py::test_band_solve_matches_dense_solve`: the band LU factorisation of the Ros2 solver, with chemistry off.

## Plots written by the tests

A case with a plot pair shows the tested values against their reference in a light and a dark version. The test writes the pair with the same numbers it asserts, through the `validation_plot` fixture of proteus-mpl. These commands write all pairs to `docs/assets/validation/`:

```console
pytest -m reference_pinned tests --validation-plots
pytest tests/test_moldiff_long_runs.py --validation-plots
```

Without `--validation-plots` the tests assert and write nothing. Commit only the pair of the case you changed, because the bytes match only for the same matplotlib and Pillow versions. The smoke and integration cases need the FastChem executable (`make` in `fastchem_vulcan/`).

[^cite-hunten1973]: D. M. Hunten, *[The Escape of Light Gases from Planetary Atmospheres](https://doi.org/10.1175/1520-0469%281973%29030%3C1481%3ATEOLGF%3E2.0.CO%3B2)*, Journal of the Atmospheric Sciences, 30, 1481-1494, 1973. [SciX](https://scixplorer.org/abs/1973JAtS...30.1481H/abstract).
[^cite-marrero1972]: T. R. Marrero, E. A. Mason, *[Gaseous Diffusion Coefficients](https://doi.org/10.1063/1.3253094)*, Journal of Physical and Chemical Reference Data, 1, 3-118, 1972. [SciX](https://scixplorer.org/abs/1972JPCRD...1....3M/abstract).
[^cite-nist]: E. W. Lemmon, I. H. Bell, M. L. Huber, M. O. McLinden, *[Thermophysical Properties of Fluid Systems](https://doi.org/10.18434/T4D303)*, in NIST Chemistry WebBook, NIST Standard Reference Database Number 69, P. J. Linstrom, W. G. Mallard (eds.), National Institute of Standards and Technology, read on 24 December 2026.
[^cite-wu1990]: C. H. Wu, H. T. Wang, M. C. Lin, R. A. Fifer, *[Kinetics of carbon monoxide and hydrogen-atom production from the decomposition of cyanic acid in shock waves](https://doi.org/10.1021/j100371a028)*, The Journal of Physical Chemistry, 94, 3344-3347, 1990.
[^cite-tsai2023]: S.-M. Tsai, E. K. H. Lee, D. Powell, P. Gao, X. Zhang, J. Moses, E. Hébrard, O. Venot, V. Parmentier, S. Jordan, R. Hu, M. K. Alam, L. Alderson, N. M. Batalha, J. L. Bean, B. Benneke, C. J. Bierson, R. P. Brady, L. Carone, A. L. Carter, K. L. Chubb, J. Inglis, J. Leconte, M. Line, M. López-Morales, Y. Miguel, K. Molaverdikhani, Z. Rustamkulov, D. K. Sing, K. B. Stevenson, H. R. Wakeford, J. Yang, K. Aggarwal, R. Baeyens, S. Barat, M. de Val-Borro, T. Daylan, J. J. Fortney, K. France, J. M. Goyal, D. Grant, J. Kirk, L. Kreidberg, A. Louca, S. E. Moran, S. Mukherjee, E. Nasedkin, K. Ohno, B. V. Rackham, S. Redfield, J. Taylor, P. Tremblin, C. Visscher, N. L. Wallack, L. Welbanks, A. Youngblood, E.-M. Ahrer, N. E. Batalha, P. Behr, Z. K. Berta-Thompson, J. Blecic, S. L. Casewell, I. J. M. Crossfield, N. Crouzet, P. E. Cubillos, L. Decin, J.-M. Désert, A. D. Feinstein, N. P. Gibson, J. Harrington, K. Heng, T. Henning, E. M.-R. Kempton, J. Krick, P.-O. Lagage, M. Lendl, J. D. Lothringer, M. Mansfield, N. J. Mayne, T. Mikal-Evans, E. Palle, E. Schlawin, O. Shorttle, P. J. Wheatley, S. N. Yurchenko, *[Photochemically produced SO2 in the atmosphere of WASP-39b](https://doi.org/10.1038/s41586-023-05902-2)*, Nature, 617, 483-487, 2023. [SciX](https://scixplorer.org/abs/2023Natur.617..483T/abstract).
[^cite-tsai2021]: S.-M. Tsai, M. Malik, D. Kitzmann, J. R. Lyons, A. Fateev, E. Lee, K. Heng, *[A Comparative Study of Atmospheric Chemistry with VULCAN](https://doi.org/10.3847/1538-4357/ac29bc)*, The Astrophysical Journal, 923, 264, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...923..264T/abstract).
