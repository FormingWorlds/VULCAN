# Validation

This tab lists the tests that compare VULCAN with an independent result: a published benchmark, an analytical limit or a second implementation. Each case gives its reference, its tolerance, its test id and the command that runs it.

## Cases by process

| Process | Case | Test id | Reference | Status |
|---|---|---|---|---|
| [Stellar irradiation](stellar_irradiation.md) | Top-of-atmosphere flux | `tests/test_integration_quick.py::test_top_of_atmosphere_flux_is_diluted_stellar_spectrum` | stellar input file diluted by (R_star / a)^2, interpolated with numpy | integration tier; plot pair |
| [Molecular diffusion](molecular_diffusion.md#the-column-keeps-its-molecules-when-gravity-falls-with-height) | Column budget with gravity that falls with height | `tests/test_op.py::test_molecular_diffusion_conserves_column_variable_gravity` | flux form of the transport equations, zero-flux boundaries | unit tier; plot pair |
| [Molecular diffusion](molecular_diffusion.md#the-flux-vanishes-in-diffusive-equilibrium) | Flux in diffusive equilibrium | `tests/test_op.py::test_molecular_flux_vanishes_in_diffusive_equilibrium` | analytical isothermal equilibrium, second-order convergence | unit tier; plot pair |
| [Molecular diffusion](molecular_diffusion.md#pressure-weighted-changes-in-a-chemistry-replay) | Pressure-weighted changes | `tests/test_moldiff_long_runs.py::test_the_replay_pressure_weighted_changes` | chemistry replay with three transport choices | unit tier, stored data, plot pair |
| [Molecular diffusion](molecular_diffusion.md#atom-ratios-in-coupled-runs) | H/O and C/O in coupled runs | `tests/test_moldiff_long_runs.py::test_the_coupled_atom_ratios_at_two_step_limits` | initial atmosphere and stored final ratios | unit tier, stored data, plot pair |
| [Chemical rates](chemical_rates.md#reactions-balance-at-chemical-equilibrium) | Forward and reverse rates at equilibrium | `tests/test_make_chem_funs.py::test_net_rates_vanish_at_chemical_equilibrium` | detailed balance with the NASA Gibbs energies | unit tier; plot pair |
| [Chemical rates](chemical_rates.md#hnco-breaks-up-at-the-measured-rate) | Break-up of HNCO | `tests/test_make_chem_funs.py::test_hnco_dissociation_follows_the_shock_tube_rate` | shock tube rate of Wu et al. (1990)[^cite-wu1990] | unit tier; plot pair |
| [Chemical rates](chemical_rates.md#cs2-is-lost-to-hydrogen-within-a-factor-of-2-of-the-measured-rate) | Loss of CS2 with H | `tests/test_make_chem_funs.py::test_cs2_loss_follows_the_shock_tube_rate` | shock tube rate of Woiki & Roth (1996)[^cite-woiki1996] | unit tier; plot pair |
| [Chemical rates](chemical_rates.md#ch2cn-and-hydrogen-form-ch3cn-at-the-rate-of-a-second-code) | Recombination of CH2CN and H | `tests/test_make_chem_funs.py::test_ch2cn_hydrogen_addition_follows_kinetics` | network of the KINETICS code, archived with Tsai et al. (2023)[^cite-tsai2023] | unit tier; plot pair |
| Chemical kinetics: abundance profiles | none yet | | | no comparison with a published profile yet |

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

Without `--validation-plots` the tests write nothing. They then also compare a summary of the plotted numbers with the one stored in the committed plots, and a difference fails the test. With the option this comparison does not run. Commit only the pair of the case you changed, because the bytes match only for the same matplotlib and Pillow versions. The integration cases need the FastChem executable (`make` in `fastchem_vulcan/`).

[^cite-wu1990]: C. H. Wu, H. T. Wang, M. C. Lin, R. A. Fifer, *[Kinetics of carbon monoxide and hydrogen-atom production from the decomposition of cyanic acid in shock waves](https://doi.org/10.1021/j100371a028)*, The Journal of Physical Chemistry, 94, 3344-3347, 1990.
[^cite-woiki1996]: D. Woiki, P. Roth, *[A Shock Tube Study of the Reactions of H Atoms with COS, CS2, and H2S](https://doi.org/10.1002/ijch.199600039)*, Israel Journal of Chemistry, 36, 279-283, 1996.
[^cite-tsai2023]: S.-M. Tsai, E. K. H. Lee, D. Powell, P. Gao, X. Zhang, J. Moses, E. Hébrard, O. Venot, V. Parmentier, S. Jordan, R. Hu, M. K. Alam, L. Alderson, N. M. Batalha, J. L. Bean, B. Benneke, C. J. Bierson, R. P. Brady, L. Carone, A. L. Carter, K. L. Chubb, J. Inglis, J. Leconte, M. Line, M. López-Morales, Y. Miguel, K. Molaverdikhani, Z. Rustamkulov, D. K. Sing, K. B. Stevenson, H. R. Wakeford, J. Yang, K. Aggarwal, R. Baeyens, S. Barat, M. de Val-Borro, T. Daylan, J. J. Fortney, K. France, J. M. Goyal, D. Grant, J. Kirk, L. Kreidberg, A. Louca, S. E. Moran, S. Mukherjee, E. Nasedkin, K. Ohno, B. V. Rackham, S. Redfield, J. Taylor, P. Tremblin, C. Visscher, N. L. Wallack, L. Welbanks, A. Youngblood, E.-M. Ahrer, N. E. Batalha, P. Behr, Z. K. Berta-Thompson, J. Blecic, S. L. Casewell, I. J. M. Crossfield, N. Crouzet, P. E. Cubillos, L. Decin, J.-M. Désert, A. D. Feinstein, N. P. Gibson, J. Harrington, K. Heng, T. Henning, E. M.-R. Kempton, J. Krick, P.-O. Lagage, M. Lendl, J. D. Lothringer, M. Mansfield, N. J. Mayne, T. Mikal-Evans, E. Palle, E. Schlawin, O. Shorttle, P. J. Wheatley, S. N. Yurchenko, *[Photochemically produced SO2 in the atmosphere of WASP-39b](https://doi.org/10.1038/s41586-023-05902-2)*, Nature, 617, 483-487, 2023. [SciX](https://scixplorer.org/abs/2023Natur.617..483T/abstract).
