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
| [Settling](settling_and_escape.md#particles-fall-through-steam-at-the-speed-of-the-standard-viscosity) | Viscosity of steam from the fall of a particle | `tests/test_build_atm.py::test_steam_has_the_viscosity_of_the_iapws_release` | IAPWS release R12-08[^cite-iapws2008], Table 4 | unit tier; plot pair |
| [Condensation](saturation.md#h2s-has-the-saturation-pressure-of-the-reference-data) | Saturation pressure of H$_2$S | `tests/test_build_atm.py::test_h2s_saturates_at_its_triple_and_boiling_points`, `tests/test_build_atm.py::test_h2s_melts_where_the_law_changes_from_ice_to_liquid` | triple and boiling point of Goodwin (1983)[^cite-goodwin1983], NIST Chemistry WebBook[^cite-nist], ice of Wu et al. (2026)[^cite-wu2026] | unit tier; plot pair |
| [Escape](settling_and_escape.md#hydrogen-escapes-as-fast-as-it-can-diffuse) | Diffusion-limited escape of H | `tests/test_op.py::test_diffusion_limited_escape_takes_the_values_of_the_top_layer` | limiting flux of Hunten (1973)[^cite-hunten1973] | unit tier; one number, no plot |
| [Chemical rates](chemical_rates.md#reactions-balance-at-chemical-equilibrium) | Forward and reverse rates at equilibrium | `tests/test_make_chem_funs.py::test_net_rates_vanish_at_chemical_equilibrium` | detailed balance with the NASA Gibbs energies | unit tier; plot pair |
| [Chemical rates](chemical_rates.md#atoms-have-the-heat-data-of-their-energy-levels) | Heat data of the atoms, share of N($^2$D) | `tests/test_make_chem_funs.py::test_atoms_have_the_heat_data_of_their_energy_levels`, `::test_collisions_leave_the_thermal_share_of_excited_nitrogen` | energy levels of the NIST Atomic Spectra Database[^cite-kramida1999], heats of formation of Cox et al. (1989)[^cite-cox1989] | unit tier; plot pair |
| [Chemical rates](chemical_rates.md#hnco-breaks-up-at-the-measured-rate) | Break-up of HNCO | `tests/test_make_chem_funs.py::test_a_break_up_follows_the_shock_tube_rate` | shock tube rate of Wu et al. (1990)[^cite-wu1990] | unit tier; plot pair |
| [Chemical rates](chemical_rates.md#ch-breaks-up-at-the-measured-rate) | Break-up of CH | `tests/test_make_chem_funs.py::test_a_break_up_follows_the_shock_tube_rate` | shock tube rate of Dean & Hanson (1992)[^cite-dean1992] | unit tier; plot pair |
| [Chemical rates](chemical_rates.md#cs2-is-lost-to-hydrogen-within-a-factor-of-2-of-the-measured-rate) | Loss of CS2 with H | `tests/test_make_chem_funs.py::test_cs2_loss_follows_the_shock_tube_rate` | shock tube rate of Woiki & Roth (1996)[^cite-woiki1996] | unit tier; plot pair |
| [Chemical rates](chemical_rates.md#ch2cn-and-hydrogen-form-ch3cn-at-the-rate-of-a-second-code) | Recombination of CH2CN and H | `tests/test_make_chem_funs.py::test_ch2cn_hydrogen_addition_follows_kinetics` | network of the KINETICS code, archived with Tsai et al. (2023)[^cite-tsai2023] | unit tier; plot pair |
| [Chemical rates](chemical_rates.md#the-rate-of-n-cs-in-the-2025-sulfur-network) | Rate coefficients and heat release for N + CS → S + CN | `tests/test_make_chem_funs.py::test_n_and_cs_react_with_the_published_rate` | UMIST Rate22 estimate for reaction 7456[^cite-millar2024] and Active Thermochemical Tables[^cite-ruscic2024] | unit tier; no plot |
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

Without `--validation-plots`, the fixture renders both versions in memory, compares the data summary with the summaries in both committed plots and writes no files. Commit only the pair of the case you changed, because the bytes match only for the same matplotlib and Pillow versions. The smoke and integration cases need the FastChem executable (`make` in `fastchem_vulcan/`).

[^cite-iapws2008]: International Association for the Properties of Water and Steam, *[Release on the IAPWS Formulation 2008 for the Viscosity of Ordinary Water Substance](https://iapws.org/relguide/viscosity.html)*, IAPWS R12-08, 2008.
[^cite-goodwin1983]: R. D. Goodwin, *Hydrogen sulfide provisional thermophysical properties from 188 to 700 K at pressures to 75 MPa*, National Bureau of Standards report NBSIR 83-1694, 1983. Values as listed in the NIST Chemistry WebBook, <https://webbook.nist.gov/cgi/cbook.cgi?ID=C7783064&Mask=4>.
[^cite-hunten1973]: D. M. Hunten, *[The Escape of Light Gases from Planetary Atmospheres](https://doi.org/10.1175/1520-0469%281973%29030%3C1481%3ATEOLGF%3E2.0.CO%3B2)*, Journal of the Atmospheric Sciences, 30, 1481-1494, 1973. [SciX](https://scixplorer.org/abs/1973JAtS...30.1481H/abstract).
[^cite-marrero1972]: T. R. Marrero, E. A. Mason, *[Gaseous Diffusion Coefficients](https://doi.org/10.1063/1.3253094)*, Journal of Physical and Chemical Reference Data, 1, 3-118, 1972. [SciX](https://scixplorer.org/abs/1972JPCRD...1....3M/abstract).
[^cite-wu2026]: W. Wu, M. T. J. Barwood, P. E. Falloon, X. Xiao, E. F. May, *[An Equation of State for Solid Phase I of H2S](https://doi.org/10.1063/5.0352650)*, Journal of Physical and Chemical Reference Data, 55, 043107, 2026.
[^cite-nist]: E. W. Lemmon, I. H. Bell, M. L. Huber, M. O. McLinden, *[Thermophysical Properties of Fluid Systems](https://doi.org/10.18434/T4D303)*, in NIST Chemistry WebBook, NIST Standard Reference Database Number 69, P. J. Linstrom, W. G. Mallard (eds.), National Institute of Standards and Technology, read on 24 December 2026.
[^cite-cox1989]: J. D. Cox, D. D. Wagman, V. A. Medvedev, *CODATA Key Values for Thermodynamics*, Hemisphere Publishing, New York, 1989. Values as listed at <https://www.codata.info/resources/databases/key1.html>.
[^cite-kramida1999]: A. Kramida, Yu. Ralchenko, J. Reader, NIST ASD Team, *[NIST Atomic Spectra Database](https://doi.org/10.18434/T4W30F)*, NIST Standard Reference Database 78, National Institute of Standards and Technology, 1999. Energy levels as listed in December 2026.
[^cite-dean1992]: A. J. Dean, R. K. Hanson, *[CH and C-atom time histories in dilute hydrocarbon pyrolysis: Measurements and kinetics calculations](https://doi.org/10.1002/kin.550240602)*, International Journal of Chemical Kinetics, 24, 517-532, 1992.
[^cite-wu1990]: C. H. Wu, H. T. Wang, M. C. Lin, R. A. Fifer, *[Kinetics of carbon monoxide and hydrogen-atom production from the decomposition of cyanic acid in shock waves](https://doi.org/10.1021/j100371a028)*, The Journal of Physical Chemistry, 94, 3344-3347, 1990.
[^cite-woiki1996]: D. Woiki, P. Roth, *[A Shock Tube Study of the Reactions of H Atoms with COS, CS2, and H2S](https://doi.org/10.1002/ijch.199600039)*, Israel Journal of Chemistry, 36, 279-283, 1996.
[^cite-tsai2023]: S.-M. Tsai, E. K. H. Lee, D. Powell, P. Gao, X. Zhang, J. Moses, E. Hébrard, O. Venot, V. Parmentier, S. Jordan, R. Hu, M. K. Alam, L. Alderson, N. M. Batalha, J. L. Bean, B. Benneke, C. J. Bierson, R. P. Brady, L. Carone, A. L. Carter, K. L. Chubb, J. Inglis, J. Leconte, M. Line, M. López-Morales, Y. Miguel, K. Molaverdikhani, Z. Rustamkulov, D. K. Sing, K. B. Stevenson, H. R. Wakeford, J. Yang, K. Aggarwal, R. Baeyens, S. Barat, M. de Val-Borro, T. Daylan, J. J. Fortney, K. France, J. M. Goyal, D. Grant, J. Kirk, L. Kreidberg, A. Louca, S. E. Moran, S. Mukherjee, E. Nasedkin, K. Ohno, B. V. Rackham, S. Redfield, J. Taylor, P. Tremblin, C. Visscher, N. L. Wallack, L. Welbanks, A. Youngblood, E.-M. Ahrer, N. E. Batalha, P. Behr, Z. K. Berta-Thompson, J. Blecic, S. L. Casewell, I. J. M. Crossfield, N. Crouzet, P. E. Cubillos, L. Decin, J.-M. Désert, A. D. Feinstein, N. P. Gibson, J. Harrington, K. Heng, T. Henning, E. M.-R. Kempton, J. Krick, P.-O. Lagage, M. Lendl, J. D. Lothringer, M. Mansfield, N. J. Mayne, T. Mikal-Evans, E. Palle, E. Schlawin, O. Shorttle, P. J. Wheatley, S. N. Yurchenko, *[Photochemically produced SO2 in the atmosphere of WASP-39b](https://doi.org/10.1038/s41586-023-05902-2)*, Nature, 617, 483-487, 2023. [SciX](https://scixplorer.org/abs/2023Natur.617..483T/abstract).
[^cite-millar2024]: T. J. Millar, C. Walsh, M. Van de Sande, A. J. Markwick, *[The UMIST Database for Astrochemistry 2022](https://doi.org/10.1051/0004-6361/202346908)*, Astronomy & Astrophysics, 682, A109, 2024. [SciX](https://scixplorer.org/abs/2024A%26A...682A.109M/abstract).
[^cite-ruscic2024]: B. Ruscic, D. H. Bross, *[Active Thermochemical Tables](https://doi.org/10.17038/CSE/2440256)*, version 1.202, Argonne National Laboratory, 2024.
