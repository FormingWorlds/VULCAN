# Tools

- `plot_vulcan.py` plots the mixing ratios of a pickled output file (`.pkl`), see the [first-run tutorial](https://proteus-framework.org/VULCAN/Tutorials/first_run.html).
- `check_coverage_floor.py`, `check_file_sizes.sh`, `check_test_quality.py`, `generate_test_badges.py`, `validate_test_structure.sh` and the folder `agents/` belong to the tests and the CI of this repository.
- The other scripts come from the original VULCAN. Many of them import a file `vulcan_cfg.py` or read `.vul` files, which this version does not have. A `.vul` file is a pickle with the same content as the `.pkl` file, so change the import and the paths in the script before you use it. Some scripts also read values that a run does not save by default, such as `cross_T` or the evolution in time (`save_evolution = True`).
