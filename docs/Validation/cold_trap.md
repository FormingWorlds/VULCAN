# Water above a cloud

## What this page checks

Water that rises through a cold atmosphere condenses and falls out as rain or snow. Only a little of it passes the coldest place, the cold trap. This page checks how much water VULCAN leaves above such a cloud. Validation here means that we run the code on a column whose answer follows from an equation, and compare. If this part were wrong, a run would have too much or too little water in the upper atmosphere, where light makes the radicals OH, O and H from it. The case below says why it exists, what it tests, how we know the right answer and why it matters. The [overview](index.md) lists all cases.

## Water above the cloud has the limit of the cold trap

**Why this check exists.** VULCAN makes a time step longer as long as its [error](../Explanations/time_steps.md) is small. In a layer with drops, condensation brings the water back to its limit after each step, so VULCAN leaves the error of water out there. If it left this error out above the cloud too, nothing would control the water in those layers. The steps would become much longer than the time of the mixing, less than 0.02 % of the right amount of water would stay, and the run would still end as steady.

**What it tests.** The column holds 50 % steam and 50 % H$_2$ at the start. Its surface has a pressure of 200 bar and 600 K. The temperature falls to 200 K at 0.78 bar and stays constant above, up to 0.1 bar. So the start has far more water than its limit in the cold layers, and at the end water is at its saturation pressure in every layer from the surface to the trap at 0.78 bar. The drops have a radius of 10 µm, and $K_{zz}$ is 10$^5$ cm$^2$/s. The run uses [relaxation](../Explanations/condensation.md#implementation-in-vulcan) (`use_relax`) and the default `dt_max` of 10$^{18}$ s, so `dt_max` limits no step. It runs 2 times: with the default step tolerance (`rtol` = 0.25 at the start; VULCAN raises it to 0.3125 during this run) and with `rtol` = 0.02 and `use_adapt_rtol = False`, which keeps the tolerance at this value.

**How we know the right answer.** Above the trap almost no water forms or is lost, and the drops fall 55 times faster than the eddies mix, so few of them rise there. In a steady state almost no water then flows through these layers, and mixing makes its mixing ratio the same in all of them. This ratio is that of the trap: the saturation pressure of ice at 200 K divided by the gas pressure, 2.13×10$^{-6}$. The few drops that do rise make the exact value 3.5 % larger ([Eq. 24](../Explanations/condensation.md#two-test-columns)). The saturation pressure comes from Ackerman & Marley (2001)[^cite-ackerman2001].

**Why it matters.** The water above the trap sets how much OH, O and H the light can make, and how much hydrogen the planet can lose.

![Mixing ratio of water in a column with a cloud for 2 step tolerances, and its difference from the limit of the cold trap](../assets/validation/cold_trap_water.svg#only-light){ width="95%" }
![Mixing ratio of water in a column with a cloud for 2 step tolerances, and its difference from the limit of the cold trap](../assets/validation/cold_trap_water_dark.svg#only-dark){ width="95%" }

**How to read the plot.** The vertical axis of both panels is the pressure in bar. The left panel shows the mixing ratio of water in the whole column for the 2 runs. The dashed line is the limit of the cold trap. The right panel shows the difference from this limit in %, for the layers from the trap to the top. The dashed lines are the tolerance for the squares (`rtol` = 0.25), the dotted lines the tolerance for the circles (`rtol` = 0.02). The test passes only if all marks lie between their lines; its other limits are in the test details.

**Known limit.** With the default tolerance, the water is 23 % above the limit in the layer above the trap and 34 % below it at the top. These are errors of the long steps: they mix water from below through the trap before it condenses, so the layer above the trap reaches its own saturation pressure and holds a few drops. With `rtol` = 0.02 it is 7 to 8 % above the limit in all layers above the trap, and 3 to 5 % above the exact value. If `use_adapt_rtol` stays on, VULCAN changes the tolerance during the run, and the water is 11 to 15 % above the limit. The case checks relaxation only. For condensation with growth rates see [long steps](../Explanations/condensation.md#long-steps). VULCAN uses the same law for the saturation pressure, so the case does not test this law. The column is a test of the time step and no model of a planet: in its 3 deepest layers, below 130 bar, there are up to about 14 times more water molecules in drops than gas molecules.

??? info "Test details"
    - Reference: the smallest saturation mixing ratio of the column, with the ice law of Ackerman & Marley (2001)[^cite-ackerman2001]
    - Tolerance: 1 % in the trap; 40 % in each layer above it for `rtol` = 0.25, 10 % for `rtol` = 0.02, and at least 2 times less error for 0.02; both runs end as steady
    - Test id: `tests/test_column_runs.py::test_water_above_the_cloud_has_the_limit_of_the_cold_trap`
    - Command: `pytest tests/test_column_runs.py -k cold_trap` (add `--validation-plots` to write the plot pair)
    - Related tests: `tests/test_op.py::test_the_error_of_a_condensing_gas_counts_outside_its_cloud` checks 1 step, for a cloud in each layer and in several layers

[^cite-ackerman2001]: A. S. Ackerman, M. S. Marley, *[Precipitating Condensation Clouds in Substellar Atmospheres](https://doi.org/10.1086/321540)*, The Astrophysical Journal, 556, 872-884, 2001. [SciX](https://scixplorer.org/abs/2001ApJ...556..872A/abstract).
