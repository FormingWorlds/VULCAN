# When a run counts as steady

## What this page checks

A VULCAN run ends when its gases have stopped changing. VULCAN compares each gas now with the same gas at half of the model time, and calls the
run steady when the [change over this last half](../Explanations/basic_equations.md#when-a-run-counts-as-steady) is small. Validation here means that we give
this test a gas whose change we know from an equation, and compare. If this part were wrong, a run could end while its gases still change. PROTEUS would then
take an atmosphere that depends on the moment of the stop, not on the planet. Each case below says why it exists, what it tests, how we know the right answer
and why it matters. The [overview](index.md) lists all cases.

## A relaxing gas is steady only when its last half says so

**Why this check exists.** The solver takes thousands of steps, and near a stiff reaction these steps can become very short. A test that looks back a fixed
number of steps then sees only a moment of the run. Almost nothing changes in a moment, so each gas looks steady.

**What it tests.** A gas falls as $e^{-t/\tau}$ towards 0. Here $t$ is the time in s and $\tau$ the relaxation time in s. We ask VULCAN at 6 run times, from 0.01 $\tau$
to 2 $\tau$, whether the run is steady. The answer must be the same for 2 choices of steps: 200 even steps, and a run that stalls, with 500 of its 626 steps in the last
0.4 % of the time. We repeat this for each of the 2 pairs of limits.

**How we know the right answer.** From $t/2$ to $t$ the gas falls from $e^{-t/(2\tau)}$ to $e^{-t/\tau}$. The change divided by the present value is
$e^{t/(2\tau)} - 1$. This holds for any steps, as long as one of them ends at $t/2$, which is so in both runs. The run is steady when this number is below the limit, 1 % for the strict pair.
Without a step at $t/2$, VULCAN looks back to the step before it. The window is then longer and the change larger, so the run goes on longer; a run of 3 steps tests this.

**Why it matters.** The end state of VULCAN is the chemistry that PROTEUS and the spectra of the planet use.

![Change of a relaxing gas over the last half of the run, for even and for stalled steps, against the law](../assets/validation/steady_state_relaxing_gas.svg#only-light){ width="80%" }
![Change of a relaxing gas over the last half of the run, for even and for stalled steps, against the law](../assets/validation/steady_state_relaxing_gas_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the run time in relaxation times, the vertical axis the change of the gas in percent. The solid line is the law for the
last half of the run. The circles and crosses are the values that VULCAN calculates for even and for stalled steps, and they must lie on this line. The dashed line is the
limit of 1 %: a run below it can end. The dotted line is the change over the last 0.4 % of the time, which is all that the last 500 steps of the stalled run cover. It stays below
the limit up to 2 relaxation times, where the gas still falls.

**Known limit.** VULCAN compares only 2 moments. A gas that swings inside the window and is back at its old value at the end looks steady.

??? info "Test details"
    - Reference: exponential decay over the window of Tsai et al. (2017)[^cite-tsai2017], Eqs. 10 and 11
    - Tolerance: 1e-12 for the change and for its rate; the decision must be right for each run
    - Test id: `tests/test_steady_state.py::test_a_relaxing_gas_is_steady_when_the_last_half_of_the_run_says_so`
    - Command: `pytest tests/test_steady_state.py::test_a_relaxing_gas_is_steady_when_the_last_half_of_the_run_says_so` (add `--validation-plots` to write the plot pair)
    - Related tests in the same file:
        - `test_each_limit_alone_keeps_the_run_going`: the change, its rate, the vertical mixing and the light, each alone
        - `test_the_window_starts_at_the_last_step_before_a_fraction_of_the_time`: random times of the steps, fractions and climate updates, with Hypothesis

## A burst of sulfur is not a steady state

**Why this check exists.** In some cold atmospheres the sulfur gases swing: they stay at one level for a long time, then jump to another. During a jump the solver takes very many
short steps. The run then seems to stand still, although the atmosphere has just changed.

**What it tests.** We use the steps of a real VULCAN run. The atmosphere comes from PROTEUS at 1.13 Myr: 2.2 bar of CO$_2$, CO, N$_2$, H$_2$O and H$_2$, with 894 K at the bottom and 180 K at
the coldest layer. At 0.6 mbar, atomic sulfur jumps from 2 ppm to 11 ppm, stays there for 5,295 steps, and falls back. We ask VULCAN at 29 steps of this burst whether the run is steady,
with the limits that PROTEUS sets, 5 % and 50 %. The test sees only this gas; the run itself needs every gas to be steady.

**How we know the right answer.** We have the rest of the run. The burst ends after 1.0 $\times$ 10$^7$ s, so no moment of it is a steady state. The run becomes steady only at
1.4 $\times$ 10$^{12}$ s, after 7,581 steps, with 1.0 ppm of sulfur at this height. There the test must say so.

**Why it matters.** A run that stops inside the burst gives PROTEUS 11 times too much sulfur at this height. Lower down, at 3.5 mbar, it has 3,300 times too little COS.

![Atomic sulfur in a cold column, and its change over the last half of the run and over the last 100 steps](../assets/validation/steady_state_cold_column.svg#only-light){ width="80%" }
![Atomic sulfur in a cold column, and its change over the last half of the run and over the last 100 steps](../assets/validation/steady_state_cold_column_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The top panel shows the sulfur against the model time. The bottom panel shows how much it changed, on a logarithmic axis. The solid line is the change over the last
half of the run, which VULCAN uses. It stays above 85 % during the whole burst, far above the dashed limit. The dots are the change over the last 100 steps. Most dots of the burst lie below the
limit, and at the dotted line all gases of the column do. After the burst the solid line dips below the limit twice. The run still goes on there, because the test needs every gas and others
still change.

The plot ends near 10$^8$ s. A run with this time as its limit (`runtime`) stops at the first step after it, here at 1.25 $\times$ 10$^8$ s, with a warning that it is not steady.

??? info "Test details"
    - Reference: the end state of the same run, `tests/validation/data/cold_column_sulfur.npz` (network `SNCHO_photo_network_2025.txt`, `rtol` 0.9, 46 layers)
    - Tolerance: 1e-6 for the change; no step of the burst may count as steady, and the last step of the run must
    - Test id: `tests/test_steady_state.py::test_a_gas_in_a_burst_is_not_steady`
    - Command: `pytest tests/test_steady_state.py::test_a_gas_in_a_burst_is_not_steady` (add `--validation-plots` to write the plot pair)

## A new climate starts the test again

**Why this check exists.** VULCAN can ask a climate model for a new temperature during a run. At a higher temperature each layer holds less gas at the same pressure, so all
densities fall at once. This is no chemistry, and the test must not count it.

**What it tests.** The gases of a column keep their mixing ratios. After 10,000 s the climate becomes 1.3 times hotter, and the density of each gas falls by this factor. We then let
the time run on, and note when VULCAN calls the column steady again. There the climate becomes 1.3 times hotter once more.

**How we know the right answer.** Nothing changes after the update, so the change must be 0 as soon as the whole window lies after it. The window is the last half of the time. It
lies after the update when the time has doubled, at 20,000 s. After the second update it does so at 40,000 s.

**Why it matters.** Without this rule, a window that starts before the update would take the fall of the densities for a change of the gases by 30 %. A window of only a few steps would let a
run end before the chemistry has followed the new temperature.

This case is 2 numbers, the times of the second and the third steady state, and has no plot.

??? info "Test details"
    - Reference: a column without chemistry, whose window is known
    - Tolerance: the second steady state comes between 20,000 s and 20,400 s, the third between 40,000 s and 40,400 s, with steps of 100 s; the change stays below 1e-12
    - Test id: `tests/test_op.py::test_a_climate_update_restarts_the_window_of_the_steady_state_test`
    - Command: `pytest tests/test_op.py::test_a_climate_update_restarts_the_window_of_the_steady_state_test`
    - Related tests in the same file:
        - `test_a_climate_update_needs_count_min_steps_before_the_next_steady_state`: `count_min` steps or fewer after an update do not end a run
        - `test_a_small_climate_update_counts_as_a_change_of_the_gases`: a small update that does not start the window again

[^cite-tsai2017]: S.-M. Tsai, J. R. Lyons, L. Grosheintz, P. B. Rimmer, D. Kitzmann, K. Heng, *[VULCAN: An Open-source, Validated Chemical Kinetics Python Code for Exoplanetary Atmospheres](https://doi.org/10.3847/1538-4365/228/2/20)*, The Astrophysical Journal Supplement Series, 228, 20, 2017. [SciX](https://scixplorer.org/abs/2017ApJS..228...20T/abstract).
