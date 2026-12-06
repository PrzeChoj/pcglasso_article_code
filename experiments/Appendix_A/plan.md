# Experiment: comparison (pcglasso vs pcglassoFast_Dual vs pcglassoFast_Primal)

---

## Fixed settings

### Graph structures
- `K_structure in {hub_1, hub_09, AR2, random}`

Interpretation:
- `hub_1`: hub graph with hub–leaf partial correlation `1 / sqrt(p)`
- `hub_09`: hub graph with hub–leaf partial correlation `0.9 / sqrt(p)`
- `AR2`: AR2 graph
- `random`: random graph

### Dimensions
- `p in {50, 100, 150, 200}`

### Data generation
For each instance `(K_structure, p, m)`:
- sample size: `n = 2p`
- use the fixed `K_star` for `hub_1`, `hub_09` and `AR2`; for `random`, draw a new graph and its edge weights in each replication
- construct `S = S_from_K_star(K_star, n)`

These matrices `S` are generated once, with global seed:
- `set.seed(1234)`

and saved in:
- `./experiments/Appendix_A/res_data/instances.RData`

All solvers, starts and regularization settings use the same `S` within each `(K_structure, p, m)`.

### Regularization
- `lambda in {0.1, 0.2}`
- `alpha in {0, 0.5}`

### Tolerances and cycle limit
- `tolerance_list = exp(seq(log(1e-2), log(1e-8), length.out = 12))`
- `strict_tolerance <- 1e-10` in `0_parameters.R` sets the tolerance for the reference fits in script 5.
- `max_cycles <- 20000` in `0_parameters.R` caps the number of outer D–R cycles per fit for all three solvers in script 3 and for the Dual reference fits in script 5. Script 3 records this limit in the run metadata.

### Configuration and data files

Set the number of independent instances per graph structure and dimension (`M`) and the parameter grid in
`0_parameters.R`. Both the simulation and the analysis read these settings from that file.

Write and read all Appendix A `.RData`, `.rds` and `.csv` files directly in
`experiments/Appendix_A/res_data/`. The filenames shown below are examples for `M = 10`.
If the saved results disagree with the configured settings, stop and report the discrepancy.
For example, identify the configuration and the missing repetition indices.

### Algorithms compared
The experiment compares:
- `pcglasso`
- `pcglassoFast_Dual`
- `pcglassoFast_Primal`

Each algorithm is run with two starting points:
- `starting_point in {C, I}`

Hence there are 6 method variants in total:
1. `pcglasso / C`
2. `pcglasso / I`
3. `pcglassoFast_Dual / C`
4. `pcglassoFast_Dual / I`
5. `pcglassoFast_Primal / C`
6. `pcglassoFast_Primal / I`

### Tolerance mapping
For:
- `pcglassoFast_Dual`
- `pcglassoFast_Primal`

the tolerance is used directly.

For:
- `pcglasso`

the tolerance passed to the solver is:
- `tol_pcglasso = tolerance * pcglasso_tolerance_multiplier`

with
- `pcglasso_tolerance_multiplier = 1000`

### Objective and elapsed time

Each JCGS fit uses the strictest requested tolerance from the start. For each threshold
reached, the solver records the first full outer iteration that satisfies it (`n_iters`)
and the elapsed time in seconds (`time`), including preparation of the starting point.
Thresholds reached in the same iteration have the same time. After timing, the script
computes `f_end` with `pcglasso_goal_function()` on the precision matrix from that iteration
(`Theta` for Carter, `Sinv` for Fast).

In the archived scalar experiment, each tolerance was timed in a separate fit.

---

## Step 1 - Generate instances

Generate and save one input matrix `S` for each `(K_structure, p, m)`.

For each:
- `K_structure in {hub_1, hub_09, AR2, random}`
- `p in {50, 100, 150, 200}`
- `m in {1, ..., M}`

do:
1. set `n = 2p`
2. construct `K_star = build_K_star(p, K_structure)`
3. draw an independent sample and compute `S = S_from_K_star(K_star, n)`

Save all such objects in:
- `./experiments/Appendix_A/res_data/instances.RData`

---

## Step 2 - Run simulations on the full grid

Construct the full parameter grid:
- `p x lambda x alpha x K_structure x solver x starting_point`

Repeat each row `M` times, with instance index `m in {1, ..., M}`.

For every row of this replicated grid:
1. load `S = instances[[K_structure]][[as.character(p)]][[m]]`
2. pass the full decreasing `tolerance_list` to the solver in one call, applying the Carter multiplier as described above
3. save one row per original tolerance with `status`, `time`, `f_end`, `n_iters`, and `error`

Save all raw runs into one file:
- `./experiments/Appendix_A/res_data/raw_M10.csv`

---

## Step 3 - Check results

Check that the raw file contains one row per instance, method variant and tolerance
for each configuration. Check the fit status and that `time`, `f_end` and `n_iters`
are finite. The solvers are deterministic on a fixed input. With independent
samples, `f_end` and `n_iters` can vary across `m`. Keep the instance index until
each objective value has been compared with its own reference.

For each `(p, K_structure, m, lambda, alpha)`, select the lowest `f_end` across
all six solver–start pairs and all recorded tolerances. Script 3 saves the
corresponding precision matrix (`Theta`), solver, start, tolerance and `f_end`
with those keys in `res_data/best_starts_M10.rds`.

---

## Step 4 - Compute benchmark best values

For each:
- `(p, K_structure, m, lambda, alpha)`

compute a reference `best_value`.

The benchmark is obtained as:
- take the smallest observed `f_end` across solvers, starts and tolerances for this instance and penalty pair as `best_value_from_simulations`
- read the matching row from `best_starts_M10.rds` and check its `f_end` against `best_value_from_simulations`
- for every instance and penalty pair, warm-start `pcglassoFast_Dual` from the saved `Theta`, using `R0 = cov2cor(Theta)`, `D0 = sqrt(diag(Theta))` and `tolerance = strict_tolerance`. Record its objective as `best_value_calculated`

and finally:
- `best_value = min(best_value_calculated, best_value_from_simulations)`

Save the resulting table in:
- `./experiments/Appendix_A/res_data/group_keys_with_best_value_M10.csv`

---

## Step 5 - Plot type 1: time vs objective gap

Using `raw_M10.csv` and `group_keys_with_best_value_M10.csv`, for each:
- `(p, K_structure, lambda, alpha)`

construct a scatter plot over all solvers, starting points, and tolerances.
For each raw row, compute `gap = f_end - best_value` using the reference for
the same `(p, K_structure, m, lambda, alpha)`. For each solver, start and tolerance
within the panel, summarize across the `M` instances:

- `time = median(time)`
- `value_shifted = pmax(median(gap), 1e-10)` for the log-scale display

Save the median time and median gap for each point in `summary_M10.csv`.

Plot:
- `x = time`
- `y = value_shifted` on log-scale
- color by algorithm
- shape by starting point

Save one PNG per configuration:
- `./experiments/Appendix_A/plots/type_1/plot_{K_structure}_p{p}_lambda{lambda}_alpha{alpha}.png`

This results in 64 plots.

---

## Step 6 - Plot type 2: tolerance needed to reach near-best objective

Define threshold:
- `thr_f_diff_to_best = 1e-5`

Using raw results and the instance-specific reference, for each:
- `(p, K_structure, m, lambda, alpha, solver, starting_point)`

find the largest tolerance from `tolerance_list`, such that:
- `f_end - best_value < 1e-5`

Call this:
- `tol_found`

Then keep only rows with:
- `tolerance == tol_found`

Compute the median runtime over instances that reached the target. Report the
number that reached it out of all `M` instances. If none reached it, report
`0/M` and leave the median time missing.

Script 6 saves the median time, number of successes and total number of instances
in `time_to_target_M10.csv`, with one row per:
- `(p, K_structure, lambda, alpha, solver, starting_point)`

### Type 2a - Median time vs p
For each graph structure:
- create faceted line plots of `median_time` vs `p`
- facets correspond to `(lambda, alpha)`
- separate curves for algorithm and starting point

Save:
- `./experiments/Appendix_A/plots/type_2/median_time_vs_p_{K_structure}.png`

### Type 2b - Violin plots
For each graph structure:
- create violin plots of runtime distributions versus `p` for successful instances; omit the density for groups with fewer than two times
- facets correspond to `(lambda, alpha)`
- separate violins for algorithm / starting point combinations

Save:
- `./experiments/Appendix_A/plots/type_2/violin_time_vs_p_{K_structure}.png`

---

## Final outputs

The experiment produces:

### Data files
- `instances.RData`
- `raw_M10.csv`
- `metadata_M10.rds`
- `best_starts_M10.rds`
- `summary_M10.csv`
- `time_to_target_M10.csv`
- `group_keys_with_best_value_M10.csv`

### Plots
- type 1: one scatter plot per `(p, K_structure, lambda, alpha)`
- type 2: one median-time plot and one violin plot per `K_structure`
