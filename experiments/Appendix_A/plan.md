# Appendix A timing benchmark

How long does each solver take to reach the same objective gap on the same
data? We compare Primal and Dual from `pcglassoFast` with Carter's `PCGLASSO`,
each from two starting points. The [README](../../README.md#appendix-a-timing-benchmarks)
gives separate instructions for rebuilding the figures from the saved results
and repeating the benchmark.

## Experimental design

[0_parameters.R](0_parameters.R) defines the settings for both the simulations
and the analysis.

| Setting | Value |
| --- | --- |
| Graph structure | `hub_1`, `hub_09`, `AR2`, `random` |
| Dimension $p$ | 50, 100, 150, 200, 250 |
| Sample size | $n = 2p$ |
| Independent instances per graph structure and dimension | $M = 10$ |
| Penalty parameters | $\lambda \in \{0.1, 0.2\}$ and $\alpha \in \{0, 0.5\}$ |
| Primal and Dual stopping tolerance | `tolerance_fast = 1e-8` |
| Carter stopping threshold | `threshold_carter = 1e-5` |
| Additional Dual fit | `strict_tolerance = 1e-10` |
| Outer D–R cycle limit per fit | `max_cycles = 20000` |
| Common target for the time comparison | `target_gap = 1e-4` |

Each solver uses its own stopping rule. We apply the common target to the
recorded histories after the fits finish. A solver can therefore stop normally
without reaching the target.

### Paired instances

[Script 1](1_instances_construction.R) sets seed 1234 and draws independent
Gaussian samples with mean zero and covariance $K_\star^{-1}$. Each sample
matrix $Z$ gives one input matrix $S$ via `cov2cor(crossprod(Z) / n)`.
The hub graphs have hub–leaf partial correlations $1/\sqrt{p}$ and $0.9/\sqrt{p}$. For
`random`, each replication draws a new graph and edge weights. See
[`build_K_star()`](utils.R) for all four constructions.

The 200 saved matrices are shared across the four penalty pairs. For each of
the resulting 800 problems, all three solvers start from both the identity
(`I`) and Carter's default initial precision matrix (`C`). This gives six
paired fits per problem and 4,800 timed fits in total.

### Timing and reference values

[Script 3](3_run_simulations.R) uses [script 2](2_functions_simulations.R) and
[utils.R](utils.R) to run each fit once. The clock starts **before preparing
the starting point**. Each history records `cycle`, `step`, `objective` and
`elapsed` (cumulative seconds) at `start` and after each retained D or R step.
A history can end after D. Both packages report the minimized objective $f$
in the history. Use `fit$history` for Fast and `attr(Theta, "history")` for
Carter. The scripts check the final objective against the returned precision
matrix outside the timed fit.

[Script 4](4_compute_best_values.R) computes a separate $f_{\mathrm{best}}$
for every `(K_structure, p, m, lambda, alpha)`. It selects the final matrix
with the lowest `f_end` among the six timed fits and uses it to initialize
an additional Dual fit. This fit is excluded from the timing comparison.

The reference is the **lowest objective recorded in any of the seven
histories**, including intermediate steps. Thus
`best_value = min(raw_min, reference_min)`. Global optimality is unknown.

## Reading the figures

[Script 5](5_functions_plot.R) defines the timing statistic used by both
[script 6](6_plot.R) and [script 7](7_combine_plots.R). For a fixed graph,
dimension, penalty pair, solver and start, let $f_{m,k}$ and $t_{m,k}$ be
the objective and elapsed time at record $k$ of instance $m$. The time to
reach a target $\varepsilon$ is

$$
T_m(\varepsilon) = \min\{t_{m,k} \mid f_{m,k} - f_{\mathrm{best},m} < \varepsilon\}.
$$

We use the first recorded hit, including the starting point, without
interpolation. A missed target gives $T_m = +\infty$. The analysis floors
finite times at 0.001 seconds to accommodate zero readings on log axes.
The raw histories retain the original times.

The median includes **all ten instances**. It averages the fifth and sixth
ordered times, so at least six hits are needed for a finite median. For
example, `7/10` means that seven instances reached the target and the other
three contributed $+\infty$.

- **[Time to reach each gap](../../outputs/Appendix_A_p250_lambda0_1_alpha0.png).**
  At $p=250$, $\lambda=0.1$ and $\alpha=0$, the horizontal axis shows
  median time in seconds and the vertical axis shows the target gap.
  Both axes are logarithmic. We evaluate 221 targets on the grid
  `10^seq(3, -8, by = -0.05)` and end each curve at its last finite median.
  The dashed line and markers identify $10^{-4}$.
- **[Time versus dimension](../../outputs/Appendix_A_median_time_vs_p.png).**
  The 16 panels show the same median at $\varepsilon=10^{-4}$ as a function
  of $p$. Each panel has its own linear time scale. Labels give the success
  count whenever fewer than ten instances reached the target. An infinite
  median leaves a gap in the line.
  The supplementary [violin plots](plots/type_2/) show only finite times on
  a logarithmic axis.
- **[KKT diagnostics](../../outputs/Appendix_A_kkt_diagnostics.png).**
  Each point represents a timed fit at its **final matrix**. The vertical
  coordinate is $f_{\mathrm{end}} - f_{\mathrm{best}}$. A fit can reach a
  target earlier and finish above it. In this series, both classifications
  agree for all 4,800 fits at $10^{-4}$.

### Stationarity check

[Script 8](8_kkt_diagnostics.R) recomputes the Karush–Kuhn–Tucker (KKT)
residuals for all 5,600 final matrices. Write $\Theta = D R D$ with
$D = \operatorname{diag}(d)$ and $d_i = \sqrt{\Theta_{ii}}$. The script
computes $B = R^{-1} - D S D$ and reports the largest of three residuals.

| Component | Residual |
| --- | --- |
| `kkt_D` | Maximum absolute entry of $(S \circ R)d - (1-\alpha)/d$, with elementwise product and division |
| `kkt_R_nonzero` | Maximum absolute value of $B_{ij} - \lambda\,\operatorname{sign}(R_{ij})$ over $i<j$ with $R_{ij}\ne 0$ |
| `kkt_R_zero` | Maximum of $\max(0, \lvert B_{ij}\rvert - \lambda)$ over $i<j$ with $R_{ij}=0$ |

An empty set of edges contributes zero. For display on log axes, the plot
groups residuals at or below $10^{-7}$ and gaps at or below $10^{-12}$ at
their respective cutoffs. The CSV retains the original values. A small
residual indicates approximate stationarity. It does not establish local or
global optimality.

## Checks on the saved run

The benchmark used R 4.4.0 with 41 workers on AMD EPYC 7413 processors.
Script 3 took about one hour and script 4 about 80 seconds. Both completed
with status `ok` for every fit. The longest timed and reference fits used
13,734 and 201 cycles, respectively. If either script reports a cycle limit,
increase `max_cycles` and repeat scripts 3 and 4 before analyzing the run.

- The 1,591,288 history records yield 4,773 first hits at $10^{-4}$,
  including 1,982 after D and 2,791 after R. Of 480 groups, 472 had ten
  hits and 478 had a finite median.
- Of the 27 misses, 18 were Carter fits from `C` ending at diagonal matrices
  with KKT residuals between $0.008$ and $0.181$. The other nine came from
  all three solvers starting at `I` on the same three `hub_09` instances
  ($m=3,5,10$, $p=250$, $\lambda=0.2$, $\alpha=0$). These nine fits had
  residuals below $7.1 \times 10^{-5}$ and account for the three `7/10`
  labels in that panel.
- The additional Dual fit improved on the best recorded timed objective in
  753 of 800 problems. The minima tied in 36 cases. In the remaining 11,
  `raw_min` was lower by at most $3.17 \times 10^{-10}$. In 134 reference
  fits, an earlier objective was strictly lower than the final one.

## Saved data

Keep the files in [res_data/](res_data/) from the same run together.
The suffix `M10` identifies the number of instances per graph and dimension.

| Script | File | Contents |
| --- | --- | --- |
| 1 | `instances.RData` | 200 input matrices |
| 3 | `raw_M10.csv.gz` | Timed histories, readable directly with `readr::read_csv()` |
| 3 | `metadata_M10.rds` | Settings, run diagnostics and package versions in `session$otherPkgs` |
| 3 | `final_matrices_M10.rds` | All 4,800 final precision matrices and objectives |
| 4 | `reference_fits_M10.rds` | Selected starts, reference histories, matrices and minima |
| 4 | `group_keys_with_best_value_M10.csv` | One reference value per problem |
| 6 | `summary_M10.csv` | Median times and success counts for all 221 targets |
| 6 | `time_to_target_M10.csv` | The 480 rows for the common target |
| 8 | `kkt_diagnostics_M10.csv` | Final gaps and KKT residuals for 4,800 timed and 800 reference fits |
