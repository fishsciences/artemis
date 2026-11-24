# Parameter-recovery tests

These tests check that the `artemis` models recover the parameters
that generated a data set. Each replicate draws a random study design
and random parameter values. It then simulates Cq values or counts,
fits the model, and records how the posterior compares with the true
values. A single fit cannot pass or fail on its own, because a correct
model still misses the truth some of the time. The checks therefore
look at many fits together.

The tests cover all six models: `eDNA_lm()`, `eDNA_lmer()`,
`eDNA_zinf_lm()`, `eDNA_zinf_lmer()`, `eDNA_count_lm()`, and
`eDNA_count_lmer()`. They take hours to run, so they are not part of
the regular test suite and are left out of the built package.

## How the data are simulated

The simulator in `fuzz_sim.R` is written in base R and does not call
`sim_eDNA_lm()` or `sim_eDNA_lmer()`. If the package simulator and the
models shared a mistake, tests built on the package simulator would
still pass. A separate check in `tests/testthat/test_fuzz.R` confirms
that the two simulators agree.

Each design is sized like the example data set `eDNA_data`. It has
10 to 60 filters with 2 to 6 technical replicates each. It includes 0
to 3 continuous predictors on different scales and sometimes a
treatment factor. Some designs drop the intercept. The mixed models
add random intercepts for filters, sites, or both, and sometimes a
random slope by site. About one design in five uses two or three
standard curves.

There are two modes:

- Calibration mode. Prior settings are drawn at random and passed to
  the fit. The true values are then drawn from those same priors. If
  the model code is correct, the rank of each true value among its
  posterior draws is uniform. This is simulation-based calibration
  (SBC), and the test is exact. Every Cq data set is kept, including
  fully censored ones, because rejecting data sets would bias the
  ranks.
- Realistic mode. True values are drawn from ranges typical of eDNA
  studies, and the fit uses the package's default priors. The checks
  are interval coverage and bias, with looser tolerances, because the
  expected coverage is only approximate. Data sets with no censored
  values or more than 85% censored values are redrawn.

In both modes, a count data set is redrawn when its expected counts
are too large to simulate.

## Running the tests

Install the current source first, since the runner uses the installed
package and its compiled models:

```
R CMD INSTALL .
```

Then start a run. This example fits 500 replicates on 10 cores and
saves results in `fuzz_results/`. That takes about 10 minutes. A
weekend run on 10 cores fits roughly 100,000 replicates.

```
Rscript tests/fuzz/run_fuzz.R --iterations 500 --cores 10 --mode both --models all --out fuzz_results
```

The options are:

- `--iterations`: the number of new replicates to fit. Each replicate
  is one simulated data set and one model fit. The default is 500.
  Replicates cycle through the chosen models and modes, so each
  combination gets about the same number.
- `--cores`: the number of fits run at once. The default is the
  number of cores minus four.
- `--mode`: `calibration`, `realistic`, or `both`.
- `--models`: `all`, or a comma-separated list such as `lm,zinf_lmer`.
- `--out`: the results directory.
- `--chains`, `--iter`: the number of chains and the warmup and
  sampling iterations for each fit. The defaults are 4 and 1000.
- `--seed_start`: the first seed.
- `--centered`: for the mixed models, `auto`, `TRUE`, or `FALSE`,
  passed to the `random_centered` argument. By default the package
  default is used. Forcing one form is useful for comparing the two
  on the same seeds. Result file names do not include this setting,
  so give each setting its own `--out` directory.

Each replicate is saved as its own file, named by mode, model, and
seed. Progress is written to `progress.log` in the results directory,
one line per batch. Finished replicates are skipped when the same
command is run again. A stopped run can therefore be resumed, and
running the command a second time adds `--iterations` more
replicates. CmdStan output files are deleted after each fit, so long
runs do not fill the disk.

A short version runs as part of `testthat` when `ARTEMIS_FUZZ=true`.
It fits 30 calibration replicates per model by default. Set
`ARTEMIS_FUZZ_REPS` to change the number.

```
ARTEMIS_FUZZ=true Rscript -e 'testthat::test_file("tests/testthat/test_fuzz.R", package = "artemis")'
```

## Reading the report

```
Rscript tests/fuzz/report_fuzz.R --out fuzz_results
```

The report prints five tables and writes rank histograms to
`fuzz_results/ranks.pdf`. It ends with an overall result. A FAIL
means a check failed, and the report exits with status 1. Flags and
outliers are listed for review but do not change the exit status.

- Fit health lists, for each model and mode, the number of fits and
  errors and the number of rejected data sets. It also gives the
  share of fits with sampler problems: divergent transitions (a sign
  the sampler could not explore the posterior), R-hat (a convergence
  measure) above 1.05, or bulk ESS (effective sample size) below 100.
  Any fit error is a FAIL. A divergence rate above 5% is a FLAG.
- A second fit health table lists the Cq fits with 95% or more of
  the values censored. These data sets carry almost no information,
  and their fits often diverge for that reason alone. Fit errors in
  this table are still a FAIL, but divergences are not flagged.
- Parameter recovery pools parameters by type, such as `beta` or
  `rand_sigma`. It uses one parameter of each type per fit, so the
  pooled values are independent. It reports 50% and 90% interval
  coverage, the mean and sd of the z-score `(mean - truth) / sd`, and
  a chi-square test of rank uniformity. The rank test needs at least
  50 fits per group. In calibration mode, a Bonferroni-adjusted
  p-value below 0.001 is a FAIL. In realistic mode, with at least 200
  fits, 90% coverage outside 0.85 to 0.95 or a mean z-score beyond
  0.2 is a FLAG.
- Fit errors lists each failed fit with its seed and message.
- Outliers lists parameters more than 6 posterior sds from the truth
  in fits with no divergent transitions.

In the histograms, a correct model gives flat bars near the dashed
line. A U shape means the posterior is too narrow. A hump means it
is too wide. A slope means it is biased.

To rerun one case and print the true and estimated values side by
side:

```
Rscript tests/fuzz/run_fuzz.R --replay 123 --model zinf_lmer --mode calibration
```
