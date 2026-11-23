# artemis: ChangeLog

# v3.3

## 3.3.1

The censored models no longer fail when the data have exactly one
observed or one censored row. This affected the power simulations at
random.

The zero-inflated models, `eDNA_zinf_lm()` and `eDNA_zinf_lmer()`, now
compute the likelihood of censored rows correctly. Each censored row
is either a structural zero or a detection below the Cq limit, and
the model weighs those two outcomes for each row. Earlier versions
weighed them once for all censored rows together. That biased the
estimates whenever the data had censored rows. The zero-inflation
intercept was too low, the measurement error was too small, and the
intercept was too high. Results from these two models, including
`loo()`, will change for any data with censored rows.

In a model without an intercept, such as `Cq ~ 0 + treatment + x`, the
levels of the first factor take the place of the intercept. These
coefficients now get the intercept prior, `prior_intercept`. Earlier
versions gave them the default prior for the betas, which is centered
at zero and pulled the level means toward zero. A `priors` vector with
one value per beta is still used as given. Results change for models
without an intercept that use the default `priors`.

The zero-inflated models have a new argument, `prior_zinf_intercept`,
for the prior on the zero-inflation intercept (i.e. the log-odds that
a sample is not a structural zero). The default is `normal(0, 1.5)`,
which is close to flat on the probability scale. The prior was fixed
at `normal(0, 1)` before, which pulled estimates toward half of the
samples being structural zeros. Censored data say little about this
parameter, so the prior has a large effect. Results change for
`eDNA_zinf_lm()` and `eDNA_zinf_lmer()` with the default prior.

The mixed models, `eDNA_lmer()`, `eDNA_zinf_lmer()`, and
`eDNA_count_lmer()`, now sample with `adapt_delta = 0.95` by default,
set through a new `adapt_delta` argument. Their random-effect standard
deviations are hard to sample when a grouping factor has only a few
levels. The higher value cuts the share of fits with divergent
transitions by roughly half, less so for `eDNA_count_lmer()` with
large counts. Fits take about a third longer, including in the power
functions that use `eDNA_lmer()`.

The mixed models have a new argument, `random_centered`, that chooses
how each random-effect term is sampled. The non-centered form, which
earlier versions always used, works well when the data on each level
are weak compared with how much the levels differ. The centered form
works well when the data on each level are strong by that measure.
Both forms give the same model. The default, `"auto"`, picks a form
for each term from the data and a quick `lme4` estimate of the term's
standard deviation. `TRUE` or `FALSE`
forces one form. Values named by grouping factor, such as
`c(site = TRUE)`, set the form for those terms and leave the rest to
`"auto"`. The choice for each term is stored in the new
`random_centered` slot of the fit.

The count models, `eDNA_count_lm()` and `eDNA_count_lmer()`, now
start each chain near the data. CmdStan's default starting values
could put the log mean in the hundreds when a predictor had large
values, such as a distance in meters. The chains then failed to agree,
with R-hat (a convergence measure) well above 1. Results change for
count models with such predictors. A new `init` argument accepts other
starting values.

Mixed-model formulas with two or more terms on one grouping factor and
another grouping factor, such as `Cq ~ (1 + x || site) + (1 | filter)`,
no longer fail with an error about `dimnames`.

The Cq models now warn when 95% or more of the observations are at or
above `upper_Cq`. Such data cannot separate a low concentration from a
small measurement error, so the estimates depend mostly on the
priors, and the sampler often reports divergent transitions.

The Stan models now share common code through include files in
`inst/stan/include/`. The models are mathematically unchanged. A fit
with a fixed seed can still give different draws than earlier versions
because of floating-point rounding. When a cached include file is out
of date, the `compile_models()` function recompiles every requested
model.

## 3.3.0

The models are now compiled when the package is installed, so the
separate `compile_models()` step is no longer needed. CmdStan must be
installed before `artemis` for this to happen. If it is not, or a
model fails to compile, the install still succeeds and each model is
compiled into the cache directory the first time it is used. The
`compile_models()` function remains available to build or rebuild the
cached models. The `compiled_models_ok()` function now also finds the
models compiled at install.

The install script is adapted from the instantiate package by William
Michael Landau.

# v3.2

## 3.2.1

Random slopes in the mixed models now fit the intended model. For a
term such as `(1 + x | site)`, the intercepts and the slopes each sum
to zero and each get their own standard deviation. Before, the
constraint and the standard deviations were applied to a mix of
intercept and slope effects. Models with only random intercepts are
unchanged. This affects `eDNA_lmer()`, `eDNA_zinf_lmer()`, and
`eDNA_count_lmer()`.

A random slope on a predictor with negative values no longer stops
with a Stan size error.

For models with random slopes, the `ranef()` method now lists all
levels of one term before the next term (all intercepts, then all
slopes).

The models now need CmdStan 2.37.0 or newer. The `compile_models()`
function stops with a message if an older version is installed.

## 3.2.0

With `autoscale = TRUE`, the prior scale on each coefficient is now
divided by the standard deviation of its predictor, as in rstanarm.
Previously it was multiplied, which gave predictors with a wide range
(e.g. distance in meters) priors that were far too wide. This changes
results from models fit with the default priors. Predictors with two
or fewer unique values are still not scaled.

The `sim_eDNA_lm()` and `sim_eDNA_lmer()` functions now return every
simulation. Before, only the first was kept, whatever the value of
`n_sim`. The simulated matrices have one row per observation and one
column per simulation. The simulations also respect `upper_Cq`, which
was fixed at 40. With several simulations, the `summary()` method pools
all of them and the `plot()` method shows the mean for each
observation.

The `predict()` method now matches each intercept draw to its own
column of predictions. Before, the draws were misaligned. With
`include_sigma = TRUE`, measurement error is drawn separately for each
posterior draw. The `newdata` argument is converted with the model
formula, so factors, interactions, and transformed predictors work.
With `interval = TRUE`, each element is a matrix of per-observation
intervals.

The `eDNA_lm()` and `eDNA_zinf_lm()` functions now use the `cache_dir`
argument. Before, they always used the default cache.

The `compile_models()` function replaces and recompiles any cached
model whose Stan code differs from the installed package. Recompiling
by hand after an update is no longer needed.

The `summary()` method for model fits now reports quantiles at
`probs`. Summary measures passed in `...` still replace the defaults.
The `loo()` method passes `...` on to the fit.

Mixed models with a single censored or a single observed row no longer
fail when the data are passed to Stan. A predictor whose name contains
"Intercept" is no longer dropped from the model. The
`eDNA_zinf_lmer()` function requires the `|` that separates the
zero-inflation formula.

The `est_p_detect_lm()` and `est_p_detect_count()` functions raise a
clear error when neither `betas` nor `model_fit` is given.

Slots that were never filled are removed. These are `ln_conc` and
`Cq_star` on model fits, `z_intercept`, `z_betas`, and `x_zip` on
zero-inflated fits, and `groups` and `random_sd` on mixed-model
simulations.

# v3.1

## 3.1.0

The mixed models (`eDNA_lmer()`, `eDNA_zinf_lmer()`, and
`eDNA_count_lmer()`) now use the `prior_random_variance` argument.
Previously the Stan models ignored it and used a fixed gamma(2, 0.1)
prior on the random effect standard deviations. The default is now
exponential(1), as documented. This changes results from these models
fit with default settings. Recompile the cached models with
`compile_models(rewrite = TRUE)` after updating.

The `ranef()` method now works for all three mixed models. It applies
`FUN` and labels each row as `term:group[level]`. The `summary()`
method reports the standard deviation of each group of random effects
as `sd(<group>)`.

Formulas with an observation-level random effect (one level per row)
are now accepted.

The count models no longer warn when the response is stored as a
double but holds whole numbers.

# v3.0

## 3.0.0

Updates the models in `artemis` to include a Poisson distributed GLM
(count model) and zero-inflated models. Added to address zero-inflated
data.

# v2.0

## 2.0.1

Fixed bug when data has no censored values. Corrected the behavior of `compile_models()`.

## 2.0.0

Complete overhaul to use the R package `cmdstanr` as the backend for fitting models, rather than `rstan`. 

# v1.0

## 1.0.6

Fixes missing import for rstan::plot. Moves/removes vignette material
to make the vignettes more streamlined.

## 1.0.5

Addresses review comments from CRAN.

## 1.0.4

Fixed issue with predict methods when random effects are present in
the formula.

## 1.0.0-3

Various fixes to reduce NOTES for CRAN submission.

# Beta

WARNING: Any versions here are still under active development, and
will change in ways that will likely break your existing code. Until
formal release v1.0.0, do not expect stability!

## v0.18.1

Adds check to prevent running model functions with NA values in the
response. Normally, these values are dropped silently by `model.frame`
or `lFormula`, but for our purposes this can create issues due to
mismatches between the standard curve parameters and the model matrix.
We decide to force conscious removal by the user. 

## v0.18.0

Changes the eDNA_data and data documentation to match what is in Espe
et al. 2021 (in press). Data has completely changed; column names,
where applicable, are the same. Year column is no longer present.

## v0.17.0

Moves the main development branch back to using the `rstan` backend
for running the models. This was done because `cmdstanr` is not yet on
CRAN, and we cannot have a strong dependency on a github package if
`artemis` is to be on CRAN.

## v0.16.0

Changed model and functions to apply the measurement error on ln(eDNA)
rather than on Cq. This is because when there are multiple standard
curves in use, effectively there will also be multiple sigma_Cqs. This
is atypical for a regression model, where the residual error is
assumed to be I.I.D. Changing the error to apply to the ln(eDNA)
avoids this, as the observations are on the same scale.

## v0.15.0

Refactored the model code to make increase clarity and
readability. This might reduce model performance slightly, but should
make the code easier to maintain.

Separated the zero-inflated models into their own Stan models and
associated R functions. This should will force users to explicitely
specify that they want the zero-inflated model. When this model does
not fit well, it should be clearer.

## v0.14.0

## v0.13.0

Changed zero-inflated probability to a user-supplied value rather than
an estimate in the model. This is because a large amount of data is
required to reliably estimate the probability of zeros. In situations
with lower amounts of data, the model was failing to fit properly.

## v0.12.0

Added a zero-inflated probability to the model after observing that
even with fairly consistent concentrations of eDNA, filters sometimes
experience a zero value. 

## v0.11.0

Added the ability to provide multiple standard curves, which is useful
when analyzing data from multiple experiments in a single model.

## v0.10.0

Added the ability to allow measurement error to vary across different
Cq values. This was driven by the observation that the measurement
error tended to increase as Cq increased (i.e., fewer particles of
eDNA to detect). This is enabled in the modeling functions by setting
`Cq_error_type = varying`. By default, the error is assumed to be
stationary, i.e. fixed for all values of Cq.

WARNING: In general, more data is required to reliably estimate a
varying measurement error. Enabling this with small datasets is likely
to result in unreliable estimates. 

## v0.9.5

Refactoring of how the package handled intercepts. Previously,
intercepts were just part of the model matrix. While conceptually
simple and easy to implement, this arrangement created issues when
trying to add other features, primarily priors over the betas such as
the Regularized Hierarchical Shrinkage prior.

- Intercepts have priors applied separately from other predictors.
- Each column of the model matrix is centered internally for more
  efficient computations
- By default, weakly informative priors are put on all of the
  "betas". We followed the general recommendations of the developers
  of
  [Stan/rstanarm](https://cran.r-project.org/web/packages/rstanarm/vignettes/priors.html).
  There is a `normal()` function which facilitates specifying these priors.
- Priors are no longer specified by providing the `mu` and `sd`
  values. Rather, similar to rstanarm, the priors are now specified
  using a named list. This will help us implement more prior
  distributions in the future.
- summary and predict methods automatically detect the intercept and handle it if present.

## v0.9.0

First "public" beta.
