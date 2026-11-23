
##' @rdname eDNA_lmer
##' @export
eDNA_lm = function(formula, data, 
                   std_curve_alpha, std_curve_beta,
                   upper_Cq = 40, 
                   prior_intercept = normal(location = -15, scale = 10),
                   priors = normal(),
                   cache_dir = getOption("artemis_cache_dir", R_user_dir("artemis", "cache")),
                   ...)
{
    eDNA_lm_shared(model_type = "lm",
                   formula = formula, data = data,
                   std_curve_alpha = std_curve_alpha,
                   std_curve_beta = std_curve_beta,
                   upper_Cq = upper_Cq,
                   prior_intercept = prior_intercept,
                   priors = priors,
                   cache_dir = cache_dir,
                   ...)
}

##' Fit eDNA model
##'
##' These functions fit a Bayesian latent variable model to data
##' collected from a eDNA sampling experiment. These data have a few
##' particular characteristics that justify using a specialized
##' model. More details on these characteristics and the model
##' structure, please refer to the "Getting Started" vignette for the
##' artemis package.
##'
##' There are six different modeling functions in the artemis package,
##' \code{eDNA_lm}, \code{eDNA_lmer}, \code{eDNA_zinf_lm},
##' \code{eDNA_zinf_lmer}, \code{eDNA_count}, and \code{eDNA_countr}.
##' \code{eDNA_lm} is for fitting a fixed effects model, while
##' \code{eDNA_lmer} is for fitting a mixed or random effects
##' model. The *_zinf versions implement a zero-inflated version of
##' their respective lm function. The _count and _countr functions
##' implement a Poisson-distributed GLM with a log-link. All models
##' are fit using the \code{cmdstanr::sample} function, which uses a
##' Hamiltonian Monte Carlo algorithm to estimate parameters for the
##' model. Users are encouraged to refer to the documentation for Stan
##' and cmdstanr at \url{https://mc-stan.org/users/documentation/} for
##' details about how models are fit. Please see the Vignette
##' "Model Types in artemis" for a more detailed explanation of the
##' differences and appropriate use cases for each model.
##'
##' @section Random effects:
##'
##' Random effects use the lme4 formula syntax. Each term gets its own
##' standard deviation, and the effects within a term sum to zero. A
##' block such as \code{(1 + x | site)} is fit without a correlation
##' between the intercepts and slopes. It is the same model as
##' \code{(1 + x || site)}.
##'
##' Each term can be sampled in one of two equivalent forms. The
##' non-centered form samples standardized effects and scales them by
##' the term's standard deviation. It works well when the data on each
##' level are weak compared with how much the levels differ. The
##' centered form samples the effects directly. It works well when the
##' data on each level are strong compared with how much the levels
##' differ, such as large counts or many observations per level for
##' levels that differ a lot. Using the wrong form for a term slows
##' sampling and causes divergent transitions, but the model is the
##' same either way.
##'
##' With \code{random_centered = "auto"}, each term is centered when
##' the data on a typical level carry more than 15 times the
##' information that the spread of the effects does. The spread comes
##' from a quick fit of the same random effects with \code{lme4},
##' leaving out censored values. If that fit fails, the prior mean of
##' the standard deviation is used instead. In simulations, this cutoff
##' gave the fewest divergent transitions. The choice made for each
##' term is stored in the \code{random_centered} slot of the fit.
##'
##' \code{TRUE} or \code{FALSE} forces one form for every term. To set
##' the form for some terms only, name the values by grouping factor,
##' using the column names in the data. For example,
##' \code{random_centered = c(site = TRUE)} centers every term on
##' \code{site}. To set the intercept and slope terms on a factor
##' separately, use a list named by factor, holding values named by
##' coefficient, e.g. \code{list(site = c("(Intercept)" = TRUE, x =
##' FALSE))}. The \code{lme4::ranef()} function uses the same names.
##' Terms not named are chosen as with \code{"auto"}. For an
##' interaction factor such as \code{(1 | site:year)}, the parts can be
##' given in any order.
##'
##' @section Diagnosing warning and error messages:
##' 
##' The models have been written in Stan with key focus on robustness
##' and speed. However, it is possible that users might encounter
##' issues. Typically, these issues will be highlighted by warning
##' messages coming from \code{cmdstanr::sample}. Often times, these
##' warnings can be resolved by increasing the tuning parameter
##' \code{adapt_delta} to a larger value. If users continue to have
##' issues, additional control arguments can be passed to
##' \code{cmdstanr::sample} via the \code{...} argument.
##'
##' The mixed models use \code{adapt_delta = 0.95} by default, instead
##' of the CmdStan default of 0.8. Their random-effect standard
##' deviations are hard to sample when a grouping factor has only a few
##' levels. The higher value reduces the divergent transitions this
##' causes, at the cost of slower fits. Divergent transitions are more
##' common in \code{eDNA_count_lmer} when counts are large. Grouping
##' factors with fewer than about five levels give poorly estimated
##' standard deviations, and a fixed effect is often the better choice
##' for them.
##'
##' The count models start each chain near the data. The intercept
##' starts close to the log of the mean count, and each coefficient
##' starts small relative to the range of its predictor. CmdStan's
##' default starting values can put the log mean in the hundreds when a
##' predictor has large values. The sampler then cannot recover, and
##' the chains disagree. This shows up as an R-hat (a convergence
##' measure) well above 1. The starting values differ between chains
##' but do not depend on R's random seed, so the \code{seed} argument
##' alone still reproduces a fit. Pass \code{init} to use other
##' starting values.
##'
##' The Cq models warn when 95\% or more of the observations are at or
##' above \code{upper_Cq}. Such data show only that the concentration is
##' low. They cannot separate a low mean from a small measurement
##' error, so the estimates depend mostly on the priors. The sampler
##' often reports divergent transitions for these data, and increasing
##' \code{adapt_delta} does not remove them.
##' 
##' @title Fit eDNA Model
##'
##' @aliases eDNA_lm
##' 
##' @param formula a formula, specifying the relationship between the
##'     predictors and the latent variable eDNA concentration.
##' @param data data.frame, with the response and predictors
##' @param std_curve_alpha the alpha (intercept) value for the formula
##'     for converting between log(eDNA concentration) and CQ value
##' @param std_curve_beta the beta (slope) value for the formula for
##'     converting between log(eDNA concentration) and CQ value
##' @param upper_Cq numeric, the upper limit on CQ detection. Any
##'     value of log(concentration) which would result in a value
##'     greater than this limit is instead recorded as the limit.
##' @param prior_intercept named list such as created by
##'     \code{rstanarm::normal}. The list must contain elements named
##'     "location" and "scale", which are the location and scale for a
##'     normal prior over the intercept. Ignored when the intercept is
##'     omitted in the model formula.
##' @param prior_random_variance the prior on the standard deviation
##'     of the random effects. Only \code{exponential()} is
##'     supported. Defaults to exponential distribution with rate 1.
##' @param prior_zinf_intercept for the zero-inflated models, a normal
##'     prior from \code{normal()} on the zero-inflation intercept,
##'     i.e. the log-odds that a sample is not a structural zero.
##' @param adapt_delta for the mixed models, the target acceptance
##'     rate passed to \code{cmdstanr::sample}.
##' @param init starting values passed to \code{cmdstanr::sample}. See
##'     the section on diagnosing warnings for the count-model default.
##' @param random_centered for the mixed models, \code{"auto"},
##'     \code{TRUE}, \code{FALSE}, or \code{TRUE}/\code{FALSE} named by
##'     grouping factor. See the Random effects section.
##' @param priors named list such as created by
##'     \code{rstanarm::normal}. The list must contain elements named
##'     "location" and "scale", which are the location and scale for a
##'     normal prior over the betas, and "autoscale". If a single
##'     value is provided, this value will be repeated for each
##'     beta. If \code{autoscale = TRUE}, the scale of the priors is
##'     scaled by the sd of the predictors similar to rstanarm handles
##'     them. In a model without an intercept, the levels of the first
##'     factor take the place of the intercept and get
##'     \code{prior_intercept} instead, unless one value per beta is
##'     given.
##' @param cache_dir a directory which stores the Stan model code and
##'     compiled models when they were not compiled at install. See
##'     \code{compile_models()}. Can be set with the option
##'     "artemis_cache_dir", otherwise defaults to the directory
##'     returned by \code{R_user_dir()}.
##' @param ... additional arguments passed to
##'     \code{\link[cmdstanr]{sample}}
##' @return S4 object, with the following slots:
##' \describe{
##' \item{intercept}{array, the posterior estimates for the
##'     intercept, if the model has one}
##' \item{betas}{array, the posterior estimates for the betas for
##'     the linear model}
##' \item{sigma_ln_eDNA}{array, the posterior
##'     estimates for the measurement error of ln_eDNA}
##' \item{formula}{formula, the original formula used in the
##'     model}
##' \item{x}{data.frame, the model matrix used in the
##'     model}
##' \item{std_curve_alpha}{numeric, the std. curve intercept value
##'     used}
##' \item{std_curve_beta}{numeric, the std. curve slope value
##'     used}
##' \item{upper_Cq}{numeric, the upper limit for observed CQ
##'     used}
##' \item{fit}{fit, the original results from
##'     \code{cmdstanr::sample}} }
##' @author Matt Espe
##'
##' @examples
##' \donttest{
##' ## Fixed effect model
##' ans = eDNA_lm(Cq ~ Distance_m, eDNA_data,
##'               std_curve_alpha = 21.2, std_curve_beta = -1.5)
##'
##' ## Mixed-effect model
##' ## This takes a while to run
##' ans2 = eDNA_lmer(Cq ~ Distance_m + (1|FilterID), eDNA_data,
##'                  std_curve_alpha = 21.2, std_curve_beta = -1.5)
##'
##' }
##'
##' @export
eDNA_lmer = function(formula, data, 
                     std_curve_alpha, std_curve_beta,
                     upper_Cq = 40, 
                     prior_intercept = normal(location = -15, scale = 10),
                     priors = normal(),
                     prior_random_variance = exponential(),
                     random_centered = "auto",
                     adapt_delta = 0.95,
                     cache_dir = getOption("artemis_cache_dir", R_user_dir("artemis", "cache")),
                     ...)
{
    eDNA_lm_shared(model_type = "lmer",
                   formula = formula, data = data,
                   std_curve_alpha = std_curve_alpha,
                   std_curve_beta = std_curve_beta,
                   upper_Cq = upper_Cq,
                   prior_intercept = prior_intercept,
                   priors = priors,
                   prior_random_variance = prior_random_variance,
                   random_centered = random_centered,
                   cache_dir = cache_dir,
                   adapt_delta = adapt_delta,
                   ...)
}

run_model = function(model,
                     data, ...)
    
{
    m = model$sample(data = data, ...)
    fit = as_cmdstan_fit(m$output_files())
    fit = as(fit, "eDNA_model")
    return(fit)
}

load_slots_model = function(obj, model_type, formula, ml, md,
                            std_curve_alpha, std_curve_beta, upper_Cq)
  # preserve the model inputs on the returned fit
{
  obj@formula = formula
  obj@x = as.data.frame(md$X)
  obj@std_curve_alpha = std_curve_alpha
  obj@std_curve_beta = std_curve_beta
  obj@upper_Cq = upper_Cq

  if(model_type %in% c("lmer", "zero_inf_lmer", "countr")){
    obj@random_names = colnames(ml$rand_x)
    obj@random_groups = ml$group_names
    obj@random_centered = setNames(as.logical(md$centered), ml$group_names)
  }
  if(model_type %in% c("zero_inf_lm", "zero_inf_lmer")){
    obj@xz = as.data.frame(md$Xz)
  }

  obj
}

##' @rdname eDNA_lmer
##' @export
eDNA_zinf_lm = function(formula, data,
                        std_curve_alpha, std_curve_beta,
                        upper_Cq = 40,
                        prior_intercept = normal(location = -15, scale = 10),
                        priors = normal(),
                        prior_zinf_intercept = normal(location = 0, scale = 1.5),
                        cache_dir = getOption("artemis_cache_dir", R_user_dir("artemis", "cache")),
                        ...)
{
    # from lm
  eDNA_lm_shared(model_type = "zero_inf_lm",
                 formula = formula, data = data,
                 std_curve_alpha = std_curve_alpha,
                 std_curve_beta = std_curve_beta,
                 upper_Cq = upper_Cq,
                 prior_intercept = prior_intercept,
                 priors = priors,
                 prior_zinf_intercept = prior_zinf_intercept,
                 cache_dir = cache_dir,
                 ...)
}
##' @rdname eDNA_lmer
##' @export
eDNA_zinf_lmer = function(formula, data,
                          std_curve_alpha, std_curve_beta,
                          upper_Cq = 40,
                          prior_intercept = normal(location = -15, scale = 10),
                          priors = normal(),
                          prior_random_variance = exponential(),
                          prior_zinf_intercept = normal(location = 0, scale = 1.5),
                          random_centered = "auto",
                          adapt_delta = 0.95,
                          cache_dir = getOption("artemis_cache_dir", R_user_dir("artemis", "cache")),
                          ...)
{

  # from lm
  eDNA_lm_shared(model_type = "zero_inf_lmer",
                 formula = formula, data = data,
                 std_curve_alpha = std_curve_alpha,
                 std_curve_beta = std_curve_beta,
                 upper_Cq = upper_Cq,
                 prior_intercept = prior_intercept,
                 priors = priors,
                 prior_random_variance = prior_random_variance,
                 prior_zinf_intercept = prior_zinf_intercept,
                 random_centered = random_centered,
                 cache_dir = cache_dir,
                 adapt_delta = adapt_delta,
                 ...)
}

##' @rdname eDNA_lmer
##' @export
eDNA_count_lm = function(formula, data,
                         prior_intercept = normal(location = 3, scale = 5),
                         priors = normal(),
                         prior_random_variance = exponential(),
                         cache_dir = getOption("artemis_cache_dir", R_user_dir("artemis", "cache")),
                         ...)
{
  # Several parameters are not used for the count model, but
  # we pass along dummy variables to re-use code
  eDNA_lm_shared(model_type = "count",
                 formula = formula, data = data,
                 std_curve_alpha = 1L, std_curve_beta = 1L,
                 upper_Cq = 1L,
                 prior_intercept = prior_intercept,
                 priors = priors,
                 prior_random_variance = prior_random_variance,
                 cache_dir = cache_dir,
                 ...)
}

##' @rdname eDNA_lmer
##' @export
eDNA_count_lmer = function(formula, data,
                           prior_intercept = normal(location = 3, scale = 5),
                           priors = normal(),
                           prior_random_variance = exponential(),
                           random_centered = "auto",
                           adapt_delta = 0.95,
                           cache_dir = getOption("artemis_cache_dir", R_user_dir("artemis", "cache")),
                           ...)
{

  # Several parameters are not used for the count model, but
  # we pass along dummy variables to re-use code
  eDNA_lm_shared(model_type = "countr",
                 formula = formula, data = data,
                 std_curve_alpha = 1L, std_curve_beta = 1L,
                 upper_Cq = 1L,
                 prior_intercept = prior_intercept,
                 priors = priors,
                 prior_random_variance = prior_random_variance,
                 random_centered = random_centered,
                 cache_dir = cache_dir,
                 adapt_delta = adapt_delta,
                 ...)
}


# houses most lm() code, which is similar between the lm, lmer, and
# zero-inflated
eDNA_lm_shared = function(model_type,
                          formula, data,
                          std_curve_alpha, std_curve_beta,
                          upper_Cq = 40,
                          prior_intercept = normal(location = -15, scale = 10),
                          priors = normal(),
                          prior_random_variance = exponential(),
                          prior_zinf_intercept = normal(location = 0, scale = 1.5),
                          random_centered = "auto",
                          cache_dir = getOption("artemis_cache_dir", R_user_dir("artemis", "cache")),
                          init = count_init(md, model_type),
                          ...)
{
    check_zinf_prior(prior_zinf_intercept)
    md_pars = get_mod_funs(model_type, cache_dir)
    ml = md_pars$gen_fun(formula, data)

    # This works because Stan ignores extra input data
    md = md_pars$prep_fun(ml, std_curve_alpha, std_curve_beta,
                          Cq_upper = upper_Cq,
                          prior_int = prior_intercept,
                          prior_b = priors, rand_sd = prior_random_variance)
    md$prior_nz_int_mu = prior_zinf_intercept$location
    md$prior_nz_int_sd = prior_zinf_intercept$scale
    if(!is.null(md$N_grp))
        md$centered = choose_centered(md, ml, random_centered)
    warn_censored(md)
    fit = run_model(model = md_pars$mod,
                    data = md, init = init, ...)
    fit = load_slots_model(fit, model_type, formula, ml, md,
                           std_curve_alpha, std_curve_beta, upper_Cq)
    fit = as(fit, md_pars$model_class)

    return(fit)
}

check_zinf_prior = function(prior)
{
    ok = is.list(prior) && identical(prior$dist, "normal") &&
        length(prior$location) == 1L && length(prior$scale) == 1L &&
        is.finite(prior$location) && is.finite(prior$scale) && prior$scale > 0
    if(!ok)
        stop("prior_zinf_intercept must be normal() with one location and ",
             "one positive scale, e.g. normal(0, 1.5)")
}

warn_censored = function(md, max_cens = 0.95)
# with nearly all non-detects, a low mean and a small sigma_ln_eDNA fit
# about equally well; count models have no censoring and are skipped
{
    n = md$N_obs + md$N_cens
    if(!length(n) || md$N_cens / n < max_cens)
        return(invisible(FALSE))
    warning(sprintf(paste("%d of %d observations (%.0f%%) are at or above upper_Cq.",
                          "Estimates will depend mostly on the priors, and the",
                          "sampler may report divergent transitions."),
                    md$N_cens, n, 100 * md$N_cens / n), call. = FALSE)
    invisible(TRUE)
}

# Put this here to allow us to easily swap out pieces later
get_mod_funs = function(model_type, cache_dir)
{
    mn = switch(model_type,
                lm = "eDNA_lm.stan",
                lmer = "eDNA_lmer.stan",
                zero_inf_lm = "eDNA_lm_zinf.stan",
                zero_inf_lmer = "eDNA_lmer_zinf.stan",
                count = "eDNA_pois_lm.stan",
                countr = "eDNA_pois_lmer.stan",
                stop("Unknown model type"))
    
    mod = get_model(mn, cache_dir)
    
    list(mn = mn,
         mod = mod,
         gen_fun = switch(model_type,
                          lm = gen_model_list_lm,
                          lmer = gen_model_list_lmer,
                          zero_inf_lm = gen_model_list_lm_zip,
                          zero_inf_lmer = gen_model_list_lmer_zip,
                          count = gen_model_list_lm,
                          countr = gen_model_list_lmer),
         
         prep_fun = switch(model_type,
                           lm = prep_data.lm,
                           lmer = prep_data.lmer,
                           zero_inf_lm = prep_data.zip, 
                           zero_inf_lmer = prep_data.zipr,
                           count = prep_data.count,
                           countr = prep_data.countr),
         
         
         model_class = switch(model_type,
                              lm = "eDNA_model_lm",
                              lmer = "eDNA_model_lmer",
                              zero_inf_lm = "eDNA_model_zip", 
                              zero_inf_lmer = "eDNA_model_zipr",
                              count = "eDNA_model_count",
                              countr = "eDNA_model_countr")
         )
}

