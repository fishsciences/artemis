## Helper function to arrange data for Stan
#The mode and sim functions
# have diverged to the point that the copied code is worth having the
# sim and model prep functions separate from eachother and cleaner.

prep_data.lmer = function(mod_list,
                          alpha, beta,
                          prob_zero = 0,
                          Cq_upper,
                          prior_int, prior_b,
                          rand_sd)
{
    # This gets most of the data in there
    model_data = prep_data.lm(mod_list, alpha, beta, 
                             prob_zero, Cq_upper, prior_int, prior_b)
    i = mod_list$y < Cq_upper

    model_data$X_obs_r = mod_list$rand_x[i, , drop = FALSE]
    model_data$X_cens_r = mod_list$rand_x[!i, , drop = FALSE]

    add_rand_components(mod_list, model_data, rand_sd)
}

add_rand_components = function(mod_list, model_data, rand_sd)
  ## shared between all mixed models
{
    if(rand_sd$dist != "exponential")
        stop("Only exponential priors on random effect variance supported at this time")
    model_data$K_r = mod_list$n_rand
    model_data$group = mod_list$groups
    model_data$N_grp = mod_list$n_grp
    model_data$grp_size = as.array(tabulate(mod_list$groups))
    model_data$rand_sd = rand_sd$scale^-1
    model_data
}

centering_score = function(md, est = rand_sd_fit(md))
# per random-effect term: data precision of a typical effect times the
# term's sd squared, i.e. how much more the data say about each effect
# than the spread of the effects does. The sd and residual variance come
# from a quick lme4 fit; without one, the prior mean sd and the total
# variance stand in, which overstate the score when the sd is small
{
    wd = working_data(md)
    resid_var = if(is.null(est)) wd$var else est$sigma^2
    sds = if(is.null(est)) rep(1 / md$rand_sd, md$N_grp) else est$sd
    prec = colSums(wd$w * wd$xr^2) / resid_var
    as.vector(tapply(prec, md$group, median)) * sds^2
}

working_data = function(md)
# log-scale response, relative precision weights, and design matrices; a
# log count has variance of about 1 / count
{
    if(is.null(md$y_obs))
        return(list(y = log(md$y + 0.5), w = md$y + 0.5, var = 1,
                    x = md$X, xr = md$X_r))
    v = if(md$N_obs > 1L) var(as.vector(md$y_obs)) else NA
    list(y = as.vector(md$y_obs), w = rep(1, md$N_obs),
         var = if(is.na(v) || v <= 0) Inf else v,
         x = md$X_obs, xr = md$X_obs_r)
}

rand_sd_fit = function(md, wd = working_data(md))
# quick lme4 fit with the same independent random terms; censored rows are
# dropped. NULL if it fails, e.g. with too few observed rows
{
    if(length(wd$y) < 3L)
        return(NULL)
    d = term_frame(wd$xr, md$group)
    d$y = wd$y
    d$w = wd$w
    if(ncol(wd$x))
        d$X = wd$x
    k = seq_len(md$N_grp)
    f = paste("y ~", if(md$has_inter) "1" else "0", if(ncol(wd$x)) "+ X",
              "+", paste0("(0 + v", k, " | f", k, ")", collapse = " + "))
    ctrl = lmerControl(check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore",
                       check.nlev.gtr.1 = "ignore", calc.derivs = FALSE)
    fit = tryCatch(suppressMessages(suppressWarnings(
        lmer(as.formula(f), d, weights = w, control = ctrl))), error = function(e) NULL)
    if(is.null(fit))
        return(NULL)
    vc = VarCorr(fit)
    list(sd = vapply(paste0("f", k), function(g) attr(vc[[g]], "stddev")[[1]], 1),
         sigma = attr(vc, "sc"))
}

term_frame = function(xr, group)
# one grouping factor and one covariate per random term, rebuilt from the
# term's columns (an indicator, or a covariate times an indicator)
{
    d = data.frame(row = seq_len(nrow(xr)))
    for(g in sort(unique(group))){
        cols = xr[, group == g, drop = FALSE]
        d[[paste0("f", g)]] = factor(max.col(abs(cols), ties.method = "first"))
        d[[paste0("v", g)]] = rowSums(cols)
    }
    d
}

choose_centered = function(md, ml, random_centered = "auto", threshold = 15)
# 1 = centered, 0 = non-centered, one per random-effect term; in the fuzz
# tests, single-term fits never diverged centered above a score of 15, and
# centered rand_sigma ESS per second wins from a score of about 2-5
{
    user = match_centered(random_centered, ml$group_factor, ml$group_coef)
    auto = centering_score(md) > threshold
    as.array(as.integer(ifelse(is.na(user), auto, user)))
}

match_centered = function(spec, factors, coefs)
# per-term TRUE/FALSE from random_centered, NA where left to "auto"; names
# are grouping factors, as in lme4::ranef()
{
    if(identical(spec, "auto"))
        return(rep(NA, length(factors)))
    if(is.logical(spec) && length(spec) == 1L && !is.na(spec) && is.null(names(spec)))
        return(rep(spec, length(factors)))
    if(is.null(names(spec)) || any(names(spec) == ""))
        stop("random_centered must be \"auto\", TRUE, FALSE, or TRUE/FALSE ",
             "named by grouping factor, e.g. c(site = TRUE)")
    ans = rep(NA, length(factors))
    key = factor_key(factors)
    for(nm in names(spec)){
        i = key == factor_key(nm)
        if(!any(i))
            stop("random_centered: no grouping factor '", nm, "'; the model has ",
                 toString(unique(factors)))
        ans[i] = factor_centered(spec[[nm]], coefs[i], nm)
    }
    ans
}

factor_centered = function(x, coefs, factor)
# one factor's setting: TRUE/FALSE for all its terms, or named by coefficient
{
    if(!is.logical(x) || !length(x) || anyNA(x))
        stop("random_centered: the setting for '", factor, "' must be TRUE/FALSE")
    if(is.null(names(x))){
        if(length(x) != 1L)
            stop("random_centered: name the values for '", factor,
                 "' by term, e.g. c(\"(Intercept)\" = TRUE, x = FALSE)")
        return(rep(x, length(coefs)))
    }
    bad = setdiff(names(x), coefs)
    if(length(bad))
        stop("random_centered: '", factor, "' has no term ", toString(bad),
             "; its terms are ", toString(coefs))
    unname(x[coefs])
}

factor_key = function(x)
# interaction factors match in any order, e.g. site:yr and yr:site
{
    vapply(strsplit(x, ":", fixed = TRUE),
           function(p) paste(sort(p), collapse = ":"), "")
}

prep_data.sim = function(mod_list,
                         alpha, beta,
                         Cq_sd, betas, p_zero,
                         Cq_upper = 40, rand_sd = double(0))
{
    N = length(mod_list$y)
    if(is.null(mod_list$groups))
        mod_list[c("n_rand", "groups", "rand_x", "n_grp")] =
            list(0L, integer(0), matrix(double(0), N, 0), 0L)

    list(N = N,
         n_vars = ncol(mod_list$x),
         X = as.matrix(mod_list$x),
         upper_Cq = Cq_upper,
         p_zero = p_zero,
         std_curve_alpha = rep_len(alpha, N),
         std_curve_beta = rep_len(beta, N),
         has_random = as.integer(mod_list$n_rand > 0),
         n_rand = mod_list$n_rand,
         groups = as.array(mod_list$groups),
         rand_x = mod_list$rand_x,
         n_grp = mod_list$n_grp,
         rand_sigma = as.array(rand_sd),
         betas = as.array(betas),
         sigma_ln_eDNA = Cq_sd)
}

remove_intercept = function(x)
{
    i = colnames(x) != "(Intercept)"

    x = as.data.frame(subset(x, select = i)) ## Fixes dropping names on 1 column df
    
    return(x)
}

prep_priors = function(prior, x, y)
## Follows general advice from rstanarm package
{
    n = ncol(x)
    if(n == 0){
        prior$location = double(0)
        prior$scale = double(0)
        return(prior)
    }
    
    if(length(prior$location) < n)
        prior$location = rep(prior$location, n)
    if(length(prior$scale) < n)
        prior$scale = rep(prior$scale, n)

    if(prior$autoscale){
        prior$scale = prior$scale * sd(y)
        multi_val = apply(x, 2, function(x) length(unique(x)) > 2)
        x_sd = apply(x, 2, sd)
        prior$scale[multi_val] = prior$scale[multi_val] / x_sd[multi_val]
    }
    prior[c("location","scale")] = lapply(prior[c("location","scale")], as.array)
    
    return(prior)
}

spans_intercept = function(x, cols)
# 0/1 indicators with exactly one 1 per row, i.e. a factor with all levels
{
    m = x[, cols, drop = FALSE]
    all(m == 0 | m == 1) && all(rowSums(m) == 1)
}

level_columns = function(x)
# without an intercept, R codes all levels of the first factor term,
# wherever it sits in the formula; those columns stand in for it
{
    if(has_intercept(x) || !ncol(x))
        return(character(0))
    terms = split(seq_len(ncol(x)), attr(x, "assign"))
    spans = vapply(terms, spans_intercept, logical(1), x = x)
    if(any(spans)) colnames(x)[terms[[which(spans)[1]]]] else character(0)
}

level_priors = function(priors, prior_b, prior_int, cols, x)
# give level columns the intercept prior unless the user set per-column priors
{
    i = match(cols, colnames(x))
    if(!length(i) || length(prior_b$location) > 1L || length(prior_b$scale) > 1L)
        return(priors)
    priors$location[i] = prior_int$location
    priors$scale[i] = prior_int$scale
    priors
}

prep_data.lm = function(mod_list,
                        alpha, beta,
                        prob_zero = 0,
                        Cq_upper,
                        prior_int, prior_b,
                        rand_sd = 0) # ignored for lm

{
    has_inter = has_intercept(mod_list$x)
    lev = level_columns(mod_list$x)
    x = remove_intercept(mod_list$x)
    i = mod_list$y < Cq_upper

    n_vars = if(is.null(ncol(x))) 0 else ncol(x)

    # Convert to ln[eDNA] here to avoid thinking too hard in the model
    ln_eDNA = (mod_list$y - alpha) / beta
    priors = prep_priors(prior_b, x, ln_eDNA)
    priors = level_priors(priors, prior_b, prior_int, lev, x)

    lower_bound = (Cq_upper - alpha) / beta

    # to deal with multiple std curves, we need expand the lower bound
    # to length N
    if(length(lower_bound) == 1) lower_bound = rep(lower_bound, length(ln_eDNA))
    
    # as.array: length-1 vectors must reach Stan as arrays, not scalars
    model_data = list(y_obs = as.array(ln_eDNA[i]),
                      N_obs = sum(i),
                      N_cens = sum(!i),
                      K = n_vars,
                      X_obs = as.matrix(x[i, , drop = FALSE]),
                      X_cens = as.matrix(x[!i, , drop = FALSE]),
                      L = as.array(lower_bound[!i]),
                      p_zero = prob_zero,
                      prior_mu = priors$location,
                      prior_sd = priors$scale,
                      has_inter = has_inter,
                      X = x)
    
    ## avoid #837 in rstan
    if(typeof(model_data$X_obs) == "logical" && ncol(model_data$X_obs) == 0)
        storage.mode(model_data$X_obs) = "numeric"
    if(typeof(model_data$X_cens) == "logical" && ncol(model_data$X_cens) == 0)
        storage.mode(model_data$X_cens) = "numeric"
    
    model_data$prior_int_mu = prior_int$location
    model_data$prior_int_sd = prior_int$scale

    model_data$center_Cq = 30 ## for testing
   
    return(model_data)
}

prep_data.zip = function(mod_list,
                         alpha, beta,
                         prob_zero = 0,
                         Cq_upper,
                         prior_int, prior_b,
                         rand_sd)
{
    # This gets most of the data in there
  model_data = prep_data.lm(mod_list, alpha, beta, 
                            prob_zero, Cq_upper, prior_int, prior_b)
  add_zip_components(mod_list, model_data, Cq_upper)
}

prep_data.zipr = function(mod_list,
                         alpha, beta,
                         prob_zero = 0,
                         Cq_upper,
                         prior_int, prior_b,
                         rand_sd)
{
    # This gets most of the data in there
  model_data = prep_data.lmer(mod_list, alpha, beta, 
                              prob_zero, Cq_upper, prior_int, prior_b, rand_sd)

  add_zip_components(mod_list, model_data, Cq_upper)
}

add_zip_components = function(mod_list, model_data, Cq_upper)
  ## shared between all zip models
{
  has_inter = has_intercept(mod_list$xz)
  mod_list$xz = remove_intercept(mod_list$xz)

  i = mod_list$y < Cq_upper

  # predictor matrix on zeros
  model_data$has_nz_inter = as.integer(has_inter)
  model_data$K_z = ncol(mod_list$xz)
  model_data$X_nz = as.matrix(mod_list$xz[i, , drop = FALSE])
  model_data$X_z = as.matrix(mod_list$xz[!i, , drop = FALSE])
  model_data$Xz = mod_list$xz # preserve the original pred mat

  model_data
}

prep_data.count = function(mod_list,
                           alpha, beta,
                           prob_zero = 0,
                           Cq_upper,
                           prior_int, prior_b,
                           rand_sd = 0) # ignored for lm

{
    has_inter = has_intercept(mod_list$x)
    lev = level_columns(mod_list$x)
    x = remove_intercept(mod_list$x)
    ## i = mod_list$y < Cq_upper
    y = mod_list$y

    priors = prep_priors(prior_b, x, y)
    priors = level_priors(priors, prior_b, prior_int, lev, x)
    n_vars = if(is.null(ncol(x))) 0 else ncol(x)

    if(any(y != round(y)))
      warning("Model response is not integer and is being converted. This will round count numbers.")
    y = as.integer(round(y))
    
    model_data = list(y = y,
                      N = length(y),
                      K = n_vars,
                      X = as.matrix(x),
                      has_inter = has_inter,
                      prior_mu = priors$location,
                      prior_sd = priors$scale)
    
    ## avoid #837 in rstan
    if(typeof(model_data$X) == "logical" && ncol(model_data$X) == 0)
        storage.mode(model_data$X) = "numeric"
    
    model_data$prior_int_mu = prior_int$location
    model_data$prior_int_sd = prior_int$scale
  
    return(model_data)
}

prep_data.countr = function(mod_list,
                            alpha, beta,
                            prob_zero = 0,
                            Cq_upper,
                            prior_int, prior_b,
                            rand_sd)
{
    # This gets most of the data in there
  model_data = prep_data.count(mod_list, alpha, beta, 
                               prob_zero, Cq_upper, prior_int, prior_b)
  model_data$X_r = mod_list$rand_x
  add_rand_components(mod_list, model_data, rand_sd)
}
