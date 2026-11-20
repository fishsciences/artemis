# Random designs, parameters and priors for the artemis fuzz tests
# Matt Espe
# November 2026

fuzz_models = c("lm", "lmer", "zinf_lm", "zinf_lmer", "count_lm", "count_lmer")
fuzz_modes = c("calibration", "realistic")

is_random = function(model)
{
    model %in% c("lmer", "zinf_lmer", "count_lmer")
}

is_zinf = function(model)
{
    model %in% c("zinf_lm", "zinf_lmer")
}

is_count = function(model)
{
    model %in% c("count_lm", "count_lmer")
}

rand_design = function(n_filter = sample(10:60, 1L), n_rep = sample(2:6, 1L),
                       n_cont = sample(0:3, 1L), has_factor = runif(1L) < 0.3,
                       n_site = sample(3:10, 1L), n_trt = sample(2:4, 1L))
# filter-level predictors, expanded to tech reps
{
    filt = data.frame(filter = factor(seq_len(n_filter)),
                      site = factor(sample(rep_len(seq_len(n_site), n_filter))),
                      z1 = rnorm(n_filter))
    # x1 is kept near unit scale so it can carry a random slope
    scales = c(10^runif(1L, -0.5, 0.5), 10^runif(2L, -1, 2.5))
    for(k in seq_len(n_cont))
        filt[[paste0("x", k)]] = round(runif(n_filter) * scales[k], 3)
    if(has_factor)
        filt$trt = factor(sample(rep_len(letters[seq_len(n_trt)], n_filter)))
    d = filt[rep(seq_len(n_filter), each = n_rep), ]
    d$rep = rep(seq_len(n_rep), n_filter)
    rownames(d) = NULL
    d
}

rand_terms = function(design, model, p_no_int = 0.1, p_slope = 0.25)
# fixed terms, random terms, and zero-inflation term
{
    fixed = c(grep("^x", names(design), value = TRUE),
              if("trt" %in% names(design)) "trt")
    intercept = !("trt" %in% fixed && runif(1L) < p_no_int)
    random = data.frame(var = character(0), group = character(0))
    if(is_random(model)){
        groups = list("filter", "site", c("filter", "site"))[[sample(3L, 1L)]]
        random = data.frame(var = "(Intercept)", group = groups)
        if("site" %in% groups && "x1" %in% fixed && runif(1L) < p_slope)
            random = rbind(random, data.frame(var = "x1", group = "site"))
    }
    list(fixed = fixed, intercept = intercept, random = random,
         zinf = if(is_zinf(model)) sample(c("1", "z1"), 1L))
}

random_term_strings = function(random)
# "(1 | g)" or "(1 + x | g)" per grouping factor
{
    v = sub("(Intercept)", "1", random$var, fixed = TRUE)
    vars = tapply(v, factor(random$group, unique(random$group)), paste,
                  collapse = " + ")
    sprintf("(%s | %s)", vars, names(vars))
}

col_range = function(X)
{
    apply(X, 2, max) - apply(X, 2, min)
}

build_formula = function(terms, response)
{
    rhs = c(if(!terms$intercept) "0", terms$fixed,
            if(nrow(terms$random)) random_term_strings(terms$random))
    rhs = if(length(rhs)) paste(rhs, collapse = " + ") else "1"
    if(!is.null(terms$zinf))
        rhs = paste(rhs, "|", terms$zinf)
    as.formula(paste(response, "~", rhs), env = globalenv())
}

fixed_matrix = function(terms, data)
{
    rhs = c(if(!terms$intercept) "0", terms$fixed)
    rhs = if(length(rhs)) paste(rhs, collapse = " + ") else "1"
    model.matrix(as.formula(paste("~", rhs)), data)
}

rand_std_curve = function(n, p_multi = 0.2)
# one curve, or 2-3 curves assigned per row
{
    k = if(runif(1L) < p_multi) sample(2:3, 1L) else 1L
    alpha = runif(k, 18, 25)
    beta = runif(k, -1.8, -1.3)
    if(k == 1L)
        return(list(alpha = alpha, beta = beta))
    i = sample(k, n, replace = TRUE)
    list(alpha = alpha[i], beta = beta[i])
}

eta_center = function(model, std, upper, below_upper = c(-1.5, 4))
# typical linear predictor: ln[eDNA] for a mean Cq a few cycles under the
# limit, or log count
{
    if(is_count(model))
        return(runif(1L, 0, 5))
    cq = upper - runif(1L, below_upper[1], below_upper[2])
    (cq - mean(std$alpha)) / mean(std$beta)
}

column_kind = function(X)
{
    kind = ifelse(startsWith(colnames(X), "trt"), "trt", "cont")
    kind[colnames(X) == "(Intercept)"] = "int"
    kind
}

fixed_prior = function(X, center, count, int_sd = if(count) runif(1L, 0.5, 1.5)
                                                  else runif(1L, 1, 3))
# per-column normal prior; location chosen so the mean eta sits near center
{
    kind = column_kind(X)
    rng = col_range(X)
    loc = sd = numeric(ncol(X))
    cont = kind == "cont"
    loc[cont] = runif(sum(cont), -1, 1) / rng[cont]
    sd[cont] = runif(sum(cont), 0.3, 1.5) / rng[cont]
    has_int = any(kind == "int")
    trt = kind == "trt"
    loc[trt] = if(has_int) 0 else center
    sd[trt] = if(has_int) runif(sum(trt), 0.5, 1.5) else int_sd
    shift = sum(loc[cont] * colMeans(X[, cont, drop = FALSE]))
    loc[kind == "int"] = center - shift
    loc[trt & !has_int] = center - shift
    sd[kind == "int"] = int_sd
    data.frame(loc = loc, sd = sd, kind = kind, row.names = colnames(X))
}

fixed_truth_realistic = function(X, center, effect = 3)
# effects shift eta by up to +/- effect across a predictor's range
{
    kind = column_kind(X)
    rng = col_range(X)
    b = numeric(ncol(X))
    cont = kind == "cont"
    b[cont] = runif(sum(cont), -effect, effect) / rng[cont]
    has_int = any(kind == "int")
    trt = kind == "trt"
    b[trt] = runif(sum(trt), -2, 2) + if(has_int) 0 else center
    shift = sum(b[cont] * colMeans(X[, cont, drop = FALSE]))
    b[kind == "int"] = center - shift
    b[trt & !has_int] = b[trt & !has_int] - shift
    setNames(b, colnames(X))
}

fixed_labels = function(X)
{
    ifelse(colnames(X) == "(Intercept)", "intercept",
           paste0("beta:", colnames(X)))
}

sigma_truth = function(model, mode)
# calibration draws from the prior fixed in each Stan file
{
    if(is_count(model))
        return(numeric(0))
    s = if(mode == "realistic") runif(1L, 0.3, 2)
        else if(is_random(model)) rexp(1L)
        else abs(rnorm(1L))
    c(sigma_ln_eDNA = s)
}

rand_sigma_truth = function(random, data, mode, count, rate)
# sd per random term; slope sds scaled by the predictor range
{
    if(!nrow(random))
        return(numeric(0))
    s = if(mode == "realistic") runif(nrow(random), 0.1, if(count) 1 else 1.5)
        else rexp(nrow(random), rate)
    slope = random$var != "(Intercept)"
    if(mode == "realistic" && any(slope))
        s[slope] = s[slope] / col_range(as.matrix(data[random$var[slope]]))
    setNames(s, paste0("rand_sigma:", random$var, ":", random$group))
}

zinf_prior = function()
# random settings for the nz_alpha prior in calibration mode
{
    normal(runif(1L, -1, 3), runif(1L, 0.5, 2))
}

zinf_truth = function(zinf, mode, prior)
# nz_* is the logit probability of the non-zero component
{
    if(is.null(zinf))
        return(numeric(0))
    a = if(mode == "realistic") qlogis(1 - runif(1L, 0, 0.3))
        else rnorm(1L, prior$location, prior$scale)
    b = if(mode == "realistic") runif(1L, -1.5, 1.5) else rnorm(1L)
    c(nz_alpha = a, if(zinf == "z1") c("nz_beta:z1" = b))
}

scenario_priors = function(model, mode, prior, rate, zprior)
# an empty list means the package defaults
{
    if(mode == "realistic")
        return(list())
    has_int = prior$kind == "int"
    p = list(prior_intercept = if(any(has_int))
                 normal(prior$loc[has_int], prior$sd[has_int])
             else normal(),
             priors = normal(prior$loc[!has_int], prior$sd[!has_int],
                             autoscale = FALSE))
    if(is_random(model))
        p$prior_random_variance = exponential(rate)
    if(is_zinf(model))
        p$prior_zinf_intercept = zprior
    p
}

draw_truth = function(model, mode, terms, data, std, upper)
# true values and the priors passed to the fit
{
    X = fixed_matrix(terms, data)
    center = eta_center(model, std, upper)
    count = is_count(model)
    prior = fixed_prior(X, center, count)
    rate = runif(1L, 1, 4)
    zprior = if(is_zinf(model)) zinf_prior()
    b = if(mode == "realistic")
            fixed_truth_realistic(X, center, if(count) 2 else 3)
        else rnorm(ncol(X), prior$loc, prior$sd)
    truth = c(setNames(b, fixed_labels(X)),
              sigma_truth(model, mode),
              rand_sigma_truth(terms$random, data, mode, count, rate),
              zinf_truth(terms$zinf, mode, zprior))
    list(truth = truth, X = X,
         priors = scenario_priors(model, mode, prior, rate, zprior))
}
