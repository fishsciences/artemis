# Base-R data simulators for the artemis fuzz tests, independent of the package
# Matt Espe
# November 2026

sim_term = function(var, group, sigma, data)
# sum-to-zero effects for one random term, matching the Stan prior
{
    g = data[[group]]
    u = rnorm(nlevels(g), 0, sigma)
    u = u - mean(u)
    x = if(var == "(Intercept)") 1 else data[[var]]
    list(eta = u[as.integer(g)] * x,
         effects = setNames(u, paste0("rand_beta:", var, ":", group,
                                      "[", levels(g), "]")))
}

sim_random = function(random, sigma, data)
# summed contribution of all random terms, plus true effects
{
    if(!nrow(random))
        return(list(eta = 0, effects = numeric(0)))
    terms = Map(sim_term, random$var, random$group, sigma,
                MoreArgs = list(data = data))
    list(eta = Reduce(`+`, lapply(terms, `[[`, "eta")),
         effects = unlist(unname(lapply(terms, `[[`, "effects"))))
}

sim_cq = function(eta, sigma, alpha, beta, upper, p_detect = 1)
# censored Cq; structural zeros are recorded at the upper limit
{
    ln_conc = rnorm(length(eta), eta, sigma)
    cq = pmin(ln_conc * beta + alpha, upper)
    cq[runif(length(eta)) > p_detect] = upper
    cq
}

detect_prob = function(truth, data)
{
    z = if("nz_beta:z1" %in% names(truth)) truth[["nz_beta:z1"]] * data$z1 else 0
    plogis(truth[["nz_alpha"]] + z)
}

sim_response = function(model, eta, truth, data, std, upper)
{
    if(is_count(model))
        return(rpois(length(eta), exp(eta)))
    p = if(is_zinf(model)) detect_prob(truth, data) else 1
    sim_cq(eta, truth[["sigma_ln_eDNA"]], std$alpha, std$beta, upper, p)
}

accept_data = function(model, mode, y, eta, upper, min_obs = 5L,
                       max_cens = 0.85, max_eta = 15)
# calibration keeps every Cq draw, since any rejection biases the ranks;
# counts are only rejected when exp(eta) would overflow rpois()
{
    if(is_count(model))
        return(max(eta) < max_eta)
    if(mode == "calibration")
        return(TRUE)
    cens = mean(y >= upper)
    sum(y < upper) >= min_obs && cens > 0 && cens <= max_cens
}

draw_scenario = function(model, mode)
# one design, truth, and simulated data set
{
    data = rand_design()
    terms = rand_terms(data, model)
    std = rand_std_curve(nrow(data))
    upper = runif(1L, 38, 45)
    tr = draw_truth(model, mode, terms, data, std, upper)
    sig = tr$truth[startsWith(names(tr$truth), "rand_sigma:")]
    re = sim_random(terms$random, sig, data)
    eta = drop(tr$X %*% tr$truth[seq_len(ncol(tr$X))]) + re$eta
    response = if(is_count(model)) "count" else "Cq"
    data[[response]] = sim_response(model, eta, tr$truth, data, std, upper)
    list(model = model, mode = mode, data = data,
         formula = build_formula(terms, response),
         std_alpha = std$alpha, std_beta = std$beta, upper_Cq = upper,
         priors = tr$priors, truth = c(tr$truth, re$effects),
         ok = accept_data(model, mode, data[[response]], eta, upper))
}

make_scenario = function(model, mode, max_tries = 100L)
# redraw until the data are usable; the count of rejections is kept
{
    for(i in seq_len(max_tries)){
        sc = draw_scenario(model, mode)
        if(sc$ok){
            sc$n_reject = i - 1L
            return(sc)
        }
    }
    stop("No usable scenario after ", max_tries, " tries")
}
