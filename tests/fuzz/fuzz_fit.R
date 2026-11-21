# Fit a fuzz scenario and summarize parameter recovery
# Matt Espe
# November 2026

fuzz_params_re = "^(intercept|betas|sigma_ln_eDNA|rand_sigma|rand_betas|nz_alpha|nz_beta)(\\[|$)"

fit_fun = function(model)
{
    switch(model,
           lm = eDNA_lm, lmer = eDNA_lmer,
           zinf_lm = eDNA_zinf_lm, zinf_lmer = eDNA_zinf_lmer,
           count_lm = eDNA_count_lm, count_lmer = eDNA_count_lmer)
}

fit_args = function(sc, chains, iter, output_dir, seed, centered = NA)
# centered: NA uses the package default; otherwise "auto", TRUE or FALSE
{
    args = list(formula = sc$formula, data = sc$data,
                chains = chains, parallel_chains = 1L,
                iter_warmup = iter, iter_sampling = iter,
                refresh = 0L, show_messages = FALSE,
                output_dir = output_dir, seed = seed)
    if(!is_count(sc$model))
        args = c(args, list(std_curve_alpha = sc$std_alpha,
                            std_curve_beta = sc$std_beta,
                            upper_Cq = sc$upper_Cq))
    if(is_random(sc$model) && !is.na(centered))
        args$random_centered = centered
    c(args, sc$priors)
}

stan_labels = function(nms, fit)
# map Stan names to the labels used for the true values
{
    idx = suppressWarnings(as.integer(sub("^.*\\[(\\d+)\\]$", "\\1", nms)))
    base = sub("\\[.*$", "", nms)
    lab = base
    i = base == "betas"
    lab[i] = paste0("beta:", names(fit@x)[idx[i]])
    i = base == "nz_beta"
    lab[i] = paste0("nz_beta:", names(fit@xz)[idx[i]])
    i = base == "rand_sigma"
    lab[i] = paste0("rand_sigma:", fit@random_groups[idx[i]])
    i = base == "rand_betas"
    lab[i] = paste0("rand_beta:", fit@random_names[idx[i]])
    lab
}

param_summary = function(draws, truth, n_rank = 99L)
# per parameter: posterior summaries, SBC rank of the truth, and z-score
{
    draws = draws[, names(truth), drop = FALSE]
    thin = draws[round(seq(1, nrow(draws), length.out = n_rank)), , drop = FALSE]
    q = apply(draws, 2, quantile, probs = c(0.05, 0.25, 0.75, 0.95))
    m = colMeans(draws)
    s = apply(draws, 2, sd)
    data.frame(label = names(truth), truth = unname(truth),
               mean = m, sd = s, q05 = q[1, ], q25 = q[2, ],
               q75 = q[3, ], q95 = q[4, ],
               rank = colSums(sweep(thin, 2, truth, "<")),
               z = (m - truth) / s, row.names = NULL)
}

fit_diagnostics = function(fit, s)
{
    ds = fit@fit$diagnostic_summary(quiet = TRUE)
    c(divergent = sum(ds$num_divergent), treedepth = sum(ds$num_max_treedepth),
      max_rhat = max(s$rhat, na.rm = TRUE),
      min_ess = min(s$ess_bulk, na.rm = TRUE))
}

check_labels = function(fit_labels, truth_labels)
# a mismatch means the model and the simulator disagree on the parameters
{
    extra = setdiff(fit_labels, truth_labels)
    missing = setdiff(truth_labels, fit_labels)
    if(length(extra) || length(missing))
        stop("Parameter mismatch. In fit only: ", toString(extra),
             ". In truth only: ", toString(missing))
}

recover_params = function(fit, truth)
{
    draws = unclass(fit@fit$draws(format = "draws_matrix"))
    stan_names = grep(fuzz_params_re, colnames(draws), value = TRUE)
    draws = draws[, stan_names, drop = FALSE]
    labels = stan_labels(stan_names, fit)
    colnames(draws) = labels
    check_labels(labels, names(truth))
    s = fit@fit$summary(variables = stan_names, "rhat", "ess_bulk")
    p = param_summary(draws, truth)
    i = match(stan_names[match(p$label, labels)], s$variable)
    p$rhat = s$rhat[i]
    p$ess = s$ess_bulk[i]
    list(params = p, diag = fit_diagnostics(fit, s),
         centered = fit@random_centered)
}

fit_scenario = function(sc, seed, chains = 4L, iter = 1000L, centered = NA,
                        output_dir = tempfile("fuzz_"))
# fit and summarize; CmdStan CSV files are removed afterwards
{
    dir.create(output_dir, recursive = TRUE)
    on.exit(unlink(output_dir, recursive = TRUE))
    args = fit_args(sc, chains, iter, output_dir, seed, centered)
    fit = suppressMessages(suppressWarnings(do.call(fit_fun(sc$model), args)))
    recover_params(fit, sc$truth)
}

run_replicate = function(seed, model, mode, chains = 4L, iter = 1000L,
                         centered = NA)
# one simulate-fit-summarize cycle; errors are returned, not thrown
{
    set.seed(seed)
    sc = make_scenario(model, mode)
    t0 = proc.time()[["elapsed"]]
    res = tryCatch(fit_scenario(sc, seed, chains, iter, centered),
                   error = conditionMessage)
    err = if(is.character(res)) res else NA_character_
    list(seed = seed, model = model, mode = mode,
         formula = paste(deparse(sc$formula), collapse = ""),
         n = nrow(sc$data), n_reject = sc$n_reject,
         cens = if(is_count(model)) NA else mean(sc$data$Cq >= sc$upper_Cq),
         scenario = sc, error = err,
         params = if(is.na(err)) res$params, diag = if(is.na(err)) res$diag,
         centered = if(is.na(err)) res$centered,
         seconds = proc.time()[["elapsed"]] - t0)
}

result_path = function(out_dir, seed, model, mode)
{
    file.path(out_dir, mode, model, sprintf("%07d.rds", seed))
}

save_replicate = function(seed, model, mode, out_dir, ...)
# written to a temporary name first so an interrupted run leaves no partial file
{
    path = result_path(out_dir, seed, model, mode)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    res = run_replicate(seed, model, mode, ...)
    tmp = paste0(path, ".tmp")
    saveRDS(res, tmp)
    file.rename(tmp, path)
    is.na(res$error)
}
