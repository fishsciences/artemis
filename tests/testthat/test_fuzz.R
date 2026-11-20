# Short parameter-recovery fuzz test; runs only when ARTEMIS_FUZZ=true
# Matt Espe
# November 2026

fuzz_dir = test_path("..", "fuzz")

load_fuzz = function(dir)
{
    env = new.env()
    for(f in c("fuzz_scenarios.R", "fuzz_sim.R", "fuzz_fit.R", "fuzz_check.R"))
        sys.source(file.path(dir, f), envir = env)
    env
}

skip_fuzz = function(dir)
{
    skip_if(Sys.getenv("ARTEMIS_FUZZ") != "true", "Set ARTEMIS_FUZZ=true to run")
    skip_if_not(dir.exists(dir), "tests/fuzz is not in the built package")
}

cens_check = function(cq, upper, mu, s, p_zero)
# observed censoring vs. the analytic rate, in standard errors
{
    p = p_zero + (1 - p_zero) * pnorm(upper, mu, s, lower.tail = FALSE)
    abs(mean(cq >= upper) - p) / sqrt(p * (1 - p) / length(cq))
}

test_that("simulators agree with sim_eDNA_lm on censoring", {
    skip_fuzz(fuzz_dir)
    fz = load_fuzz(fuzz_dir)
    set.seed(1)
    n = 4000L
    pkg = sim_eDNA_lm(Cq ~ 1, list(Cq = 1, rep = seq_len(n)), betas = -8,
                      sigma_ln_eDNA = 1.2, std_curve_alpha = 21,
                      std_curve_beta = -1.5, upper_Cq = 35, prob_zero = 0.1)
    own = fz$sim_cq(rep(-8, n), 1.2, 21, -1.5, 35, p_detect = 0.9)
    expect_lt(cens_check(as.vector(pkg@Cq_star), 35, 33, 1.8, 0.1), 4)
    expect_lt(cens_check(own, 35, 33, 1.8, 0.1), 4)
})

test_that("simulators agree with sim_eDNA_lmer on group variance", {
    skip_fuzz(fuzz_dir)
    fz = load_fuzz(fuzz_dir)
    set.seed(2)
    vars = list(Cq = 1, grp = seq_len(1000L), rep = seq_len(5L))
    pkg = sim_eDNA_lmer(Cq ~ (1 | grp), vars, betas = -8, sigma_ln_eDNA = 0.5,
                        sigma_rand = 1, std_curve_alpha = 21,
                        std_curve_beta = -1.5, upper_Cq = 100, prob_zero = 0)
    d = expand.grid(vars)
    d$grp = factor(d$grp)
    re = fz$sim_term("(Intercept)", "grp", 1, d)
    own = fz$sim_cq(-8 + re$eta, 0.5, 21, -1.5, 100)
    # between-group variance of the group means: 1.5^2 * (1 + 0.5^2 / 5)
    target = 2.25 * (1 + 0.25 / 5)
    tol = 4 * target * sqrt(2 / 999)
    expect_lt(abs(var(tapply(as.vector(pkg@Cq_star), d$grp, mean)) - target), tol)
    expect_lt(abs(var(tapply(own, d$grp, mean)) - target), tol)
})

test_that("models recover simulated parameters", {
    skip_fuzz(fuzz_dir)
    fz = load_fuzz(fuzz_dir)
    n_rep = as.integer(Sys.getenv("ARTEMIS_FUZZ_REPS", "30"))
    g = expand.grid(seed = seq_len(n_rep), model = fz$fuzz_models,
                    stringsAsFactors = FALSE)
    res = parallel::mcMap(fz$run_replicate, g$seed, g$model, "calibration",
                          mc.cores = max(1L, parallel::detectCores() - 4L))
    errs = fz$error_table(res)
    expect_null(errs)
    tab = fz$param_table(res)
    out = fz$outlier_table(tab)
    expect_equal(nrow(out), 0L, info = toString(unique(out$model)))
    # pooled 90% coverage per model, one parameter per class and fit
    cov = fz$recovery_table(tab, min_n = 1L)
    hits = tapply(cov$cov90 * cov$n, cov$model, sum)
    n = tapply(cov$n, cov$model, sum)
    lo = qbinom(1e-4, n, 0.9)
    hi = qbinom(1 - 1e-4, n, 0.9)
    expect_true(all(hits >= lo & hits <= hi),
                info = paste(names(n), round(hits / n, 2), collapse = ", "))
})
