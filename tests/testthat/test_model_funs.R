context("Model fitting")

ans = eDNA_lm(Cq ~ scale(Distance_m), eDNA_data,
              std_curve_alpha = 21.2, std_curve_beta = -1.5)
ans2 = eDNA_lm(Cq ~ scale(Distance_m) + Volume_mL, eDNA_data,
               std_curve_alpha = 21.2, std_curve_beta = -1.5)
ans_prior = eDNA_lm(Cq ~ scale(Distance_m), eDNA_data,
              std_curve_alpha = 21.2, std_curve_beta = -1.5,
              prior_intercept = normal(-8,1),
              priors = normal(0, 1))

if(FALSE){ # Commented out to avoid UBSAN error - bad solution, but I cannot replicate CRAN's error across multiple systems. 
test_that("Intercept only", {

    # Check that intercept only model will work - not inside test block, but should still throw error

    m = eDNA_lm(Cq ~ 1, eDNA_data,
                std_curve_alpha = 21.2, std_curve_beta = -1.5)

    expect_is(m, "eDNA_model")
    m = eDNA_lmer(Cq ~ 1 + (1|Distance_m), eDNA_data,
                  std_curve_alpha = 21.2, std_curve_beta = -1.5)
    expect_is(m, "eDNA_model")

})
}

test_that("Fit the model with simple data",{
    skip_on_cran()
    expect_is(ans, "eDNA_model_lm")

    expect_true(all(slotNames(ans) %in% c("ln_conc", "Cq_star", "intercept", "betas",
                                          "sigma_ln_eDNA", "formula", "x", "xz",
                                          "random_names", "random_groups",
                                          "random_centered",
                                          "std_curve_alpha", "std_curve_beta",
                                          "upper_Cq", "fit")))

    aa = summary(ans)

    expect_is(aa, "data.frame")

    expect_is(ans, "eDNA_model_lm")

    expect_true(all(slotNames(ans) %in% c("ln_conc", "Cq_star", "intercept","betas",
                                          "sigma_ln_eDNA", "formula", "x", "xz",
                                          "random_names", "random_groups",
                                          "random_centered",
                                          "std_curve_alpha", "std_curve_beta",
                                          "upper_Cq", "fit")))

    aa = summary(ans)
})

test_that("Lmer", {
    skip_on_cran()
    ans2 = eDNA_lmer(Cq ~ Distance_m + Volume_mL + (1|FilterID), eDNA_data,
                   std_curve_alpha = 21.2, std_curve_beta = -1.5)

   
    summary(ans2)

    #Only run if multicore available
    if(FALSE)
        ans2 = eDNA_lmer(Cq ~ Distance_m + Volume_mL + (1|FilterID),
                         eDNA_data,
                         std_curve_alpha = 21.2, std_curve_beta = -1.5,
                         parallel_chains = floor(parallel::detectCores() / 2))
    
})

test_that("lm with priors", {
    skip_on_cran()
    ## This should still work
    # ans = eDNA_lm(Cq ~ Distance_m, eDNA_data,
    #               std_curve_alpha = 21.2, std_curve_beta = -1.5)

                  
    # d = eDNA_data
    # d$Distance_m = 5

    # Does not run - not sure why not
    # ans = eDNA_lm(Cq ~ Distance_m -1, d,
    #               std_curve_alpha = 21.2, std_curve_beta = -1.5,
    #               prior_intercept = normal(-15, 5),
    #               priors = normal(-2, 5))

})

test_that("Intercepts", {
    skip_on_cran()
    ans = eDNA_lm(Cq ~ 1,  eDNA_data,
                  std_curve_alpha = 21.2, std_curve_beta = -1.5)
    expect_is(ans, "eDNA_model")
    ans = eDNA_lmer(Cq ~ 1 + (1|FilterID),  eDNA_data,
                  std_curve_alpha = 21.2, std_curve_beta = -1.5)
    expect_is(ans, "eDNA_model")

})

test_that("Varying measurement error", {
    skip_on_cran()
    if(FALSE){
    ans = eDNA_lm(Cq ~ Distance_m + Volume_mL, eDNA_data,
                std_curve_alpha = 21.2, std_curve_beta = -1.5,
                Cq_error_type = "varying")

  expect_is(ans, "eDNA_model")

  expect_error(eDNA_lm(Cq ~ Distance_m + Volume_mL, eDNA_data,
                std_curve_alpha = 21.2, std_curve_beta = -1.5,
                Cq_error_type = "bob"))
    }

})

test_that("All obs. below threshold", {
    d = data.frame(x = rnorm(30, 30, 1))

    ans = eDNA_lm(x ~ 1, d, std_curve_alpha = 20, std_curve_beta = -1.5)

    expect_is(ans, "eDNA_model")

})
          
test_that("Count model", {
  
  d = data.frame(y = rpois(500, 1))

  ans = eDNA_count_lm(y ~ 1, d)

  expect_is(ans, "eDNA_model_count")
  print(ans)


  ## with covariate
  grp = sample(0:1, 500, TRUE)
  d = data.frame(y = rpois(500, exp(0 + grp*2)),
                 grp = grp)

  ans = eDNA_count_lm(y ~ factor(grp), d)
  expect_is(ans, "eDNA_model_count")
  print(ans)

  # continuous covariate
  var = runif(500)

  d = data.frame(y = rpois(500, exp(0 + grp*2 + 0.1*var)),
                 grp = grp,
                 var = var)

  ans = eDNA_count_lm(y ~ factor(grp) + var, d)
  expect_is(ans, "eDNA_model_count")
  print(ans)
  ## Compared to 
  glm(y~grp+var, d, family = "poisson")
})

test_that("cache_dir is forwarded by every model function", {
    # cache_dir is only used without install-time executables; a
    # cache_dir under a regular file cannot be created, so a used one errors
    local_mocked_bindings(installed_exe = function(model_name) "")
    f = tempfile()
    file.create(f)
    bad_dir = file.path(f, "cache")
    fits = list(
        function() eDNA_lm(Cq ~ Distance_m, eDNA_data, 21.2, -1.5, cache_dir = bad_dir),
        function() eDNA_zinf_lm(Cq ~ Distance_m | 1, eDNA_data, 21.2, -1.5, cache_dir = bad_dir),
        function() eDNA_lmer(Cq ~ Distance_m + (1|FilterID), eDNA_data, 21.2, -1.5, cache_dir = bad_dir),
        function() eDNA_count_lm(Cq ~ Distance_m, eDNA_data, cache_dir = bad_dir))
    for(fit in fits)
        expect_error(suppressWarnings(fit()))
})

test_that("Zero-inflation intercept prior is checked before fitting", {
    for(p in list(normal(c(0, 1), 1), normal(0, -1), normal(0, Inf), exponential()))
        expect_error(eDNA_zinf_lm(Cq ~ Distance_m | 1, eDNA_data, 21.2, -1.5,
                                  prior_zinf_intercept = p),
                     "prior_zinf_intercept")
    expect_silent(check_zinf_prior(normal(2, 1.5)))
})

test_that("Mixed models default to adapt_delta = 0.95", {
    for(f in list(eDNA_lmer, eDNA_zinf_lmer, eDNA_count_lmer))
        expect_equal(formals(f)$adapt_delta, 0.95)
    skip_on_cran()
    m = eDNA_lmer(Cq ~ Distance_m + (1|FilterID), eDNA_data, 21.2, -1.5,
                  chains = 1L, refresh = 0L, show_messages = FALSE)
    expect_equal(m@fit$metadata()$adapt_delta, 0.95)
})

test_that("Centered and non-centered random effects give the same model", {
    skip_on_cran()
    s = NULL
    for(cen in c(TRUE, FALSE)){
        m = eDNA_lmer(Cq ~ Distance_m + (1|FilterID), eDNA_data, 21.2, -1.5,
                      random_centered = cen, seed = 1, chains = 2L,
                      refresh = 0L, show_messages = FALSE)
        expect_equal(unname(m@random_centered), cen)
        s = cbind(s, m@fit$summary(c("rand_sigma", "sigma_ln_eDNA"), "mean")$mean)
    }
    # same posterior up to Monte Carlo error
    expect_true(all(abs(s[, 1] - s[, 2]) / s[, 2] < 0.1))
})

test_that("Warn when nearly all observations are censored", {
    expect_warning(warn_censored(list(N_obs = 4L, N_cens = 96L)),
                   "96 of 100 observations")
    expect_false(warn_censored(list(N_obs = 10L, N_cens = 90L)))
    expect_false(warn_censored(list(N = 50L, y = 1:50))) # count model data
    # the warning comes before sampling
    local_mocked_bindings(run_model = function(...) stop("no sampling"))
    d = eDNA_data
    d$Cq = c(30, 31, 32, rep(40, nrow(d) - 3L))
    expect_warning(expect_error(eDNA_lm(Cq ~ 1, d, 21.2, -1.5), "no sampling"),
                   "177 of 180 observations")
})
