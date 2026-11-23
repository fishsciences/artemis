context("Prep data")

vars = list(distance = c(0, 15, 50),
            volume = c(25, 50),
            biomass = 100,
            alive = 1,
            tech_rep = 1:10,
            rep = 1:3, Cq = 1)

X = expand.grid(vars)
betas = c(distance = .002, volume = -0.57, biomass = 1, alive = 1)

test_that("Prep data", {
    ## lm
    ml = gen_model_list_lm(Cq ~ distance, X)
    ans = prep_data.sim(ml, 21, -1.5, 1, betas, 0.08)

    expect_is(ans, "list")

    expect_true(all(sapply(ans[c("groups", "rand_var_shared", "rand_sigma")], length) == 0))
    expect_true(all(sapply(ans[c("has_random", "n_rand")], `==`, 0)))

    ## lmer
    mler = gen_model_list_lmer(Cq ~ distance + (1|volume), X)
    ans = prep_data.sim(mler, 21, -1.5, 1, betas, 0.08, rand_sd = 0.1)

    expect_is(ans, "list")

    expect_true(all(sapply(ans[c("groups", "rand_x", "rand_sigma")], length) != 0))
})

test_that("Mixed model data keeps random effect columns in group order", {
    set.seed(2)
    d = data.frame(Cq = c(rep(40, 6), runif(18, 25, 35)), x = rnorm(24),
                   site = gl(3, 1, 24), filt = gl(4, 6))
    ml = gen_model_list_lmer(Cq ~ x + (1 + x | site) + (1 | filt), d)
    md = prep_data.lmer(ml, 21, -1.5, Cq_upper = 40,
                        prior_int = normal(), prior_b = normal(),
                        rand_sd = exponential())

    expect_equal(as.vector(md$grp_size), tabulate(ml$groups))
    expect_equal(sum(md$grp_size), md$K_r)
    expect_equal(length(md$grp_size), md$N_grp)
    expect_false(is.unsorted(md$group))

    # censored/observed split moves rows only, never columns
    i = d$Cq < 40
    expect_equal(rbind(md$X_obs_r, md$X_cens_r), ml$rand_x[c(which(i), which(!i)), ])

    d$count = rpois(24, 3)
    mc = gen_model_list_lmer(count ~ x + (1 + x | site), d)
    mdc = prep_data.countr(mc, prior_int = normal(), prior_b = normal(),
                           rand_sd = exponential())
    expect_equal(as.vector(mdc$grp_size), tabulate(mc$groups))
    expect_equal(mdc$X_r, mc$rand_x)
})

test_that("Count response conversion", {
    d = data.frame(y = c(0, 3, 10), x = 1:3)
    ml = gen_model_list_lm(y ~ x, d)
    # integer-valued doubles convert silently
    ans = expect_silent(prep_data.count(ml, prior_int = normal(), prior_b = normal()))
    expect_true(is.integer(ans$y))

    ml$y = c(0.4, 3, 10.6)
    expect_warning(prep_data.count(ml, prior_int = normal(), prior_b = normal()),
                   "not integer")
    ans = suppressWarnings(prep_data.count(ml, prior_int = normal(), prior_b = normal()))
    expect_equal(ans$y, c(0L, 3L, 11L))
})

test_that("Random effect matrices stay matrices with one censored row", {
    d = eDNA_data[1:30, ]
    d$Cq = pmin(d$Cq, 39)
    d$Cq[1] = 40
    ml = gen_model_list_lmer(Cq ~ Distance_m + (1|FilterID), d)
    md = prep_data.lmer(ml, 21.2, -1.5, 0, 40, normal(), normal(), exponential())
    expect_true(is.matrix(md$X_cens_r))
    expect_equal(dim(md$X_cens_r), c(1L, md$K_r))
})

test_that("remove_intercept only drops the intercept column", {
    x = cbind("(Intercept)" = 1, Intercept_dist = 1:3, b = 3:1)
    expect_equal(colnames(remove_intercept(x)), c("Intercept_dist", "b"))
})

test_that("Autoscaled priors shrink for wide predictors", {
    x = data.frame(a = c(0, 100, 200, 300), b = c(0, 1, 0, 1))
    y = c(1, 2, 3, 5)
    p = prep_priors(normal(0, 1), x, y)
    expect_equal(as.vector(p$scale), c(sd(y) / sd(x$a), sd(y)))
})

test_that("Single observed or censored row reaches Stan as an array", {
    d = data.frame(Cq = c(40, 30, 40), x = 1:3)
    md = prep_data.lm(gen_model_list_lm(Cq ~ x, d), 21, -1.5, Cq_upper = 40,
                      prior_int = normal(), prior_b = normal())
    expect_false(is.null(dim(md$y_obs)))
    d$Cq = c(30, 40, 30)
    md = prep_data.lm(gen_model_list_lm(Cq ~ x, d), 21, -1.5, Cq_upper = 40,
                      prior_int = normal(), prior_b = normal())
    expect_false(is.null(dim(md$L)))
})

prep_levels = function(f, d, prior_b, gen = gen_model_list_lm,
                       fun = prep_data.lm, prior_int = normal(-12, 4))
{
    fun(gen(f, d), 21, -1.5, Cq_upper = 40, prior_int = prior_int,
        prior_b = prior_b, rand_sd = exponential())
}

test_that("Factor levels get the intercept prior when there is no intercept", {
    set.seed(3)
    d = data.frame(Cq = runif(24, 25, 40), count = rpois(24, 5), x = rnorm(24),
                   trt = gl(3, 8), filt = gl(6, 4))
    md = prep_levels(Cq ~ 0 + trt + x, d, normal())
    expect_equal(as.vector(md$prior_mu), c(-12, -12, -12, 0))
    expect_equal(as.vector(md$prior_sd)[1:3], rep(4, 3))
    expect_equal(as.vector(md$prior_sd)[4],
                 as.vector(prep_levels(Cq ~ trt + x, d, normal())$prior_sd)[3])
    ## the factor need not be the first term
    md = prep_levels(Cq ~ 0 + x + trt, d, normal())
    expect_equal(as.vector(md$prior_mu), c(0, -12, -12, -12))
    ## mixed model goes through the same path
    md = prep_levels(Cq ~ 0 + trt + x + (1 | filt), d, normal(),
                     gen_model_list_lmer, prep_data.lmer)
    expect_equal(as.vector(md$prior_mu), c(-12, -12, -12, 0))
    ## per-column priors are kept as given
    md = prep_levels(Cq ~ 0 + trt + x, d, normal(1:4, 4:1, autoscale = FALSE))
    expect_equal(as.vector(md$prior_mu), 1:4)
    expect_equal(as.vector(md$prior_sd), 4:1)
    ## models with an intercept, or no factor, are unchanged
    md = prep_levels(Cq ~ trt + x, d, normal())
    expect_equal(as.vector(md$prior_mu), c(0, 0, 0))
    md = prep_levels(Cq ~ 0 + x, d, normal())
    expect_equal(as.vector(md$prior_mu), 0)
    md = prep_levels(count ~ 0 + trt, d, normal(), fun = prep_data.count)
    expect_equal(as.vector(md$prior_mu), rep(-12, 3))
})

test_that("Centering is chosen per random-effect term", {
    set.seed(4)
    # 40 filters with 2 rows each, nested in 4 sites with 20 rows each
    d = data.frame(Cq = runif(80, 30, 36), count = rpois(80, 200),
                   filt = gl(40, 2), site = gl(4, 20))
    f = Cq ~ (1 | filt) + (1 | site)
    ml = gen_model_list_lmer(f, d)
    md = prep_levels(f, d, normal(), gen_model_list_lmer, prep_data.lmer)
    s = setNames(centering_score(md), ml$group_names)
    expect_gt(s[["(Intercept):site"]], s[["(Intercept):filt"]])
    expect_equal(as.vector(choose_centered(md, ml)), as.integer(s > 15))
    expect_equal(as.vector(choose_centered(md, ml, threshold = 0)), c(1L, 1L))
    ## a wider prior on the sd raises every score
    md2 = md
    md2$rand_sd = md$rand_sd / 2
    expect_equal(centering_score(md2), 4 * centering_score(md))
    ## large counts make every term informative
    mc = prep_levels(count ~ (1 | filt) + (1 | site), d, normal(),
                     gen_model_list_lmer, prep_data.countr)
    expect_true(all(choose_centered(mc, ml) == 1L))
    expect_equal(as.vector(choose_centered(md, ml, FALSE)), c(0L, 0L))
})

test_that("Centering choices are named by grouping factor", {
    set.seed(4)
    d = data.frame(Cq = runif(80, 30, 36), x = rnorm(80),
                   filt = gl(40, 2), site = gl(4, 20), yr = gl(2, 1, 80))
    # lme4 stores filt first (more levels), whatever the formula order
    f = Cq ~ (1 | site) + (1 | filt)
    ml = gen_model_list_lmer(f, d)
    md = prep_levels(f, d, normal(), gen_model_list_lmer, prep_data.lmer)
    expect_equal(ml$group_factor, c("filt", "site"))
    # threshold = Inf: every term not named is non-centered
    expect_equal(as.vector(choose_centered(md, ml, c(site = TRUE), Inf)), c(0L, 1L))
    expect_equal(as.vector(choose_centered(md, ml, list(filt = TRUE), Inf)), c(1L, 0L))
    expect_equal(as.vector(choose_centered(md, ml, c(site = FALSE), 0)), c(1L, 0L))

    # per coefficient, as in lme4::ranef()
    ml = gen_model_list_lmer(Cq ~ (1 + x || site) + (1 | filt), d)
    i = match(c("(Intercept):site", "x:site", "(Intercept):filt"), ml$group_names)
    m = match_centered(list(site = c("(Intercept)" = TRUE, x = FALSE)),
                       ml$group_factor, ml$group_coef)
    expect_equal(m[i], c(TRUE, FALSE, NA))
    m = match_centered(list(site = c(x = TRUE)), ml$group_factor, ml$group_coef)
    expect_equal(m[i], c(NA, TRUE, NA))

    # interaction parts in any order; lme4 names (1 | site/yr) as yr:site
    ml = gen_model_list_lmer(Cq ~ (1 | site/yr), d)
    expect_true("yr:site" %in% ml$group_factor)
    m = match_centered(c("site:yr" = TRUE), ml$group_factor, ml$group_coef)
    expect_equal(m[ml$group_factor == "yr:site"], TRUE)
    expect_true(is.na(m[ml$group_factor == "site"]))

    ml = gen_model_list_lmer(Cq ~ (1 + x || site) + (1 | filt), d)
    bad = list("yes", NA, 1, c(TRUE, FALSE), c(site = NA), c(plot = TRUE),
               list(site = c(z = TRUE)), list(site = c(TRUE, FALSE)),
               c(TRUE, site = FALSE))
    for(b in bad)
        expect_error(match_centered(b, ml$group_factor, ml$group_coef),
                     "random_centered", info = deparse(b))
})
