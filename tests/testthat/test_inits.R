big_x_data = function(n = 70)
# counts near 100 and one predictor in the hundreds, as in fuzz seed 3
{
    set.seed(3)
    d = data.frame(x1 = runif(n, 0, 2), x2 = runif(n, 0, 300), site = gl(4, 1, n))
    eff = c(0.5, 0.3, -0.6, -0.2)
    d$count = rpois(n, exp(4.5 + 0.1 * d$x1 - 0.001 * d$x2 + eff[d$site]))
    d
}

prep_count = function(f, d, centered = "auto")
{
    ml = gen_model_list_lmer(f, d)
    md = prep_data.countr(ml, 1, 1, Cq_upper = 1, prior_int = normal(3, 5),
                          prior_b = normal(), rand_sd = exponential())
    md$centered = choose_centered(md, ml, centered)
    md
}

test_that("Count inits match the Stan parameters and start near the data", {
    d = big_x_data()
    expect_null(count_init(list(), "lm"))
    for(cen in c(TRUE, FALSE)){
        md = prep_count(count ~ x1 + x2 + (1 + x2 || site), d, cen)
        f = count_init(md, "countr")
        expect_identical(f(1), f(1))
        expect_false(identical(f(1), f(2)))
        for(ch in 1:4){
            i = f(ch)
            expect_length(i$intercept, 1L)
            expect_length(i$betas, md$K)
            expect_length(i$rand_sigma, md$N_grp)
            expect_length(i$rand_betas_raw, md$K_r - md$N_grp)
            expect_lt(abs(i$intercept - log(mean(d$count))), 0.51)
            # fixed effects move the log mean by at most 0.5 each
            expect_true(all(abs(i$betas) * apply(abs(md$X), 2, max) <= 0.5))
            s = tapply(apply(abs(md$X_r), 2, max), md$group, max)
            expect_true(all(i$rand_sigma * s <= 0.5))
            if(cen)
                expect_true(all(abs(i$rand_betas_raw) *
                                rep(s, md$grp_size - 1L) <= 1))
        }
    }
    md = prep_data.count(gen_model_list_lm(count ~ 0 + site + x2, d), 1, 1,
                         Cq_upper = 1, prior_int = normal(3, 5), prior_b = normal())
    i = count_init(md, "count")(1)
    expect_length(i$intercept, 0L)
    expect_length(i$betas, md$K)
    expect_null(i$rand_sigma)
})

test_that("Count models converge with a predictor in the hundreds", {
    skip_on_cran()
    d = big_x_data()
    m = eDNA_count_lmer(count ~ x1 + x2 + (1 | site), d, seed = 1,
                        refresh = 0L, show_messages = FALSE)
    s = m@fit$summary(c("intercept", "betas", "rand_sigma"), "rhat")
    expect_true(all(s$rhat < 1.05))
    # a user's init still wins
    m = eDNA_count_lm(count ~ x1 + x2, d, init = 0, seed = 1, chains = 1L,
                      refresh = 0L, show_messages = FALSE)
    expect_equal(m@fit$metadata()$init, 0)
})
