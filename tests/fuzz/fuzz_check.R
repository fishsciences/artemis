# Summary statistics for artemis fuzz results
# Matt Espe
# November 2026

read_result = function(path)
# the simulated data are dropped to keep memory low; --replay rebuilds them
{
    r = readRDS(path)
    r$scenario = NULL
    r
}

read_results = function(out_dir)
{
    files = list.files(out_dir, pattern = "\\.rds$", recursive = TRUE,
                       full.names = TRUE)
    lapply(files, read_result)
}

param_class = function(label)
# "rand_beta:(Intercept):site[3]" -> "rand_beta"
{
    sub(":.*$", "", label)
}

replicate_params = function(r)
{
    if(is.null(r$params))
        return(NULL)
    cbind(data.frame(seed = r$seed, model = r$model, mode = r$mode,
                     divergent = r$diag[["divergent"]]),
          r$params, class = param_class(r$params$label))
}

param_table = function(res)
{
    do.call(rbind, lapply(res, replicate_params))
}

one_per_fit = function(tab)
# one parameter per fit and class, so the pooled ranks are independent;
# the choice rotates with the seed
{
    key = paste(tab$mode, tab$model, tab$seed, tab$class)
    pos = ave(seq_along(key), key, FUN = seq_along)
    n = ave(seq_along(key), key, FUN = length)
    tab[pos == tab$seed %% n + 1L, ]
}

rank_test = function(rank, n_rank = 99L, n_bins = 10L)
# chi-square test of uniform ranks on 0..n_rank
{
    bins = cut(rank, seq(-0.5, n_rank + 0.5, length.out = n_bins + 1L))
    suppressWarnings(chisq.test(table(bins))$p.value)
}

group_stats = function(t)
{
    data.frame(mode = t$mode[1], model = t$model[1], class = t$class[1],
               n = nrow(t),
               cov50 = mean(t$q25 <= t$truth & t$truth <= t$q75),
               cov90 = mean(t$q05 <= t$truth & t$truth <= t$q95),
               mean_z = mean(t$z), sd_z = sd(t$z),
               rank_p = rank_test(t$rank))
}

recovery_table = function(tab, min_n = 50L, alpha = 0.001, cov90 = c(0.85, 0.95),
                          max_bias = 0.2, min_realistic = 200L)
# FAIL: calibration ranks not uniform (Bonferroni); FLAG: realistic
# coverage or bias outside tolerance
{
    tab = one_per_fit(tab)
    g = split(tab, list(tab$mode, tab$model, tab$class), drop = TRUE)
    st = do.call(rbind, lapply(g, group_stats))
    st$rank_p[st$mode != "calibration" | st$n < min_n] = NA
    st$rank_p_adj = p.adjust(st$rank_p, "bonferroni")
    st$status = "ok"
    flag = st$mode == "realistic" & st$n >= min_realistic &
        (st$cov90 < cov90[1] | st$cov90 > cov90[2] | abs(st$mean_z) > max_bias)
    st$status[flag] = "FLAG"
    st$status[!is.na(st$rank_p_adj) & st$rank_p_adj < alpha] = "FAIL"
    rownames(st) = NULL
    st[order(st$mode, st$model, st$class), ]
}

replicate_health = function(r)
{
    d = if(is.null(r$diag)) rep(NA_real_, 4L) else r$diag
    data.frame(mode = r$mode, model = r$model, seed = r$seed,
               error = !is.na(r$error), n_reject = r$n_reject,
               divergent = d[1] > 0, rhat_bad = d[3] > 1.05,
               ess_low = d[4] < 100, seconds = r$seconds, cens = r$cens)
}

heavy_censored = function(h, max_cens = 0.95)
# such Cq data carry almost no information, so divergences are expected
{
    !is.na(h$cens) & h$cens >= max_cens
}

health_table = function(h, max_div = 0.05)
# per model and mode: fit errors, sampler problems, run time
{
    if(!nrow(h))
        return(NULL)
    g = split(h, list(h$mode, h$model), drop = TRUE)
    st = do.call(rbind, lapply(g, health_stats))
    st$status = ifelse(st$errors > 0, "FAIL",
                       ifelse(st$divergent > max_div, "FLAG", "ok"))
    rownames(st) = NULL
    st
}

health_stats = function(h)
{
    data.frame(mode = h$mode[1], model = h$model[1], fits = nrow(h),
               errors = sum(h$error), rejected = sum(h$n_reject),
               divergent = mean(h$divergent, na.rm = TRUE),
               rhat_bad = mean(h$rhat_bad, na.rm = TRUE),
               ess_low = mean(h$ess_low, na.rm = TRUE),
               median_sec = median(h$seconds))
}

outlier_table = function(tab, z_max = 6)
# large misses in fits with no divergences; replay these by seed
{
    o = tab[abs(tab$z) > z_max & tab$divergent == 0,
            c("mode", "model", "seed", "label", "truth", "mean", "sd", "z")]
    rownames(o) = NULL
    o
}

has_error = function(r)
{
    !is.na(r$error)
}

error_table = function(res)
{
    e = Filter(has_error, res)
    if(!length(e))
        return(NULL)
    data.frame(mode = sapply(e, `[[`, "mode"), model = sapply(e, `[[`, "model"),
               seed = sapply(e, `[[`, "seed"), error = sapply(e, `[[`, "error"))
}
