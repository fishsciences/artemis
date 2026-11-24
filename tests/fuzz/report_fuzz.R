# Summarize artemis fuzz results; exits with status 1 if any check fails
# Matt Espe
# November 2026

# Usage: Rscript tests/fuzz/report_fuzz.R --out fuzz_results

parse_out = function(args, default = "fuzz_results")
{
    i = match("--out", args)
    if(is.na(i)) default else args[i + 1L]
}

script_dir = function(args = commandArgs(FALSE))
{
    dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE))))
}

plot_ranks = function(tab, path, n_rank = 99L)
# rank histograms for calibration mode; flat is correct
{
    tab = one_per_fit(tab[tab$mode == "calibration", ])
    pdf(path, width = 10, height = 7)
    on.exit(dev.off())
    for(m in unique(tab$model)){
        t = tab[tab$model == m, ]
        cls = unique(t$class)
        par(mfrow = n2mfrow(length(cls)))
        for(cl in cls){
            r = t$rank[t$class == cl]
            hist(r, breaks = seq(-0.5, n_rank + 0.5, length.out = 11L),
                 main = paste(m, cl), xlab = "rank of truth", col = "grey80")
            abline(h = length(r) / 10, lty = 2)
        }
    }
}

print_section = function(title, x)
{
    cat("\n##", title, "\n")
    if(is.null(x) || !nrow(x)) cat("none\n") else print(x, digits = 3, row.names = FALSE)
}

out = parse_out(commandArgs(TRUE))
source(file.path(script_dir(), "fuzz_check.R"))
res = read_results(out)
if(!length(res))
    stop("No results in ", out)

tab = param_table(res)
h = do.call(rbind, lapply(res, replicate_health))
heavy = heavy_censored(h)
health = health_table(h[!heavy, ])
health_cens = health_table(h[heavy, ], max_div = Inf)
recovery = recovery_table(tab)
print_section("Fit health", health)
print_section("Fit health, >= 95% of Cq censored (divergences not flagged)",
              health_cens)
print_section("Parameter recovery", recovery)
print_section("Fit errors", error_table(res))
outliers = outlier_table(tab)
print_section("Outliers (|z| > 6, no divergences)", outliers)
plot_ranks(tab, file.path(out, "ranks.pdf"))

status = c(health$status, health_cens$status, recovery$status)
fail = any(status == "FAIL")
cat("\nOverall:", if(fail) "FAIL" else if(any(status == "FLAG") || nrow(outliers))
    "pass with flags or outliers; review above" else "pass", "\n")
untested = sum(recovery$mode == "calibration" & is.na(recovery$rank_p))
if(untested)
    cat(untested, "calibration groups have too few fits for the rank test\n")
quit(status = as.integer(fail))
