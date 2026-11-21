# Run a set number of artemis parameter-recovery fuzz replicates
# Matt Espe
# November 2026

# Usage:
#   Rscript tests/fuzz/run_fuzz.R --iterations 500 --cores 10 --mode both \
#       --models all --out fuzz_results
#   Rscript tests/fuzz/run_fuzz.R --replay 123 --model lmer --mode calibration

suppressPackageStartupMessages(library(artemis))
library(parallel)

fuzz_defaults = list(iterations = "500", cores = as.character(max(1L, detectCores() - 4L)),
                     mode = "both", models = "all", out = "fuzz_results",
                     seed_start = "1", chains = "4", iter = "1000",
                     replay = NA, model = NA, centered = NA)

parse_args = function(args, defaults)
# "--key value" pairs; unknown keys are an error
{
    if(length(args) %% 2L)
        stop("Arguments must be --key value pairs")
    keys = sub("^--", "", args[c(TRUE, FALSE)])
    bad = setdiff(keys, names(defaults))
    if(length(bad))
        stop("Unknown argument(s): ", toString(bad))
    defaults[keys] = args[c(FALSE, TRUE)]
    defaults
}

script_dir = function(args = commandArgs(FALSE))
{
    dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE))))
}

expand_choice = function(x, all)
{
    if(x %in% c("all", "both")) all else strsplit(x, ",")[[1]]
}

parse_centered = function(x)
# NA: package default; "auto"; or TRUE/FALSE for every term
{
    if(is.na(x) || x == "auto")
        return(x)
    v = as.logical(x)
    if(is.na(v))
        stop("--centered must be auto, TRUE or FALSE")
    v
}

pending_tasks = function(seed, n, models, modes, out_dir)
# the next n replicates with no result file, starting at seed; the next
# scan restarts at the last seed used, since it may have tasks left
{
    tasks = NULL
    while(NROW(tasks) < n){
        g = expand.grid(model = models, mode = modes, stringsAsFactors = FALSE)
        g$seed = seed
        done = file.exists(result_path(out_dir, g$seed, g$model, g$mode))
        tasks = rbind(tasks, g[!done, ])
        seed = seed + 1L
    }
    tasks = tasks[seq_len(n), ]
    list(tasks = tasks, next_seed = tasks$seed[n])
}

run_task = function(i, tasks, out_dir, chains, iter, centered)
{
    tryCatch(save_replicate(tasks$seed[i], tasks$model[i], tasks$mode[i],
                            out_dir, chains = chains, iter = iter,
                            centered = centered),
             error = conditionMessage)
}

run_batches = function(opt, models, modes)
# runs new replicates in batches until opt$iterations have been fit
{
    cores = as.integer(opt$cores)
    n_total = as.integer(opt$iterations)
    if(is.na(n_total) || n_total < 1L)
        stop("--iterations must be a positive integer")
    seed = as.integer(opt$seed_start)
    n_done = 0L
    dir.create(opt$out, recursive = TRUE, showWarnings = FALSE)
    while(n_done < n_total){
        p = pending_tasks(seed, min(4L * cores, n_total - n_done), models,
                          modes, opt$out)
        seed = p$next_seed
        ok = mclapply(seq_len(nrow(p$tasks)), run_task, tasks = p$tasks,
                      out_dir = opt$out, chains = as.integer(opt$chains),
                      iter = as.integer(opt$iter),
                      centered = parse_centered(opt$centered), mc.cores = cores,
                      mc.preschedule = FALSE)
        n_done = n_done + length(ok)
        bad = !vapply(ok, isTRUE, logical(1))
        cat(format(Sys.time(), "%F %T"), " seeds <", seed, ": ", n_done,
            " fits, ", sum(bad), " failed in this batch\n", sep = "",
            file = file.path(opt$out, "progress.log"), append = TRUE)
    }
}

replay = function(opt)
# rerun one replicate and print truth against estimates
{
    if(!(opt$model %in% fuzz_models) || !(opt$mode %in% fuzz_modes))
        stop("--replay needs --model (", toString(fuzz_models), ") and --mode (",
             toString(fuzz_modes), ")")
    r = run_replicate(as.integer(opt$replay), opt$model, opt$mode,
                      chains = as.integer(opt$chains), iter = as.integer(opt$iter),
                      centered = parse_centered(opt$centered))
    cat(r$mode, r$model, r$formula, "\nn =", r$n, " censored =", r$cens, "\n")
    if(!is.na(r$error))
        cat("Error:", r$error, "\n")
    print(r$diag)
    print(r$params, digits = 3)
    invisible(r)
}

opt = parse_args(commandArgs(TRUE), fuzz_defaults)
for(f in c("fuzz_scenarios.R", "fuzz_sim.R", "fuzz_fit.R"))
    source(file.path(script_dir(), f))

if(!is.na(opt$replay)){
    replay(opt)
} else {
    run_batches(opt, expand_choice(opt$models, fuzz_models),
                expand_choice(opt$mode, fuzz_modes))
}
