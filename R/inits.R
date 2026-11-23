# Starting values for the count models. CmdStan's default inits are U(-2, 2) on every parameter. Times a
# predictor in the hundreds, that puts the starting log mean in the
# hundreds, exp() overflows, and the chain never recovers. These inits
# start near the data instead. They are deterministic per chain, so a
# fit is still reproducible from `seed` alone.

count_init = function(md, model_type)
# NULL (CmdStan's default) for the Cq models
{
    if(!model_type %in% c("count", "countr"))
        return(NULL)
    function(chain_id = 1) count_init_chain(md, chain_id)
}

count_init_chain = function(md, chain_id)
{
    n_int = as.integer(md$has_inter)
    ans = list(intercept = as.array(rep(log(mean(md$y) + 0.5), n_int) +
                                    0.5 * spread(n_int, chain_id)),
               betas = as.array(0.5 * spread(md$K, chain_id) / col_scale(md$X)))
    if(is.null(md$N_grp))
        return(ans)
    c(ans, rand_init(md, chain_id))
}

rand_init = function(md, chain_id)
# each term starts out moving the log mean by about 1 or less
{
    s = as.vector(tapply(col_scale(md$X_r), md$group, max))
    n_raw = md$grp_size - 1L
    raw_scale = rep(ifelse(md$centered == 1L, 1 / s, 1), n_raw)
    list(rand_sigma = as.array((0.3 + 0.2 * spread(md$N_grp, chain_id)) / s),
         rand_betas_raw = as.array(spread(sum(n_raw), chain_id) * raw_scale))
}

col_scale = function(x)
# largest absolute value per column, at least 1
{
    pmax(1, apply(abs(x), 2, max))
}

spread = function(n, chain_id)
# fixed values in (-1, 1) that differ by chain and position
{
    ((chain_id * 0.6180339887 + seq_len(n) * 0.4142135624) %% 1) * 2 - 1
}
