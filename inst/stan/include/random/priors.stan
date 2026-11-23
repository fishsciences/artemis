  rand_sigma ~ exponential(rand_sd);
  {
    int pos = 1;
    for (g in 1:N_grp) {
      int n = grp_size[g];
      // centered: raw ~ normal(0, sigma) gives the effects normal(0, sigma)
      // on the zero-sum subspace because sum_to_zero_constrain is isometric
      // (CmdStan >= 2.37); non-centered: raw ~ std_normal, scaled in tparams
      target += normal_lpdf(segment(rand_betas_raw, pos, n - 1)
                            | 0, centered[g] ? rand_sigma[g] : 1.0);
      pos += n - 1;
    }
  }
