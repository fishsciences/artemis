  rand_sigma ~ exponential(rand_sd);
  {
    int pos_raw = 1;
    int pos_b = 1;
    for (g in 1:N_grp) {
      int n = grp_size[g];
      // a zero-sum vector of n effects has n - 1 dimensions, so the
      // n-term normal density gets one log(sigma) back; matches the
      // non-centered form only because sum_to_zero_constrain is
      // isometric (CmdStan >= 2.37)
      if (centered[g])
        target += normal_lpdf(segment(rand_betas, pos_b, n) | 0, rand_sigma[g])
                  + log(rand_sigma[g]);
      else
        target += std_normal_lpdf(segment(rand_betas_raw, pos_raw, n - 1));
      pos_raw += n - 1;
      pos_b += n;
    }
  }
