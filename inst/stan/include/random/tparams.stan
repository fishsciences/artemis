  // centered terms use the zero-sum vector as the effects directly;
  // non-centered terms scale it by the term's sd
  vector[K_r] rand_betas = zero_sum_components(rand_betas_raw, grp_size);
  for (k in 1:K_r)
    if (!centered[group[k]])
      rand_betas[k] *= rand_sigma[group[k]];
