  {
    real nz_a = has_nz_inter ? nz_alpha[1] : 0.0;
    target += bernoulli_logit_glm_lpmf(1 | X_nz, nz_a, nz_beta) +
      normal_lpdf(y_obs | mu_all[1:N_obs], sigma_ln_eDNA);
    // censored rows: a per-row mixture of a structural zero and a
    // detection below the limit; vectorized lpmf/lcdf would sum the rows
    // first and mix the whole set at once
    if (N_cens) {
      vector[N_cens] eta_z = (K_z ? X_z * nz_beta : rep_vector(0.0, N_cens)) + nz_a;
      for (n in 1:N_cens)
        target += log_sum_exp(log1m_inv_logit(eta_z[n]),
                              log_inv_logit(eta_z[n]) +
                              normal_lcdf(L[n] | mu_all[N_obs + n], sigma_ln_eDNA));
    }
  }
