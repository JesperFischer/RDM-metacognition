
data {
  int<lower=1> N; // N total trials
  int<lower=1> S; // S total Subjects
  int<lower=1> K; // K total regressors (beta-estimates)
  array[N] int<lower=1, upper=S> subj;  // subject identifer
  matrix[N, K] X; //design matrix
  array[N] int<lower=0, upper=1> y; // binary outcome

  vector[K] prior_mu_mean; // group mean prior
  vector<lower=0>[K] prior_mu_sd; // group mean uncertainty prior
  vector<lower=0>[K] prior_tau_sd; // between subject variance
}

parameters {
  vector[K] mu;
  vector<lower=0>[K] tau;
  cholesky_factor_corr[K] L;
  matrix[K, S] z;
}

transformed parameters {
  matrix[S, K] b = rep_matrix(mu', S) + (diag_pre_multiply(tau, L) * z)';
}

model {
  mu ~ normal(prior_mu_mean, prior_mu_sd);
  tau ~ normal(0, prior_tau_sd);
  L ~ lkj_corr_cholesky(2);
  to_vector(z) ~ std_normal();

  y ~ bernoulli_logit(rows_dot_product(X, b[subj]));
}

generated quantities {
  matrix[K, K] Omega = multiply_lower_tri_self_transpose(L);
}
