// Hierarchical linear regression with correlated subject-level coefficients and a
// subject-level residual SD (used for log response times).
//
//   y_n ~ Normal(X_n * b_s, sigma_s)
//   b_s ~ MVN(mu, diag(tau) * Omega * diag(tau))
//   log(sigma_s) ~ Normal(mu_log_sigma, tau_log_sigma)

data {
  int<lower=1> N;
  int<lower=1> S;
  int<lower=1> K;
  array[N] int<lower=1, upper=S> subj;
  matrix[N, K] X;
  vector[N] y;

  vector[K] prior_mu_mean;
  vector<lower=0>[K] prior_mu_sd;
  vector<lower=0>[K] prior_tau_sd;
}

parameters {
  vector[K] mu;
  vector<lower=0>[K] tau;
  cholesky_factor_corr[K] L;
  matrix[K, S] z;

  real mu_log_sigma;
  real<lower=0> tau_log_sigma;
  vector[S] z_sigma;
}

transformed parameters {
  matrix[S, K] b = rep_matrix(mu', S) + (diag_pre_multiply(tau, L) * z)';
  vector[S] sigma = exp(mu_log_sigma + tau_log_sigma * z_sigma);
}

model {
  mu ~ normal(prior_mu_mean, prior_mu_sd);
  tau ~ normal(0, prior_tau_sd);
  L ~ lkj_corr_cholesky(2);
  to_vector(z) ~ std_normal();

  mu_log_sigma ~ normal(-1, 1);
  tau_log_sigma ~ normal(0, 0.5);
  z_sigma ~ std_normal();

  y ~ normal(rows_dot_product(X, b[subj]), sigma[subj]);
}

generated quantities {
  matrix[K, K] Omega = multiply_lower_tri_self_transpose(L);
}
