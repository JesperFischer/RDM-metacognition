// Hierarchical ordered beta regression (Kubinec, 2023) with correlated subject-level
// coefficients, for ratings on [0, 1] including exact 0s and 1s (confidence, visibility).
// The likelihood and the induced-Dirichlet prior on the cutpoints are the same as in the
// confirmatory model (Hierarchical_nolapse_clamped_standard.stan).
//
//   y_n ~ OrdBeta(eta_n = X_n * b_s, phi_g, c0_g, c1_g)      (eta on the logit scale)
//   b_s ~ MVN(mu, diag(tau) * Omega * diag(tau))
//   log(phi_g) ~ Normal(mu_log_phi, tau_log_phi)
//
// Precision (phi) and cutpoints are estimated per group g (grp), e.g. per subject, or per
// subject x rating scale when ratings from different scales are modelled jointly.

functions {

  real ord_beta_reg_lpdf(real y, real mu, real phi, real cutzero, real cutone) {

    vector[2] thresh;
    thresh[1] = cutzero;
    thresh[2] = cutzero + exp(cutone);

    if (y == 0) {
      return log1m_inv_logit(mu - thresh[1]);
    } else if (y == 1) {
      return log_inv_logit(mu - thresh[2]);
    } else {
      return log_diff_exp(log_inv_logit(mu - thresh[1]), log_inv_logit(mu - thresh[2])) +
             beta_lpdf(y | exp(log_inv_logit(mu) + log(phi)), exp(log1m_inv_logit(mu) + log(phi)));
    }
  }

  real induced_dirichlet_lpdf(real nocut, vector alpha, real phi, int cutnum, real cut1, real cut2) {
    int K = num_elements(alpha);
    vector[K - 1] c = [cut1, cut1 + exp(cut2)]';
    vector[K - 1] sigma = inv_logit(phi - c);
    vector[K] p;
    matrix[K, K] J = rep_matrix(0, K, K);

    if (cutnum == 1) {
      p[1] = 1 - sigma[1];
      for (k in 2:(K - 1))
        p[k] = sigma[k - 1] - sigma[k];
      p[K] = sigma[K - 1];

      for (k in 1:K) J[k, 1] = 1;
      for (k in 2:K) {
        real rho = sigma[k - 1] * (1 - sigma[k - 1]);
        J[k, k] = - rho;
        J[k - 1, k] = rho;
      }
      return dirichlet_lpdf(p | alpha) + log_determinant(J) + cut2;
    } else {
      return 0;
    }
  }
}

data {
  int<lower=1> N;
  int<lower=1> S;
  int<lower=1> K;
  array[N] int<lower=1, upper=S> subj;
  int<lower=1> G;
  array[N] int<lower=1, upper=G> grp;
  matrix[N, K] X;
  vector<lower=0, upper=1>[N] y;

  vector[K] prior_mu_mean;
  vector<lower=0>[K] prior_mu_sd;
  vector<lower=0>[K] prior_tau_sd;
}

parameters {
  vector[K] mu;
  vector<lower=0>[K] tau;
  cholesky_factor_corr[K] L;
  matrix[K, S] z;

  real mu_log_phi;
  real<lower=0> tau_log_phi;
  vector[G] z_phi;

  vector[G] c0;
  vector[G] c11;
}

transformed parameters {
  matrix[S, K] b = rep_matrix(mu', S) + (diag_pre_multiply(tau, L) * z)';
  vector[G] phi = exp(mu_log_phi + tau_log_phi * z_phi);
}

model {
  vector[N] eta = rows_dot_product(X, b[subj]);

  mu ~ normal(prior_mu_mean, prior_mu_sd);
  tau ~ normal(0, prior_tau_sd);
  L ~ lkj_corr_cholesky(2);
  to_vector(z) ~ std_normal();

  mu_log_phi ~ normal(2, 1.5);
  tau_log_phi ~ normal(0, 1);
  z_phi ~ std_normal();

  for (n in 1:N) {
    target += ord_beta_reg_lpdf(y[n] | eta[n], phi[grp[n]], c0[grp[n]], c11[grp[n]]);
  }

  for (g in 1:G) {
    c0[g] ~ induced_dirichlet([1, 10, 1]', 0, 1, c0[g], c11[g]);
    c11[g] ~ induced_dirichlet([1, 10, 1]', 0, 2, c0[g], c11[g]);
  }
}

generated quantities {
  matrix[K, K] Omega = multiply_lower_tri_self_transpose(L);
  vector[G] c1 = c0 + exp(c11);
}
