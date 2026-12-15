// Detection + confidence with the EXACT confidence (2026-12-15, Jesper), laid out as Hierarchical.stan (with lapse):
// the same data, parameters (gm ordering: 1 beta, 2 sigma_e, 3 sigma_k, 4 sigma_m, 5 meta_bias, 6 lapse, 7 confprec,
// 8 sigmam_beta, 9 meta_bias_beta), priors, cutpoints and outputs. What differs is the confidence:
//   e = XD - threshold + N(0, sigma_e^2)            psychometric function: linear, constant noise
//   choice:     e + N(0, sigma_k^2) > 0, a lapse is a guess
//   readout:    r = e + N(0, sigma_m^2), sigma_m = exp(sigma_m + sigmam_beta interval)
//   confidence: P(r + meta on the chosen side | choice), meta = meta_bias + meta_bias_beta interval, computed exactly
//               as a bivariate normal ratio (Owen's T) instead of the Mills-ratio / logistic approximation, and weighted
//               by P(no lapse | choice): theta_conf = p_nolapse P(...) + (1 - p_nolapse) 0.5
// meta_bias therefore moves the readout's criterion (units of XD) instead of shifting the confidence on the logit scale
// in the ordered beta; its priors are the same numbers.

functions {

  // ordered beta function
  real ord_beta_reg_lpdf(real y, real mu, real phi, real cutzero, real cutone) {

    vector[2] thresh;
    thresh[1] = cutzero;
    thresh[2] = cutzero + exp(cutone);

  if(y==0) {
      return log1m_inv_logit(mu - thresh[1]);
    } else if(y==1) {
      return log_inv_logit(mu  - thresh[2]);
    } else {
      return log_diff_exp(log_inv_logit(mu - thresh[1]), log_inv_logit(mu - thresh[2])) +
                beta_lpdf(y|exp(log_inv_logit(mu) + log(phi)),exp(log1m_inv_logit(mu) + log(phi)));
    }
  }

  real induced_dirichlet_lpdf(real nocut, vector alpha, real phi, int cutnum, real cut1, real cut2) {
    int K = num_elements(alpha);
    vector[K-1] c = [cut1, cut1 + exp(cut2)]';
    vector[K - 1] sigma = inv_logit(phi - c);
    vector[K] p;
    matrix[K, K] J = rep_matrix(0, K, K);

    if(cutnum==1) {

    // Induced ordinal probabilities
    p[1] = 1 - sigma[1];
    for (k in 2:(K - 1))
      p[k] = sigma[k - 1] - sigma[k];
    p[K] = sigma[K - 1];

    // Baseline column of Jacobian
    for (k in 1:K) J[k, 1] = 1;

    // Diagonal entries of Jacobian
    for (k in 2:K) {
      real rho = sigma[k - 1] * (1 - sigma[k - 1]);
      J[k, k] = - rho;
      J[k - 1, k] = rho;
    }

      return   dirichlet_lpdf(p | alpha)
           + log_determinant(J) + cut2;
    } else {
      return(0);
    }
  }

  // standard bivariate normal CDF P(X <= h, Y <= k) with correlation rho, via Owen's T
  real std_binormal_lower(real h_in, real k_in, real rho) {
    // the formula divides by h and k: nudge exact zeros (e.g. 0% coherence trials at init = 0)
    real h = h_in == 0 ? 1e-10 : h_in;
    real k = k_in == 0 ? 1e-10 : k_in;
    real sq = sqrt(1 - square(rho));
    real a_h = (k - rho * h) / (h * sq);
    real a_k = (h - rho * k) / (k * sq);
    real delta = (h * k > 0) ? 0 : 0.5;
    return 0.5 * (Phi(h) + Phi(k)) - owens_t(h, a_h) - owens_t(k, a_k) - delta;
  }

  // P(readout on the chosen side, shifted by meta | choice), without lapses; m = mean of e - criterion
  real confidence_chosen(int chosen, real m, real s_choice, real s_sens, real s_m, real meta) {
    real Z = m / s_choice;
    real sd_r = sqrt(square(s_sens) + square(s_m));
    real rho = square(s_sens) / (s_choice * sd_r);
    if (chosen == 1) {
      return std_binormal_lower(Z, (m + meta) / sd_r, rho) / Phi(Z);
    } else {
      return std_binormal_lower(-Z, -(m - meta) / sd_r, rho) / Phi(-Z);
    }
  }

}


data {

  int<lower=0> N;
  int<lower=0> S;
  array[N] int S_id;
  vector[N] interval;
  vector[N] C;
  vector[N] X;
  vector[N] XD;
  vector[N] ACC;
  array[N] int a;

}

transformed data{
  int P = 9;
}

parameters {
  vector[P] gm;
  vector<lower=0>[P] tau_u;
  cholesky_factor_corr[P] L_u;    // Between participant cholesky decomposition
  matrix[P, S] z_expo;    // Participant deviation from the group means

  vector[S] c0;
  vector[S] c11;
}

transformed parameters{

  matrix[S, P] indi_dif = (diag_pre_multiply(tau_u, L_u) * z_expo)';

  matrix[S, P] param;

  for(p in 1:P){
    param[,p]= gm[p] + indi_dif[,p];
  }

  vector[S]  beta = (param[,1]);
  vector[S]  sigma_e = (param[,2]);  // log sensory noise
  vector[S]  sigma_k = param[,3];  // log decision noise
  vector[S]  sigma_m = (param[,4]);  // log readout (meta) noise
  vector[S]  meta_bias = param[,5];  // metacognitive bias (shift of the readout's criterion)
  vector[S]  lapse = param[,6];  // lapse rate (logit scale); asymptotes are inv_logit(lapse)/2 and 1 - inv_logit(lapse)/2
  vector[S]  confprec = param[,7];  // confidence precision
  vector[S]  sigmam_beta = param[,8];  // effect of PDW on log sigma_m
  vector[S]  meta_bias_beta = param[,9];  // effect of PDW on meta bias

  vector[S] sigma1 = sqrt(exp(sigma_e)^2 + exp(sigma_k)^2);  // SD of the choice variable

  vector<lower=0, upper=1>[N] theta;
  vector<lower=0, upper=1>[N] theta_conf;

  for (n in 1:N) {
    int s = S_id[n];
    real s_m = exp(sigma_m[s] + sigmam_beta[s] * interval[n]);
    real meta = meta_bias[s] + meta_bias_beta[s] * interval[n];
    real lapse_p = inv_logit(lapse[s]);

    real mu = (XD[n] - (inv_logit(beta[s])-0.5)*2);

    real p_yes = Phi(mu / sigma1[s]);
    real p_chosen = a[n] == 1 ? p_yes : 1 - p_yes;
    real p_nolapse = (1 - lapse_p) * p_chosen / ((1 - lapse_p) * p_chosen + lapse_p / 2);

    theta[n] = lapse_p / 2 + (1 - lapse_p) * p_yes;

    if (p_nolapse == 0) {
      theta_conf[n] = 0.5;             // a sure lapse is a guess (the ratio is 0/0 there)
    } else {
      theta_conf[n] = p_nolapse * confidence_chosen(a[n], mu, sigma1[s], exp(sigma_e[s]), s_m, meta) + (1 - p_nolapse) * 0.5;
    }

    if(theta_conf[n] > 0.999){
      theta_conf[n] = 0.999;
    }else if(theta_conf[n] < 0.001){
      theta_conf[n] = 0.001;
    }

  }
}


model {

  gm[1] ~ normal(0,0.5); //global mean of threshold
  gm[2] ~ normal(-2,2); //global mean of sigma_e
  gm[3] ~ normal(-2,2); //global mean of sigma_k
  gm[4] ~ normal(-2,2); //global mean of sigma_m
  gm[5] ~ normal(0,0.5); //global mean of meta bias

  gm[6] ~ normal(-4,2); //global mean of lapse rate
  gm[7] ~ normal(2,2); //global mean confidence precision
  gm[8] ~ normal(0,0.5); //global mean of difference in sigma_m from PDW
  gm[9] ~ normal(0,0.5); //global mean of difference in meta_bias from PDW

  to_vector(z_expo) ~ std_normal();

  // same as above (indicies) but between subject variances

  tau_u[1:7] ~ normal(1 , 1);
  tau_u[8] ~ normal(0 , 0.5);
  tau_u[9] ~ normal(0 , 0.5);

  // cholesky decomposition of correlation matrix
  L_u ~ lkj_corr_cholesky(2);

  target += bernoulli_lpmf(a | theta);   // likelihood for the first order choices

  // likelihood for the second order confidence judgements (the meta bias is inside theta_conf)
  for (n in 1:N) {
    target += ord_beta_reg_lpdf(C[n] | logit(theta_conf[n]), exp(confprec[S_id[n]]), c0[S_id[n]], c11[S_id[n]]);
  }

  // cutpoints for the ordered beta-likelihood
  for(s in 1:S){
    c0[s] ~ induced_dirichlet([1,10,1]', 0, 1, c0[s], c11[s]);
    c11[s] ~ induced_dirichlet([1,10,1]', 0, 2, c0[s], c11[s]);
  }

}


generated quantities {

  vector[S] c1 = c0 + exp(c11);
  matrix[P,P] correlation_matrix = L_u * L_u';

  vector[N] log_lik_bin;
  vector[N] log_lik_conf;
  vector[N] log_lik;

  for(n in 1:N){

    log_lik_bin[n] = binomial_lpmf(a[n] | 1, theta[n]);

    log_lik_conf[n] = ord_beta_reg_lpdf(C[n] | logit(theta_conf[n]), exp(confprec[S_id[n]]), c0[S_id[n]], c11[S_id[n]]);
    log_lik[n] = log_lik_bin[n] + log_lik_conf[n];
  }

}
