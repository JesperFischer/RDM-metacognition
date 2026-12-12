functions {

real lambda(real z){
    return exp(std_normal_lpdf(z) - std_normal_lcdf(z));
}

  // ordered beta function
  real ord_beta_reg_lpdf(real y, real mu, real phi, real cutzero, real cutone) {

    vector[2] thresh;
    thresh[1] = cutzero;
    thresh[2] = cutone;

  if(y==0) {
      return log1m_inv_logit(mu - thresh[1]);
    } else if(y==1) {
      return log_inv_logit(mu  - thresh[2]);
    } else {
      return log_diff_exp(log_inv_logit(mu - thresh[1]), log_inv_logit(mu - thresh[2])) +
                beta_lpdf(y|exp(log_inv_logit(mu) + log(phi)),exp(log1m_inv_logit(mu) + log(phi)));
    }
  }

  real induced_dirichlet_lpdf(vector c, vector alpha, real phi) {
    int K = num_elements(c) + 1;
    vector[K - 1] sigma = inv_logit(phi - c);
    vector[K] p;
    matrix[K, K] J = rep_matrix(0, K, K);
    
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
           + log_determinant(J);
  }

}


data {

  int<lower=1> N; //n Trials
  int<lower=1> S; //n participants
  array[N] int S_id; //n participants
  
  array[N] int a;
  vector[N] X;
  vector[N] C;
  
  
  vector[N] interval;
  
  
  
}


transformed data{
  int P = 11;

}

parameters {

  // Group means 
  vector[P] gm;
  // Between participant scales
  vector<lower = 0>[P]  tau_u;
  // Between participant cholesky decomposition
  cholesky_factor_corr[P] L_u;
  // Participant deviation 
  matrix[P, S] z_expo;  
  
}

transformed parameters{
  
  
  matrix[S, P] indi_dif = (diag_pre_multiply(tau_u, L_u) * z_expo)';

  matrix[S, P] param;

  for(p in 1:P){
    param[,p]= gm[p] + indi_dif[,p];
  }

  vector[S]  threshold_p = (param[,1]);
  vector[S]  sigmae_p = exp(param[,2]);
  vector[S]  sigmak_p = exp(param[,3]);  // confidence precision
  vector[S]  sigmam_p_log = param[,4];  // meta uncertainty on correct trials
  vector[S]  metab_p = param[,5];  // meta uncertainty on incorrect trials
  vector[S]  lapse_p = inv_logit(param[,6]);  // meta uncertainty on incorrect trials
  
  vector[S]  confprec_p = exp(param[,7]);  // meta uncertainty on incorrect trials
  vector[S]  sigmam_beta = param[,8];  // meta uncertainty on incorrect trials
  vector[S]  meta_bias_beta = param[,9];  // meta uncertainty on incorrect trials

  vector[S]  c0 = param[,10];  // meta uncertainty on incorrect trials
  vector[S]  c11 = param[,11];  // meta uncertainty on incorrect trials

  
  vector[N] sigmam;
  vector[N] metab;
  
  vector[N] theta;
  vector[N] theta_conf;
  
  
  for(n in 1:N){
     
    sigmam[n] = exp(sigmam_p_log[S_id[n]] + sigmam_beta[S_id[n]] + interval[n]);
    metab[n] = metab_p[S_id[n]] + meta_bias_beta[S_id[n]] + interval[n];
    
    real mu = X[n] - threshold_p[S_id[n]];
    real sds = sqrt(sigmae_p[S_id[n]]^2 + sigmak_p[S_id[n]]^2);
    real Z = mu / sds;
    real choice_prob = Phi(Z);
    theta[n] = lapse_p[S_id[n]]/2 + (1 - lapse_p[S_id[n]]) * choice_prob;
    
    real rho = sigmae_p[S_id[n]]^2 / sds;

     if(a[n] == 1){

      real mu_meta = X[n] - (threshold_p[S_id[n]]-metab[n]);
      real p_nonlapse = (((1-lapse_p[S_id[n]])*choice_prob)/(((1-lapse_p[S_id[n]])*choice_prob) + lapse_p[S_id[n]]/2));
      
      theta_conf[n] = p_nonlapse * Phi((mu_meta + rho * lambda(Z)) / sqrt(sigmam[n]^2 + sigmak_p[S_id[n]]^2 + sigmae_p[S_id[n]]^2 * (1 - rho * (Z * lambda(Z) - lambda(Z)^2)))) + ((1 - p_nonlapse) / 2);
    
    }else if(a[n] == 0){
 
      real mu_meta = X[n] - (threshold_p[S_id[n]]+metab[n]);
  
      real p_nonlapse = (((1-lapse_p[S_id[n]])*(1-choice_prob))/(((1-lapse_p[S_id[n]])*(1-choice_prob)) + lapse_p[S_id[n]]/2));
      
      theta_conf[n] = p_nonlapse * (1-Phi((mu_meta - rho * lambda(-Z)) / sqrt(sigmam[n]^2 + sigmak_p[S_id[n]]^2 + sigmae_p[S_id[n]]^2 * (1 + rho * (Z * lambda(-Z) - lambda(-Z)^2)))))+ ((1 - p_nonlapse) / 2);
    
    }
    
    // if(theta_conf[n] > 0.999){
    //   theta_conf[n] = 0.999;
    // }else if(theta_conf[n] < 0.001){
    //   theta_conf[n] = 0.001;
    // }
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
  
  gm[10] ~ normal(-3,2); //global mean of difference in meta_bias from PDW
  gm[11] ~ normal(0,1); //global mean of difference in meta_bias from PDW
  
  to_vector(z_expo) ~ std_normal();

  // same as above (indicies) but between subject variances

  tau_u[1:11] ~ normal(1 , 1);

  // cholesky decomposition of correlation matrix
  L_u ~ lkj_corr_cholesky(2);





  a ~ bernoulli(theta);
  
  for (n in 1:N) {
      target += ord_beta_reg_lpdf(C[n] | logit(theta_conf[n]), confprec_p[S_id[n]],  c0[S_id[n]], c0[S_id[n]] + exp(c11[S_id[n]]));   // likelihood for confidence on correct trials
  }


}


generated quantities{

  matrix[P,P] correlation_matrix = L_u * L_u';
  
  vector[N] log_lik;
  vector[N] log_lik_bin;
  vector[N] log_lik_conf;




  for (n in 1:N) {
    log_lik_bin[n] =  bernoulli_lpmf(a[n] | theta[n]);
    log_lik_conf[n] = ord_beta_reg_lpdf(C[n] | logit(theta_conf[n]), confprec_p[S_id[n]], c0[S_id[n]], c0[S_id[n]] + exp(c11[S_id[n]]));   // likelihood for confidence on correct trials
    log_lik[n] = log_lik_bin[n] + log_lik_conf[n];
  }
  
}
