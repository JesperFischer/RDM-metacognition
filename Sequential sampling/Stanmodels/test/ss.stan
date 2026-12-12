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
  vector[P] param;
  
}

transformed parameters{
  

  real  threshold_p = (param[1]);
  real  sigmae_p = exp(param[2]);
  real  sigmak_p = exp(param[3]);  // confidence precision
  real  sigmam_p_log = param[4];  // meta uncertainty on correct trials
  real  metab_p = param[5];  // meta uncertainty on incorrect trials
  real  lapse_p = inv_logit(param[6]);  // meta uncertainty on incorrect trials
  
  real  confprec_p = exp(param[7]);  // meta uncertainty on incorrect trials
  real  sigmam_beta = param[8];  // meta uncertainty on incorrect trials
  real  meta_bias_beta = param[9];  // meta uncertainty on incorrect trials

  real  c0 = param[10];  // meta uncertainty on incorrect trials
  real  c11 = param[11];  // meta uncertainty on incorrect trials

  
  vector[N] sigmam;
  vector[N] metab;
  
  vector[N] theta;
  vector[N] theta_conf;
  
  
  for(n in 1:N){
     
    sigmam[n] = exp(sigmam_p_log + sigmam_beta + interval[n]);
    metab[n] = metab_p + meta_bias_beta + interval[n];
    
    real mu = X[n] - threshold_p;
    real sds = sqrt(sigmae_p^2 + sigmak_p^2);
    real Z = mu / sds;
    real choice_prob = Phi(Z);
    theta[n] = lapse_p/2 + (1 - lapse_p) * choice_prob;
    
    real rho = sigmae_p^2 / sds;

     if(a[n] == 1){

      real mu_meta = X[n] - (threshold_p-metab[n]);
      real p_nonlapse = (((1-lapse_p)*choice_prob)/(((1-lapse_p)*choice_prob) + lapse_p/2));
      
      theta_conf[n] = p_nonlapse * Phi((mu_meta + rho * lambda(Z)) / sqrt(sigmam[n]^2 + sigmak_p^2 + sigmae_p^2 * (1 - rho * (Z * lambda(Z) - lambda(Z)^2)))) + ((1 - p_nonlapse) / 2);
    
    }else if(a[n] == 0){
 
      real mu_meta = X[n] - (threshold_p+metab[n]);
  
      real p_nonlapse = (((1-lapse_p)*(1-choice_prob))/(((1-lapse_p)*(1-choice_prob)) + lapse_p/2));
      
      theta_conf[n] = p_nonlapse * (1-Phi((mu_meta - rho * lambda(-Z)) / sqrt(sigmam[n]^2 + sigmak_p^2 + sigmae_p^2 * (1 + rho * (Z * lambda(-Z) - lambda(-Z)^2)))))+ ((1 - p_nonlapse) / 2);
    
    }
    
    // if(theta_conf[n] > 0.999){
    //   theta_conf[n] = 0.999;
    // }else if(theta_conf[n] < 0.001){
    //   theta_conf[n] = 0.001;
    // }
}

    
}



model {


  param[1] ~ normal(0,0.5); //global mean of threshold 
  param[2] ~ normal(-2,2); //global mean of siparama_e
  param[3] ~ normal(-2,2); //global mean of siparama_k
  param[4] ~ normal(-2,2); //global mean of siparama_m
  param[5] ~ normal(0,0.5); //global mean of meta bias
  param[6] ~ normal(-4,2); //global mean of lapse rate
  
  param[7] ~ normal(2,2); //global mean confidence precision
  param[8] ~ normal(0,0.5); //global mean of difference in siparama_m from PDW
  param[9] ~ normal(0,0.5); //global mean of difference in meta_bias from PDW
  
  param[10] ~ normal(-3,2); //global mean of difference in meta_bias from PDW
  param[11] ~ normal(1,1); //global mean of difference in meta_bias from PDW
  




  a ~ bernoulli(theta);
  
  for (n in 1:N) {
      target += ord_beta_reg_lpdf(C[n] | logit(theta_conf[n]), confprec_p,  c0, c0 + exp(c11));   // likelihood for confidence on correct trials
  }


}


generated quantities{

  // matrix[P,P] correlation_matrix = L_u * L_u';
  
  vector[N] log_lik;
  vector[N] log_lik_bin;
  vector[N] log_lik_conf;




  for (n in 1:N) {
    log_lik_bin[n] =  bernoulli_lpmf(a[n] | theta[n]);
    log_lik_conf[n] = ord_beta_reg_lpdf(C[n] | logit(theta_conf[n]), confprec_p, c0, c0 + exp(c11));   // likelihood for confidence on correct trials
    log_lik[n] = log_lik_bin[n] + log_lik_conf[n];
  }
  
}
