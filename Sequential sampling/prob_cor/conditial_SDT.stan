
data {
  int<lower=0> N;

  vector[N] RT;
  vector[N] X;
  vector[N] XD;
  array[N] int a;


}

transformed data{
  int P = 2;

}

parameters {
  vector[P] gm;

}

transformed parameters{




  real  delta = gm[1];
  real  sigma_e = gm[2];

 
  vector[N] theta;

  for (n in 1:N) {
  
    real mu = XD[n] * delta * sqrt(RT[n]);
  
    theta[n] =  Phi( mu / exp(sigma_e));
  }
}


model {
  

  gm[1] ~ normal(0,2); //global mean of threshold 
  gm[2] ~ normal(0,1); //global mean of slope

  target += binomial_lpmf(a | 1, theta);   // likelihood for the outcomes



}
