// Probit psychometric function
//
// P(y = 1 | x) = Phi(alpha + beta * x)
//
// Parameters:
//   alpha  - intercept / response bias
//   beta   - slope (sensitivity; constrained positive)
//
// Fit per RT quartile with optimize() to recover beta.

data {
  int<lower=0> N;
  vector[N] x;                        // signed coherence
  array[N] int<lower=0, upper=1> y;   // binary response (1 = rightward)
}

parameters {
  real<lower=0> beta;
}

model {
  beta  ~ normal(0, 5);
  y ~ bernoulli(Phi(x / beta));
}
