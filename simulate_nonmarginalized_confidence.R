# Non-marginalized simulation for the posterior-over-evidence model.
#
# This script simulates the latent evidence directly, then computes
# trial-by-trial confidence estimates for two models:
# 1. Action-based posterior confidence: p(x_i > 0 | r_i, a_i)
# 2. Action-free posterior confidence: p(x_i > 0 | r_i)
#
# No plots, TSVs, or CSVs are produced.

library(tidyverse)

posterior_from_readout <- function(r_i, mu_i, sigma_e, sigma_m) {
  sigma_post <- sqrt((sigma_e^2 * sigma_m^2) / (sigma_e^2 + sigma_m^2))
  mu_post <- (sigma_e^2 * r_i + sigma_m^2 * mu_i) / (sigma_e^2 + sigma_m^2)
  list(mu_post = mu_post, sd_post = sigma_post)
}

confidence_no_action <- function(r_i, mu_i, sigma_e, sigma_m) {
  post <- posterior_from_readout(r_i = r_i, mu_i = mu_i, sigma_e = sigma_e, sigma_m = sigma_m)
  pnorm(post$mu_post / post$sd_post)
}

confidence_with_action <- function(r_i, a_i, mu_i, sigma_e, sigma_c, sigma_m) {
  post <- posterior_from_readout(r_i = r_i, mu_i = mu_i, sigma_e = sigma_e, sigma_m = sigma_m)
  mu_post <- post$mu_post
  sd_post <- post$sd_post

  if (a_i == 1L) {
    num <- integrate(
      f = function(x) dnorm(x, mean = mu_post, sd = sd_post) * pnorm(x / sigma_c),
      lower = 0,
      upper = Inf,
      rel.tol = 1e-8
    )$value
    den <- pnorm(mu_post / sqrt(sd_post^2 + sigma_c^2))
  } else {
    num <- integrate(
      f = function(x) dnorm(x, mean = mu_post, sd = sd_post) * pnorm(-x / sigma_c),
      lower = -Inf,
      upper = 0,
      rel.tol = 1e-8
    )$value
    den <- 1 - pnorm(mu_post / sqrt(sd_post^2 + sigma_c^2))
  }

  num / den
}

simulate_nonmarginalized_models <- function(
  n_trials = 2000,
  x_values = seq(0.05, 0.95, by = 0.1),
  sigma_e = 1,
  sigma_c = 0.7,
  sigma_m = 1,
  beta = 0,
  seed = NULL
) {
  if (!is.null(seed)) {
    set.seed(seed)
  }

  D_i <- sample(c(-1L, 1L), n_trials, replace = TRUE)
  X_i <- sample(x_values, n_trials, replace = TRUE)
  mu_i <- D_i * X_i - beta

  # Non-marginalized latent evidence simulation.
  x_i <- rnorm(n_trials, mean = mu_i, sd = sigma_e)
  c_i <- rnorm(n_trials, mean = 0, sd = sigma_c)
  a_i <- ifelse(x_i > c_i, 1L, -1L)
  r_i <- rnorm(n_trials, mean = x_i, sd = sigma_m)

  # Trial-by-trial confidence estimates.
  conf_with_action <- numeric(n_trials)
  conf_no_action <- numeric(n_trials)
  posterior_mean <- numeric(n_trials)
  posterior_sd <- numeric(n_trials)

  for (i in seq_len(n_trials)) {
    post <- posterior_from_readout(r_i = r_i[i], mu_i = mu_i[i], sigma_e = sigma_e, sigma_m = sigma_m)
    posterior_mean[i] <- post$mu_post
    posterior_sd[i] <- post$sd_post

    conf_no_action[i] <- confidence_no_action(
      r_i = r_i[i],
      mu_i = mu_i[i],
      sigma_e = sigma_e,
      sigma_m = sigma_m
    )

    conf_with_action[i] <- confidence_with_action(
      r_i = r_i[i],
      a_i = a_i[i],
      mu_i = mu_i[i],
      sigma_e = sigma_e,
      sigma_c = sigma_c,
      sigma_m = sigma_m
    )
  }

  ACC <- as.integer(a_i == D_i)

  data <- data.frame(
    trial = seq_len(n_trials),
    D_i = D_i,
    X_i = X_i,
    mu_i = mu_i,
    x_i = x_i,
    c_i = c_i,
    a_i = a_i,
    r_i = r_i,
    ACC = ACC,
    posterior_mean = posterior_mean,
    posterior_sd = posterior_sd,
    conf_with_action = conf_with_action,
    conf_no_action = conf_no_action,
    sigma_e = sigma_e,
    sigma_c = sigma_c,
    sigma_m = sigma_m,
    beta = beta
  )

  summary <- data.frame(
    model = c("with_action", "no_action"),
    mean_confidence = c(mean(conf_with_action), mean(conf_no_action)),
    sd_confidence = c(sd(conf_with_action), sd(conf_no_action))
  )

  differences <- data.frame(
    comparison = c("with_action - no_action"),
    mean_absolute_difference = c(mean(abs(conf_with_action - conf_no_action)))
  )

  list(
    data = data,
    summary = summary,
    differences = differences
  )
}


dd = simulate_nonmarginalized_models(
  n_trials = 20000,
  x_values = seq(0.05, 2, by = 0.1),
  sigma_e = 0.4,
  sigma_m = 0.5,
  sigma_c = 0.4,
  beta = 0
)$data

psycho = dd %>% mutate(XD= X_i*D_i) %>%  group_by(XD) %>% 
  mutate(a_i = ifelse(a_i == 1,1,0)) %>% 
  summarize(a_i = mean(a_i)) 


dd %>% mutate(XD= X_i*D_i) %>% 
  mutate(a_i = ifelse(a_i == 1,1,0)) %>% 
  filter(a_i == 1) %>%
  group_by(XD,a_i) %>% 
  summarize(conf_with_action  = mean(conf_with_action),
            conf_no_action  = mean(conf_no_action)) %>% 
  pivot_longer(cols = c(conf_no_action )) %>% 
  ggplot()+
  geom_point(aes(x = XD, y = value), col = "red")+
  geom_point(data = psycho, aes(x = XD, y = a_i))+
  scale_y_continuous(limits = c(0,1))+
  facet_wrap(~name)





dd = simulate_posterior_over_x(n_trials = 10000,
                          sigma_e = 0.5,
                          sigma_m = 10,
                          beta = 0,
                          sigma_c = 0.5)$data %>% mutate(XD= X_i*D_i) %>% 
  group_by(XD) %>% 
  mutate(a_i = ifelse(a_i == 1,1,0)) %>% 
  summarize(conf_posterior_x = mean(a_i)) %>% 
  pivot_longer(cols = c(conf_posterior_x)) %>% 
  ggplot(aes(x = XD, y = value))+
  geom_point()+
  facet_wrap(~name)

