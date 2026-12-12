# Simulate from the posterior-over-latent-evidence model.
#
# The latent evidence is marginalized in the data-generation step.
# For each trial we generate:
# - a latent mean evidence value mu_i = D_i * X_i - beta
# - an action a_i from the marginalized choice model
# - a metacognitive readout r_i from the marginalized readout model
#
# Confidence is then computed from the posterior over latent evidence,
# p(x_i | r_i, a_i), using the exact numerical expression from the note.
# The script returns a trial-level data frame and prints summary statistics.

set.seed(20260706)

posterior_params <- function(r_i, mu_i, sigma_e, sigma_m) {
  sigma_post <- sqrt((sigma_e^2 * sigma_m^2) / (sigma_e^2 + sigma_m^2))
  mu_post <- (sigma_e^2 * r_i + sigma_m^2 * mu_i) / (sigma_e^2 + sigma_m^2)
  list(mu_post = mu_post, sd_post = sigma_post)
}

posterior_confidence_exact <- function(r_i, a_i, mu_i, sigma_e, sigma_c, sigma_m) {
  params <- posterior_params(r_i = r_i, mu_i = mu_i, sigma_e = sigma_e, sigma_m = sigma_m)
  mu_post <- params$mu_post
  sd_post <- params$sd_post

  if (a_i == 1L) {
    numerator <- integrate(
      f = function(x) dnorm(x, mean = mu_post, sd = sd_post) * pnorm(x / sigma_c),
      lower = 0,
      upper = Inf,
      rel.tol = 1e-8
    )$value
    denominator <- pnorm(mu_post / sqrt(sd_post^2 + sigma_c^2))
  } else {
    numerator <- integrate(
      f = function(x) dnorm(x, mean = mu_post, sd = sd_post) * pnorm(-x / sigma_c),
      lower = -Inf,
      upper = 0,
      rel.tol = 1e-8
    )$value
    denominator <- 1 - pnorm(mu_post / sqrt(sd_post^2 + sigma_c^2))
  }

  numerator / denominator
}

simulate_posterior_over_x <- function(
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

  sigma_choice <- sqrt(sigma_e^2 + sigma_c^2)
  sigma_readout <- sqrt(sigma_e^2 + sigma_m^2)

  # Marginalized action model.
  p_action <- pnorm(mu_i / sigma_choice)
  a_i <- ifelse(runif(n_trials) < p_action, 1L, -1L)

  # Marginalized metacognitive readout model.
  r_i <- rnorm(n_trials, mean = mu_i, sd = sigma_readout)

  # Posterior confidence from the latent-evidence model.
  conf_posterior_x <- numeric(n_trials)
  posterior_mean <- numeric(n_trials)
  posterior_sd <- numeric(n_trials)

  for (i in seq_len(n_trials)) {
    post <- posterior_params(r_i = r_i[i], mu_i = mu_i[i], sigma_e = sigma_e, sigma_m = sigma_m)
    posterior_mean[i] <- post$mu_post
    posterior_sd[i] <- post$sd_post
    conf_posterior_x[i] <- posterior_confidence_exact(
      r_i = r_i[i],
      a_i = a_i[i],
      mu_i = mu_i[i],
      sigma_e = sigma_e,
      sigma_c = sigma_c,
      sigma_m = sigma_m
    )
  }

  ACC <- as.integer(a_i == D_i)

  out <- data.frame(
    trial = seq_len(n_trials),
    D_i = D_i,
    X_i = X_i,
    mu_i = mu_i,
    p_action = p_action,
    a_i = a_i,
    r_i = r_i,
    posterior_mean = posterior_mean,
    posterior_sd = posterior_sd,
    ACC = ACC,
    conf_posterior_x = conf_posterior_x,
    sigma_e = sigma_e,
    sigma_c = sigma_c,
    sigma_m = sigma_m,
    beta = beta
  )

  summary_df <- data.frame(
    statistic = c("mean_confidence", "sd_confidence", "mean_p_action", "mean_posterior_sd"),
    value = c(
      mean(out$conf_posterior_x),
      sd(out$conf_posterior_x),
      mean(out$p_action),
      mean(out$posterior_sd)
    )
  )


  list(
    data = out,
    summary = summary_df
  )
}

simulate_posterior_over_x(n_trials = 10000,
                          sigma_e = 0.5,
                          sigma_m = 0.1,
                          beta = 0,
                          sigma_c = 0.1)$data %>% mutate(XD= X_i*D_i) %>% 
  group_by(XD,ACC) %>% 
  mutate(a_i = ifelse(a_i == 1,1,0)) %>% 
  summarize(conf_posterior_x = mean(conf_posterior_x)) %>% 
  pivot_longer(cols = c(conf_posterior_x)) %>% 
  ggplot(aes(x = XD, y = value, col = as.factor(ACC)))+
  geom_point()+
  scale_y_continuous(limits = c(0,1))+
  facet_wrap(~name)




simulate_posterior_over_x(n_trials = 10000,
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
