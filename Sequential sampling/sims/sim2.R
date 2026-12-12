library(tidyverse)
confidence_pos <- function(stim,
                           sigma_e,
                           sigma_c,
                           sigma_m,
                           beta = 0){
  
  z <-
    (stim - beta) /
    sqrt(sigma_e^2 + sigma_c^2)
  
  mu_cond <-
    (stim - beta) +
    
    (sqrt(sigma_e^2 + sigma_c^2) / (sigma_m))*
    
    dnorm(z) / pnorm(z)
  
  pnorm(
    mu_cond /
      sqrt(sigma_m^2)
  )
}

confidence_neg <- function(stim,
                           sigma_e,
                           sigma_c,
                           sigma_m,
                           beta = 0){
  
  z <-
    (stim - beta) /
    sqrt(sigma_e^2 + sigma_c^2)
  
  mu_cond <-
    (stim - beta) -
    (sqrt(sigma_e^2 + sigma_c^2) / (sigma_m))*
    dnorm(-z) / pnorm(-z)
  
  1 -
    pnorm(
      mu_cond /
        sqrt(sigma_m^2)
    )
}

choice <- function(stim,
                   sigma_e,
                   sigma_c,
                   beta = 0){
  
  pnorm(
    (stim - beta) /
      sqrt(sigma_e^2 + sigma_c^2)
  )
}

stim <- seq(-1,1,length.out=200)

sigmae = 0.2
sigmac = 0.4
sigmam = 0.5
beta = 0

df = data.frame(
  stim = stim,
  choice = choice(stim,sigmae,sigmac,beta),
  conf_pos = confidence_pos(stim,sigmae,sigmac,sigmam,beta),
  conf_neg = confidence_neg(stim,sigmae,sigmac,sigmam,beta)
) %>% rowwise() %>% 
  mutate(a = rbinom(1,1,choice)) %>% 
  mutate(C = ifelse(a == 1, extraDistr::rprop(1,20,conf_pos),extraDistr::rprop(1,20,conf_neg)))


df %>% ggplot()+
  geom_line(aes(stim, choice), linewidth = 1) +
  geom_line(aes(stim, conf_pos), colour = "red", linewidth = 1) +
  geom_line(aes(stim, conf_neg), colour = "forestgreen", linewidth = 1) +
  theme_classic() +
  geom_hline(yintercept = 0.5, linetype = 2)+
  geom_vline(xintercept = 0, linetype = 2)+
  ylim(0,1)

df %>% ggplot()+
  geom_line(aes(stim, choice), linewidth = 1) +
  geom_point(aes(stim, a)) +
  geom_point(aes(stim, C, colour = as.factor(a))) +
  geom_line(aes(stim, conf_pos), colour = "red", linewidth = 1) +
  geom_line(aes(stim, conf_neg), colour = "forestgreen", linewidth = 1) +
  theme_classic() +
  scale_color_manual(values = c("forestgreen","red"))+
  geom_hline(yintercept = 0.5, linetype = 2)+
  geom_vline(xintercept = 0, linetype = 2)+
  ylim(0,1)

df %>%   mutate(
  ACC = as.integer((stim > 0) == (a == 1))
) %>% 
  ggplot()+
  geom_line(aes(stim, choice), linewidth = 1) +
  geom_point(aes(stim, a)) +
  geom_point(aes(stim, C, colour = as.factor(a))) +
  geom_line(aes(stim, conf_pos), colour = "red", linewidth = 1) +
  geom_line(aes(stim, conf_neg), colour = "forestgreen", linewidth = 1) +
  theme_classic() +
  scale_color_manual(values = c("red","forestgreen"))+
  geom_hline(yintercept = 0.5, linetype = 2)+
  geom_vline(xintercept = 0, linetype = 2)+
  ylim(0,1)



model = cmdstanr::cmdstan_model(here::here("Sequential sampling","Stanmodels","Single Subject nolapse.stan"))
samples = 1000

datastan = list(N = nrow(df),
                a = df$a,
                D = sign(df$stim),
                C = df$C,
                X = df$stim * sign(df$stim),
                XD = df$stim)


fit <-model$sample(
  data = datastan,
  refresh = 100,
  iter_sampling = samples,
  iter_warmup = samples,
  adapt_delta = 0.95,
  max_treedepth = 12,
  parallel_chains = 4)


model2 = cmdstanr::cmdstan_model(here::here("Sequential sampling","Stanmodels","test","newer_r_above0.stan"))

fit2 <-model2$sample(
  data = datastan,
  refresh = 100,
  iter_sampling = samples,
  iter_warmup = samples,
  adapt_delta = 0.95,
  max_treedepth = 12,
  parallel_chains = 4)


model3 = cmdstanr::cmdstan_model(here::here("Sequential sampling","Stanmodels","test","newer_r_above0_noact.stan"))

fit3 <-model3$sample(
  data = datastan,
  refresh = 100,
  iter_sampling = samples,
  iter_warmup = samples,
  adapt_delta = 0.95,
  max_treedepth = 12,
  parallel_chains = 4)

model4 = cmdstanr::cmdstan_model(here::here("Sequential sampling","Stanmodels","test","newer_r_above0_emc.stan"))

fit4 <-model4$sample(
  data = datastan,
  refresh = 100,
  iter_sampling = samples,
  iter_warmup = samples,
  adapt_delta = 0.95,
  max_treedepth = 12,
  parallel_chains = 4)

loo4 = fit4$loo()
loo3 = fit3$loo()
loo2 = fit2$loo()
loo1 = fit$loo()

loo::loo_compare(list(new = loo2, old = loo1,noact = loo3, newest = loo4))

