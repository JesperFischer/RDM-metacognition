pacman::p_load(cmdstanr, tidyverse,posterior, bayesplot, tidybayes,
               brms, patchwork, cowplot,ggpubr,flextable)




n_trials = 50000
sigma_e = 5
x = abs(rnorm(n_trials, 5,5))
x = abs(rnorm(n_trials, 3,0))

D = (rbinom(n_trials,1,0.5)-0.5)* 2

e = rnorm(n_trials, x*D,sigma_e)

plot(x*D,e)

a = ifelse(e>0,1,-1)

correct = ifelse(a == D,1,0)

sum(correct/n_trials)

pcor_evi = 1/2 + 1/2 * pracma::erf(abs(e)/(sigma_e*sqrt(2)))
mean(pcor_evi)
plot(e, pcor_evi)


p_d1 = brms::inv_logit_scaled(2*e*x / sigma_e^2)

mean(ifelse(e > 0, p_d1, 1 - p_d1))

conf = brms::inv_logit_scaled(2*abs(e)*x / sigma_e^2)

mean(conf[correct == 1])   # correct: should be higher
mean(conf[correct == 0])   # error:   should be lower (correct/error asymmetry)

mean(brms::inv_logit_scaled(2*abs(e)*x / sigma_e^2))



## EA

n_trials = 2500

# 2DSD parameters
sigma  = 1      # drift coefficient (fixed by convention)
tD     = abs(rnorm(n_trials,1,0.5))     # decision time (ms) — chosen so sigma*sqrt(tD) ~ 5, matching old sigma_e
x = sample(c(0.2,0.5,1,1.5), n_trials, replace = T)


delta  = 1.6     # drift rate: mean evidence per ms (varies by difficulty)

# Derived quantities
mu_L    = delta * tD * x          # mean of L(tD): = x in old code
sigma_L = sigma * sqrt(tD)    # SD of L(tD):   = sigma_e in old code

# True stimulus direction: +1 or -1 with equal probability
D = (rbinom(n_trials, 1, 0.5) - 0.5) * 2

# Accumulated evidence at decision time (Eq. 4 in paper, at time tD)
L_tD = rnorm(n_trials, mean = mu_L * D, sd = sigma_L)

# Choice: respond +1 if L(tD) > 0, else -1   (decision criterion = 0)
choice = ifelse(L_tD > 0, 1, -1)
choice2 = ifelse(L_tD > 0, 1, 0)

# Accuracy
correct = as.integer(choice == D)

sum(correct) / n_trials

data.frame(XD = x*D, X = x, D = D, a = choice2, time = tD) %>% ggplot(aes(x = XD, y = a))+geom_point()+
  geom_smooth(method = "glm", 
              method.args = list(family = "binomial"), 
              se = FALSE) 

data.frame(XD = x*D, X = x, D = D, a = choice2, time = tD) %>% 
  mutate(rt_bin = cut(time,2)) %>% 
  group_by(rt_bin,XD) %>% 
  summarize(a = mean(a)) %>% 
  ggplot(aes(x = XD, y = a, col = rt_bin))+geom_point()+
  geom_smooth(method = "glm", 
              method.args = list(family = "binomial"), 
              se = FALSE) 





dd %>% 
  mutate(XD = X) %>% 
  group_by(ID) %>%
  mutate(
    rt_bin = cut(
      RT,
      breaks = quantile(RT, c(0, 0.5, 1), na.rm = TRUE),
      include.lowest = TRUE,
      labels = c("low", "high")
    )
  ) %>% 
  ungroup() %>% 
  group_by(rt_bin,XD,ID) %>% 
  summarize(a = mean(Y)) %>% 
  ggplot(aes(x = XD, y = a, col = rt_bin))+geom_point()+
  geom_smooth(method = "glm", 
              method.args = list(family = "binomial"), 
              se = FALSE) +
  facet_wrap(~ID,scales = "free")



dd %>% 
  mutate(XD = X) %>% 
  mutate(
    rt_bin = cut(
      RT,
      breaks = quantile(RT, c(0, 0.5, 1), na.rm = TRUE),
      include.lowest = TRUE,
      labels = c("low", "high")
    )
  ) %>% 
  ungroup() %>% 
  group_by(rt_bin,XD) %>% 
  summarize(a = mean(Y)) %>% 
  ggplot(aes(x = XD, y = a, col = rt_bin))+geom_point()+
  geom_smooth(method = "glm", 
              method.args = list(family = "binomial"), 
              se = FALSE)






mod = cmdstanr::cmdstan_model(here::here("Sequential sampling", "prob_cor","conditial_SDT.stan"))


datastan = list(a = choice2,
                XD = x*D,
                X = x,
                D = D,
                RT = tD,
                N = n_trials)


fit <-mod$sample(
  data = datastan,
  refresh = 100,
  iter_sampling = 1000,
  iter_warmup = 1000,
  adapt_delta = 0.99,
  max_treedepth = 12,
  parallel_chains = 4)

fit
mcmc_pairs(fit$draws(c("sigma_e","delta")), np = nuts_params(fit))
# ---------------------------------------------------------------
# Yu et al. (2015) 2DSD: Confidence from postdecisional accumulation
#
# After the first-order decision at tD, evidence continues to accumulate
# for an inter-judgment time (IJT) tau. The LLR at the confidence judgment:
#
#   L(tC) = L(tD) + DeltaL,   DeltaL ~ N(delta * D * tau, sigma^2 * tau)
#
# Confidence in the made choice = choice * L(tC)
#   (positive = confident in choice, negative = uncertain/overconfidence error)
# ---------------------------------------------------------------

tau = 500   # inter-judgment time (ms)

# Postdecisional evidence increment (same drift direction as true stimulus D)
DeltaL = rnorm(n_trials, mean = delta * D * tau, sd = sigma * sqrt(tau))

L_tC = L_tD + DeltaL

# Confidence: LLR projected onto the axis of the made choice
# Positive = evidence supports the choice, negative = evidence against it
conf = choice * L_tC

# Mean confidence split by correct / error
mean(conf[correct == 1])   # correct: should be higher
mean(conf[correct == 0])   # error:   should be lower (correct/error asymmetry)

# ---------------------------------------------------------------
# E[P(correct | conf, choice)]
# Bayesian probability that the choice is correct given L(tC):
#   P(correct | L(tC)) = inv_logit( 2 * conf * delta / sigma^2 )
# where conf = choice * L(tC) already encodes the choice direction.
# This is analogous to p_d1 above but using postdecisional evidence.
# ---------------------------------------------------------------
p_conf = brms::inv_logit_scaled(2 * conf * delta / sigma^2)

mean(p_conf)                  # E[P(correct | conf)]  — overall metacognitive accuracy

