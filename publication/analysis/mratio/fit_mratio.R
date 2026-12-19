# Hierarchical meta-d' / M-ratio model with the post-decisional interval as a predictor (hmetad package).
#
# Usage (from anywhere inside the project):
#   Rscript publication/analysis/mratio/fit_mratio.R [warmup] [sampling] [chains]
#   defaults: 1000 1000 4            quick pipeline test: 20 20 4
#
# Data: the same trials as the computational model (publication/analysis/sequential/seq_data.rds,
# N = 50, corrected exclusions).
#
# Coding
#   stimulus   = motion direction (D = 1 -> 1, D = -1 -> 0); response = Y (0/1)
#   confidence = the 0-1 slider binned into K = 4 levels at each participant's own quartiles.
#                Bins come from average ranks, so tied ratings (e.g. the many 1.0s) always share a bin.
#   interval_c = interval (s, from stimulus onset) - 3.5, exact per trial (continuous, trial level),
#                so all interval effects are per second and the intercepts refer to 3.5 s.
#   level      = coherence level 1-5, by rank of the participant's coherence values (two participants
#                have no level-5 trials; their levels 1-4 still match the design).
#
# Model (log link on M = meta-d'/d'; criteria are log-distances between successive type-2 criteria)
#   log M                ~ 1 + interval_c + (1 + interval_c | ID)       <- slope on log M = the H1 analogue
#   type-2 criteria (x6) ~ 1 + interval_c + (1 + interval_c | ID)       <- the H2 (bias) analogue
#   d'                   ~ 0 + level + (0 + level | ID)                 <- d' per coherence level, shared M
#   c                    ~ 1 + (1 | ID)
# Slope priors are N(0, 0.5), as for the preregistered slopes in the computational model.

library(tidyverse)
library(brms)
library(hmetad)
library(posterior)


out_dir = here::here("publication", "analysis", "fits", "mratio")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
tag = sprintf("mratio_interval_w%d_s%d", warmup, sampling)

# ---- data ----
dd = readRDS(here::here("publication", "analysis", "sequential", "seq_data.rds"))$data

d = dd %>%
  group_by(ID) %>%
  mutate(
    # within-participant quartile bins; ties share a bin (average rank)
    confidence = pmin(K, floor(K * (rank(Confidence, ties.method = "average") - 0.5) / n()) + 1),
    level = factor(dense_rank(round(abs(X), 6)), levels = 1:5)) %>%
  ungroup() %>%
  mutate(ID = factor(ID),
         stimulus = as.integer(D == 1),
         response = as.integer(Y),
         confidence = as.integer(confidence),
         interval_c = interval - 3.5) %>%
  select(ID, level, interval_c, stimulus, response, confidence)

cat("trials:", nrow(d), " participants:", n_distinct(d$ID), "\n")
cat("confidence bin counts:\n"); print(table(d$confidence))
empty = d %>% count(ID, confidence) %>% complete(ID, confidence = 1:K, fill = list(n = 0)) %>% filter(n == 0)
cat("participant x bin cells with no trials:", nrow(empty), "\n")

# ---- model ----
crit = metac2_parameters(K = K)
f_crit = lapply(crit, function(p) as.formula(paste(p, "~ 1 + interval_c + (1 + interval_c | ID)")))

form = bf(N ~ 1 + interval_c + (1 + interval_c | ID),
          flist = c(list(dprime ~ 0 + level + (0 + level | ID),
                         c ~ 1 + (1 | ID)),
                    f_crit))

priors =
  prior(normal(0, 1), class = Intercept) +                       # log M at 3.5 s
  prior(normal(0, 0.5), class = b) +                             # log M per second of interval
  set_prior("normal(1.5, 1.5)", class = "b", dpar = "dprime") +  # d' per coherence level
  set_prior("normal(0, 1)", class = "Intercept", dpar = "c") +
  set_prior("normal(-1, 1)", class = "Intercept", dpar = crit) + # log criterion distances
  set_prior("normal(0, 0.5)", class = "b", dpar = crit) +        # criterion change per second
  set_prior("normal(0, 1)", class = "sd") +
  Reduce(`+`, lapply(c("dprime", "c", crit), function(p) set_prior("normal(0, 1)", class = "sd", dpar = p))) +
  prior(lkj(2), class = cor)

fit = fit_metad(form, data = d, K = K,
                prior = priors,
                backend = "cmdstanr",
                chains = 4,
                cores = 4,
                warmup = 1000, 
                iter = 1000+1000,
                # init = 0,
                control = list(adapt_delta = 0.95, max_treedepth = 12),
                seed = 1997, 
                refresh = 10)

saveRDS(fit, file.path(out_dir, paste0(tag, ".rds")))

# ---- summary ----
print(summary(fit))

slope = as_draws_df(fit)$b_interval_c
bf10 = dnorm(0, 0, 0.5) / logspline::dlogspline(0, logspline::logspline(slope))
res = tibble(
  quantity = c("log M slope (per s)", "M ratio 5 s / 2 s"),
  mean = c(mean(slope), mean(exp(3 * slope))),
  q2.5 = c(quantile(slope, 0.025), quantile(exp(3 * slope), 0.025)),
  q97.5 = c(quantile(slope, 0.975), quantile(exp(3 * slope), 0.975)))
print(res)
cat("Savage-Dickey BF10 for the log M slope (prior N(0, 0.5)):", signif(bf10, 3), "\n")

# metacognitive bias (meta-Delta, hmetad) at the shortest and longest interval, group level
bias = tibble(interval_c = c(2, 5) - 3.5, level = factor(3, levels = 1:5)) %>%
  add_metacognitive_bias_draws(fit, re_formula = NA)
print(bias %>% group_by(interval_c) %>% summarize(across(where(is.numeric) & !c(.chain, .iteration, .draw, .row),
                                                         list(mean = mean, q2.5 = ~ quantile(.x, .025), q97.5 = ~ quantile(.x, .975)))))

cat("saved:", file.path(out_dir, paste0(tag, ".rds")), "\n")
