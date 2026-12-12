# Positive control analyses on the behavioural data

#  1. Staircase: accuracy increases and RT decreases with coherence (coherence staircase trials)
#  2. Main task: the 5 coherence levels produce increasing accuracies, close to the targeted
#     accuracies (0.51, 0.60, 0.70, 0.80, 0.99)
#  3. Confidence tracks accuracy: higher for correct than incorrect choices, and the folded-X
#     pattern (confidence increases with coherence for correct and less so / decreases for incorrect choices)
#  4. Confidence vs. visibility: both ratings increase with coherence, but accuracy affects
#     confidence more than visibility (accuracy x scale interaction; one joint model of both scales)
#  5. Participants use the post-decisional window: confidence RTs are shorter after longer waits
#     (controlling for decision RT)
#
# All models are hierarchical (stan/) with full random-effects structure. Effects are reported as
# posterior mean, 95% HDI, P(β > 0) and BF10 (Savage-Dickey on the group-level effect, against its
# normal prior; see effect_summary() in R/stan_helpers.R). BF10 depends on the prior on the effect,
# so the priors below are part of the analysis and are reported in the coefficient table.
# BF10 for intercepts / per-level accuracies is not meaningful and is not reported in the text.
#
# Uses the same participant exclusions and trial removals as the computational model.

pacman::p_load(tidyverse, cmdstanr, posterior, patchwork, HDInterval, logspline)
source(here::here("publication", "analysis", "R", "data.R"))
source(here::here("publication", "analysis", "R", "stan_helpers.R"))

data_dir = here::here("Sequential sampling", "Data")
out_dir = here::here("publication", "analysis", "results", "positive_controls")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

target_acc = c(0.51, 0.60, 0.70, 0.80, 0.99)   # accVals in RDM_mrr.py
min_rt = 0.150

# ------------------------------------------------------------------
# Data
# ------------------------------------------------------------------
df = load_data(data_dir, trialtypes = c("Main", "SC coherence"))
prep = prepare_model_data(df, min_rt = min_rt)
included = prep$exclusions$ID[!prep$exclusions$excluded]
cat("Participants included:", length(included), "\n")

# Target accuracy of each main-task coherence: a participant's 5 coherence levels, ranked from
# lowest to highest, correspond to the 5 target accuracies. Ranked on all main-task trials
# (removing the high-coherence trials of sub001/sub010 does not change the ranks of the others).
coh_levels = df %>%
  filter(Trialtype == "Main", !is.na(coherence)) %>%
  mutate(abs_coh = round(coherence, 6)) %>%
  distinct(ID, abs_coh) %>%
  group_by(ID) %>%
  arrange(abs_coh, .by_group = TRUE) %>%
  mutate(n_levels = n(), level = row_number()) %>%
  ungroup() %>%
  mutate(target = ifelse(n_levels == length(target_acc), target_acc[level], NA))

main = prep$trials %>%
  filter(ID %in% included) %>%
  mutate(abs_coh = round(coherence, 6)) %>%
  left_join(coh_levels, by = c("ID", "abs_coh")) %>%
  filter(!is.na(target)) %>%
  group_by(ID) %>%
  mutate(coh_z = (coherence - mean(coherence)) / sd(coherence)) %>%   # coherence z-scored within participant
  ungroup() %>%
  mutate(target_f = factor(target, levels = target_acc),
         level_c = level - 3,                            # -2 ... 2, centred on the 0.70 level
         acc_c = Correct - 0.5,                          # -0.5 incorrect, 0.5 correct
         scale_c = ifelse(scale == "conf", 0.5, -0.5),   # 0.5 confidence, -0.5 visibility
         interval_c = interval - 3.5,                    # centred on the middle of U(2, 5)
         Accuracy = factor(Correct, levels = c(0, 1), labels = c("Incorrect", "Correct")))

choices = main %>% filter(!no_decision, !fast_rt)           # valid choices, both scales
ratings = main %>% filter(!no_response)                     # valid choice and rating, both scales
conf = ratings %>% filter(scale == "conf")                  # confidence blocks

# coherence staircase trials (QUEST+), coherence z-scored over all staircase trials
sc = df %>%
  filter(Trialtype == "SC coherence", ID %in% included, !no_decision, RT >= min_rt) %>%
  mutate(log_RT = log(RT))
coh_mean = mean(sc$coherence); coh_sd = sd(sc$coherence)
sc = sc %>% mutate(coherence_z = (coherence - coh_mean) / coh_sd)

fits = list()
report = list()

# ------------------------------------------------------------------
# 1. Staircase
# ------------------------------------------------------------------
# priors: accuracy intercept N(1, 2.5), slope N(0, 2.5) (log-odds per SD of coherence);
#         log RT intercept N(log 0.8, 1), slope N(0, 0.5)
fits$staircase_accuracy = fit_hier("hier_bernoulli_logit", sc, ~ 1 + coherence_z, y = "Correct",
                                   name = "pc_staircase_accuracy",
                                   prior_mu_mean = c(1, 0), prior_mu_sd = 2.5, prior_tau_sd = 1)

fits$staircase_rt = fit_hier("hier_normal", sc, ~ 1 + coherence_z, y = "log_RT",
                             name = "pc_staircase_rt",
                             prior_mu_mean = c(log(0.8), 0), prior_mu_sd = c(1, 0.5), prior_tau_sd = 0.5)

report$c1_staircase_accuracy = paste0(report_effect(fits$staircase_accuracy, "coherence_z"),
                                      sprintf(" (log-odds per SD of coherence; SD = %.3f)", coh_sd))
report$c1_staircase_log_rt = paste0(report_effect(fits$staircase_rt, "coherence_z", digits = 3),
                                    sprintf(" (log RT per SD of coherence; SD = %.3f)", coh_sd))

# ------------------------------------------------------------------
# 2. Targeted accuracies in the main task
# ------------------------------------------------------------------
# Level model: one coefficient per level (priors N(0, 2.5)), gives the accuracy at each level.
# Slope model: accuracy ~ level; prior on the slope N(0, 2.5) (log-odds per level).
X_pred = diag(length(target_acc))
fits$target_levels = fit_hier("hier_bernoulli_logit", choices, ~ 0 + target_f, y = "Correct",
                              name = "pc_target_levels",
                              prior_mu_mean = 0, prior_mu_sd = 2.5, prior_tau_sd = 1,
                              X_pred = X_pred)

fits$target_slope = fit_hier("hier_bernoulli_logit", choices, ~ 1 + level_c, y = "Correct",
                             name = "pc_target_slope",
                             prior_mu_mean = 0, prior_mu_sd = 2.5, prior_tau_sd = 1)

prob_table = function(variable){
  d = posterior::as_draws_matrix(fits$target_levels$fit$draws(variable))
  hdi = apply(d, 2, HDInterval::hdi, credMass = 0.95)
  tibble(target = target_acc, mean = colMeans(d), hdi_lower = hdi[1, ], hdi_upper = hdi[2, ])
}
acc_typical = prob_table("p_typical")         # average participant (group-level means)
acc_population = prob_table("p_population")   # averaged over the population of participants

obs_target = choices %>%
  group_by(ID, target) %>%
  summarize(acc = mean(Correct), .groups = "drop") %>%
  group_by(target) %>%
  summarize(mean = mean(acc), sd = sd(acc), n_participants = n(), .groups = "drop")

fmt_probs = function(t) paste0(sprintf("%.2f: %.2f [%.2f, %.2f]", t$target, t$mean, t$hdi_lower, t$hdi_upper),
                               collapse = "; ")
report$c2_accuracy_slope = paste0(report_effect(fits$target_slope, "level_c"), " (log-odds per level)")
report$c2_accuracy_typical_participant = paste0("target: mean [95% HDI]; ", fmt_probs(acc_typical))
report$c2_accuracy_population = paste0("target: mean [95% HDI]; ", fmt_probs(acc_population))
report$c2_accuracy_observed = paste0(sprintf("%.2f: %.2f (SD %.2f)", obs_target$target, obs_target$mean, obs_target$sd),
                                     collapse = "; ")

# ------------------------------------------------------------------
# 3. Confidence tracks accuracy
# ------------------------------------------------------------------
# Ordered beta, confidence blocks. priors: intercept N(0, 1.5), effects N(0, 1) (logit scale).
# acc_c: correct - incorrect at the participant's mean coherence.
# Folded-X: the coherence slope is larger for correct than for incorrect choices (coh_z:acc_c > 0),
# reported also as the slope for each.
fits$confidence = fit_hier("hier_ordbeta", conf, ~ 1 + coh_z * acc_c, y = "Confidence",
                           name = "pc_confidence",
                           prior_mu_mean = 0, prior_mu_sd = c(1.5, 1, 1, 1), prior_tau_sd = 1)

h = fits$confidence
report$c3_accuracy = paste0(report_effect(h, "acc_c"), " (logit scale; correct - incorrect)")
report$c3_coherence_x_accuracy = paste0(report_effect(h, "coh_z:acc_c"),
                                        " (coherence slope, correct - incorrect)")
report$c3_coherence_slope_correct = paste0(report_effect(h, c("coh_z" = 1, "coh_z:acc_c" = 0.5)),
                                           " (logit scale per SD of coherence)")
report$c3_coherence_slope_incorrect = paste0(report_effect(h, c("coh_z" = 1, "coh_z:acc_c" = -0.5)),
                                             " (logit scale per SD of coherence)")

# ------------------------------------------------------------------
# 4. Confidence vs. visibility
# ------------------------------------------------------------------
# Joint ordered beta of both scales; precision and cutpoints per participant x scale.
# priors: intercept N(0, 1.5), effects N(0, 1) (logit scale).
# Key test: acc_c:scale_c > 0 (accuracy effect larger for confidence than for visibility).
fits$ratings = fit_hier("hier_ordbeta", ratings, ~ 1 + coh_z * acc_c * scale_c, y = "Confidence",
                        name = "pc_ratings", group = c("ID", "scale"),
                        prior_mu_mean = 0, prior_mu_sd = c(1.5, rep(1, 7)), prior_tau_sd = 1)

h = fits$ratings
report$c4_accuracy_x_scale = paste0(report_effect(h, "acc_c:scale_c"),
                                    " (accuracy effect, confidence - visibility)")
report$c4_accuracy_confidence = paste0(report_effect(h, c("acc_c" = 1, "acc_c:scale_c" = 0.5)),
                                       " (logit scale; correct - incorrect)")
report$c4_accuracy_visibility = paste0(report_effect(h, c("acc_c" = 1, "acc_c:scale_c" = -0.5)),
                                       " (logit scale; correct - incorrect)")
report$c4_coherence_confidence = paste0(report_effect(h, c("coh_z" = 1, "coh_z:scale_c" = 0.5)),
                                        " (logit scale per SD of coherence, averaged over accuracy)")
report$c4_coherence_visibility = paste0(report_effect(h, c("coh_z" = 1, "coh_z:scale_c" = -0.5)),
                                        " (logit scale per SD of coherence, averaged over accuracy)")

# ------------------------------------------------------------------
# 5. Confidence RT and the post-decisional window
# ------------------------------------------------------------------
# The scale appears interval - RT - 0.05 s after the decision (conf_wait). Trials where the
# decision came too late for any wait (conf_wait <= 0) are left out. With decision RT in the
# model, the interval coefficient is the effect of one more second of waiting.
# priors: intercept N(0, 1) (log s), effects N(0, 0.5) (log RT per s).
conf_rt = conf %>%
  filter(conf_wait > 0, !is.na(RTrating), RTrating > 0) %>%
  mutate(log_RTrating = log(RTrating),
         rt_c = RT - mean(RT))
report$c5_trials_without_wait = sprintf("%d confidence trials with conf_wait <= 0 left out",
                                        sum(conf$conf_wait <= 0, na.rm = TRUE))

fits$conf_rt = fit_hier("hier_normal", conf_rt, ~ 1 + interval_c + rt_c, y = "log_RTrating",
                        name = "pc_conf_rt",
                        prior_mu_mean = 0, prior_mu_sd = c(1, 0.5, 0.5), prior_tau_sd = 0.5)
report$c5_interval = paste0(report_effect(fits$conf_rt, "interval_c", digits = 3),
                            " (log confidence RT per second of waiting)")
report$c5_decision_rt = paste0(report_effect(fits$conf_rt, "rt_c", digits = 3),
                               " (log confidence RT per second of decision RT)")

# ------------------------------------------------------------------
# Output
# ------------------------------------------------------------------
convergence = imap_dfr(fits, ~ mutate(check_convergence(.x$fit), model = .y)) %>%
  relocate(model)
print(convergence)

coefficients = imap_dfr(fits, ~ mutate(coef_table(.x), model = .y)) %>%
  relocate(model) %>%
  mutate(bf10_text = format_bf(bf10))
write_csv(coefficients, file.path(out_dir, "positive_controls_coefficients.csv"))

report_txt = c(sprintf("Participants: %d", length(included)),
               paste0(names(report), ": ", unlist(report)),
               "",
               "Convergence (preregistered criteria, group-level parameters):",
               capture.output(print(as.data.frame(convergence))))
writeLines(report_txt)
writeLines(report_txt, file.path(out_dir, "positive_controls_report.txt"))

# Figures: observed data (participant means; error bars ± 2 SE across participants)
acc_cols = c(Incorrect = "darkred", Correct = "darkgreen")
group_mean = function(d, value, ...){
  d %>%
    group_by(ID, ...) %>%
    summarize(v = mean({{ value }}), .groups = "drop") %>%
    group_by(...) %>%
    summarize(mean = mean(v), se = sd(v) / sqrt(n()), .groups = "drop")
}

# 1. staircase: accuracy and RT by coherence (within-participant quintiles of staircase coherence)
sc_bins = sc %>%
  group_by(ID) %>%
  mutate(coh_bin = ntile(coherence, 5)) %>%
  ungroup()
p_sc_acc = sc_bins %>% group_mean(Correct, coh_bin) %>%
  ggplot(aes(x = coh_bin, y = mean, ymin = mean - 2 * se, ymax = mean + 2 * se)) +
  geom_pointrange() + geom_line() +
  labs(x = "Coherence quintile (staircase)", y = "Accuracy", title = "1. Staircase") +
  theme_classic(base_size = 12)
p_sc_rt = sc_bins %>% group_mean(RT, coh_bin) %>%
  ggplot(aes(x = coh_bin, y = mean, ymin = mean - 2 * se, ymax = mean + 2 * se)) +
  geom_pointrange() + geom_line() +
  labs(x = "Coherence quintile (staircase)", y = "Decision RT (s)") +
  theme_classic(base_size = 12)

# 2. observed accuracy per participant and model population accuracy against the target
p_acc = ggplot() +
  geom_line(data = choices %>% group_by(ID, target) %>% summarize(acc = mean(Correct), .groups = "drop"),
            aes(x = target, y = acc, group = ID), alpha = 0.2) +
  geom_abline(linetype = 2) +
  geom_pointrange(data = acc_population, aes(x = target, y = mean, ymin = hdi_lower, ymax = hdi_upper)) +
  scale_x_continuous(breaks = target_acc) +
  labs(x = "Targeted accuracy", y = "Accuracy", title = "2. Targeted accuracies",
       subtitle = "Lines: participants; points: model (population, 95% HDI)") +
  theme_classic(base_size = 12)

# 3 + 4. confidence and visibility by level and accuracy
p_ratings = ratings %>%
  mutate(scale = factor(scale, levels = c("conf", "control"), labels = c("Confidence", "Visibility"))) %>%
  group_mean(Confidence, scale, target, Accuracy) %>%
  ggplot(aes(x = target, y = mean, ymin = mean - 2 * se, ymax = mean + 2 * se, col = Accuracy)) +
  geom_pointrange(position = position_dodge(width = 0.02)) +
  geom_line(position = position_dodge(width = 0.02)) +
  facet_wrap(~scale) +
  scale_color_manual(values = acc_cols) +
  scale_x_continuous(breaks = target_acc) +
  labs(x = "Targeted accuracy", y = "Rating", title = "3-4. Confidence and visibility") +
  theme_classic(base_size = 12)

# 5. confidence RT by interval
interval_bins = seq(2, 5, by = 0.5)
p_conf_rt = conf_rt %>%
  mutate(interval_mid = interval_bins[as.integer(cut(interval, interval_bins, include.lowest = TRUE))] + 0.25) %>%
  group_mean(RTrating, interval_mid) %>%
  ggplot(aes(x = interval_mid, y = mean, ymin = mean - 2 * se, ymax = mean + 2 * se)) +
  geom_pointrange() + geom_line() +
  labs(x = "Interval (s, from stimulus onset)", y = "Confidence RT (s)", title = "5. Post-decisional window") +
  theme_classic(base_size = 12)

ggsave(file.path(out_dir, "positive_controls.png"),
       (p_sc_acc | p_sc_rt | p_acc) / (p_ratings | p_conf_rt) + plot_layout(heights = c(1, 1)),
       width = 15, height = 9, dpi = 300)

saveRDS(list(report = report, coefficients = coefficients, convergence = convergence,
             accuracy_typical = acc_typical, accuracy_population = acc_population,
             observed_accuracy = obs_target, exclusions = prep$exclusions),
        file.path(out_dir, "positive_controls.rds"))
