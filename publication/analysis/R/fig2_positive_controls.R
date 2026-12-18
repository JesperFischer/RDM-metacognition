# Figure 2: behaviour and positive controls.
# Assembles the plots of "positive control analyses.Rmd" into one multi-panel figure:
#   A  staircase: accuracy by coherence quintile        (Rmd section 1)
#   B  staircase: decision RT by coherence quintile     (Rmd section 1)
#   C  targeted vs achieved accuracy, data              (Rmd section 2)
#   D  confidence vs visibility by level x accuracy     (Rmd section 3)
#   E  confidence RT by interval                        (Rmd section 4)
#   F  confidence by interval x accuracy                (Rmd section 5)
# Data: mean +- 2 SE across participants.
# The wrangling is copied from the Rmd so the figure uses exactly the same trials.

suppressMessages({
  library(tidyverse)
  library(patchwork)
})
source(here::here("publication", "analysis", "R", "data.R"))

fig2_positive_controls = function(data_dir = here::here("Sequential sampling", "Data"),
                                  base_size = 8) {

  target_acc = c(0.51, 0.60, 0.70, 0.80, 0.99)   # accVals in RDM_mrr.py
  min_rt = 0.150
  acc_cols = c(Incorrect = "darkred", Correct = "darkgreen")

  # ---- data (as in the Rmd) ----
  df = load_data(data_dir, trialtypes = c("Main", "SC coherence"))
  prep = prepare_model_data(df, min_rt = min_rt)
  included = prep$exclusions$ID[!prep$exclusions$excluded]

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
    mutate(Accuracy = factor(Correct, levels = c(0, 1), labels = c("Incorrect", "Correct")))

  choices = main %>% filter(!no_decision, !fast_rt)
  ratings = main %>% filter(!no_response)
  conf = ratings %>% filter(scale == "conf")

  sc = df %>%
    filter(Trialtype == "SC coherence", ID %in% included, !no_decision, RT >= min_rt) %>%
    group_by(ID) %>%
    mutate(coh_bin = ntile(coherence, 5)) %>%   # within-participant quintiles of staircase coherence
    ungroup()

  interval_bins = seq(2, 5, by = 0.5)
  bin_interval = function(x) interval_bins[as.integer(cut(x, interval_bins, include.lowest = TRUE))] + 0.25

  # participant means -> group mean +- 2 SE
  group_se = function(d, ..., value) {
    d %>%
      group_by(ID, ...) %>% summarize(v = mean({{ value }}), .groups = "drop") %>%
      group_by(...) %>% summarize(mean = mean(v), se = sd(v) / sqrt(n()), .groups = "drop")
  }

  # ---- shared look ----
  theme_fig = theme_classic(base_size = base_size) +
    theme(legend.position = "inside",
          legend.background = element_blank(),
          legend.key.size = unit(0.3, "cm"),
          legend.text = element_text(size = base_size - 1),
          legend.title = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(size = base_size),
          plot.tag = element_text(size = base_size + 1, face = "bold"))
  pr = function(...) geom_pointrange(size = 0.15, linewidth = 0.4, ...)
  ln = function(...) geom_line(linewidth = 0.4, ...)
  x_target = scale_x_continuous(breaks = target_acc, labels = c(".51", ".60", ".70", ".80", ".99"))

  # ---- A, B: staircase ----
  p_a = group_se(sc, coh_bin, value = Correct) %>%
    ggplot(aes(x = coh_bin, y = mean, ymin = mean - 2 * se, ymax = mean + 2 * se)) +
    ln() + pr() +
    labs(x = "Coherence quintile (staircase)", y = "Accuracy") +
    theme_fig

  p_b = group_se(sc, coh_bin, value = RT) %>%
    ggplot(aes(x = coh_bin, y = mean, ymin = mean - 2 * se, ymax = mean + 2 * se)) +
    ln() + pr() +
    labs(x = "Coherence quintile (staircase)", y = "Decision RT (s)") +
    theme_fig

  # ---- C: targeted vs achieved accuracy (data only) ----
  obs_id = choices %>% group_by(ID, target) %>% summarize(acc = mean(Correct), .groups = "drop")
  obs_mean = obs_id %>% group_by(target) %>%
    summarize(mean = mean(acc), se = sd(acc) / sqrt(n()), .groups = "drop")

  p_c = ggplot() +
    geom_abline(linetype = 2, colour = "grey50", linewidth = 0.3) +
    geom_line(data = obs_id, aes(x = target, y = acc, group = ID), colour = "grey85", linewidth = 0.2) +
    geom_line(data = obs_mean, aes(x = target, y = mean), linewidth = 0.4) +
    pr(data = obs_mean, aes(x = target, y = mean, ymin = mean - 2 * se, ymax = mean + 2 * se)) +
    x_target +
    labs(x = "Targeted accuracy", y = "Accuracy") +
    theme_fig

  # ---- D: confidence vs visibility ----
  p_d = ratings %>%
    mutate(scale = factor(scale, levels = c("conf", "control"), labels = c("Confidence", "Visibility"))) %>%
    group_se(scale, target, Accuracy, value = Confidence) %>%
    ggplot(aes(x = target, y = mean, ymin = mean - 2 * se, ymax = mean + 2 * se, col = Accuracy)) +
    ln(position = position_dodge(width = 0.02)) +
    pr(position = position_dodge(width = 0.02)) +
    facet_wrap(~scale) +
    scale_color_manual(values = acc_cols, breaks = c("Correct", "Incorrect")) +
    x_target +
    labs(x = "Targeted accuracy", y = "Rating") +
    theme_fig +
    theme(legend.position.inside = c(0.02, 1), legend.justification = c(0, 1))

  # ---- E: confidence RT by interval ----
  conf_rt = conf %>% filter(conf_wait > 0, !is.na(RTrating), RTrating > 0)
  p_e = conf_rt %>%
    mutate(interval_mid = bin_interval(interval)) %>%
    group_se(interval_mid, value = RTrating) %>%
    ggplot(aes(x = interval_mid, y = mean, ymin = mean - 2 * se, ymax = mean + 2 * se)) +
    ln() + pr() +
    scale_x_continuous(breaks = 2:5, limits = c(2, 5)) +
    labs(x = "Interval (s)", y = "Confidence RT (s)") +
    theme_fig

  # ---- F: confidence by interval x accuracy ----
  p_f = conf %>%
    mutate(interval_mid = bin_interval(interval)) %>%
    group_se(interval_mid, Accuracy, value = Confidence) %>%
    ggplot(aes(x = interval_mid, y = mean, ymin = mean - 2 * se, ymax = mean + 2 * se, col = Accuracy)) +
    ln() + pr() +
    scale_color_manual(values = acc_cols, breaks = c("Correct", "Incorrect")) +
    scale_x_continuous(breaks = 2:5, limits = c(2, 5)) +
    labs(x = "Interval (s)", y = "Confidence") +
    theme_fig +
    theme(legend.position = "none")   # same colours as D

  # ---- assemble ----
  top = p_a + p_b + p_c + plot_layout(widths = c(1, 1, 1.4))
  bottom = p_d + p_e + p_f + plot_layout(widths = c(2, 1, 1))
  plot = (top / bottom) + plot_annotation(tag_levels = "A")

  list(plot = plot, panels = list(A = p_a, B = p_b, C = p_c, D = p_d, E = p_e, F = p_f))
}
