# Requires tidyverse.

# Figure 1C: what H1 (and, as a control, H2) would look like, simulated with the preregistration code.
#
# sim_trials_fix_pub() is sim_trials_fix() from Preregistration/scripts/Simulation.R (used for the
# "size of these effects" figure in Preregistration/part2-current-model.qmd), with the same
# hard-coded group-level parameter values, stimulus levels and formulas. Changes:
#   1. Bug fix: the bias term used interval[i], where i was not defined inside the function (it was
#      picked up from the calling loop), so the bias effect used a single interval for all trials.
#      It now uses each trial's own interval.
#   2. interval_values: if given, every stimulus is presented once at each of these intervals
#      (instead of interval ~ U(1, 5)).
#   3. reps: number of repetitions of the 3-block stimulus design (preregistration: 6), so that
#      rare high-coherence errors occur.
#   4. The built-in plots are dropped.
#   5. brms::inv_logit_scaled / logit_scaled replaced by the identical plogis / qlogis.
# c_mu is the expected confidence given the stimulus, the simulated action and the interval.
sim_trials_fix_pub = function(seed, sigmam_beta, meta_bias_beta, interval_values = NULL, reps = 6){

  set.seed(seed)

  sigma_e <- -2
  beta <- 0

  sigma_m = -1
  confprec = exp(2)
  meta_bias = 0
  lapse = -4
  sigma_k <- -2

  c0 = -5
  c1 = 5

  # -----------------------------
  # Coherence level (stimulus intensity)
  # -----------------------------
  offsets  = seq(-0.2,0.2,length.out = 10)
  w = c(1, 2, 3, 2, 1, 1, 2, 3, 2, 1)

  stim_values_per_block =
    rep((plogis(
      (plogis(beta) - 0.5) * 2 +
        rep(offsets / 1/sqrt(exp(sigma_e)^2 + exp(sigma_k)^2), times = w)
    ) - 0.5) * 2,3)

  X = rep(stim_values_per_block, reps)

  if (is.null(interval_values)) {
    interval = runif(length(X), 1,5)
  } else {
    interval = rep(interval_values, each = length(X))
    X = rep(X, times = length(interval_values))
  }

  # -----------------------------
  # Decision
  # -----------------------------
  sigma1 = exp(sigma_e)^2 + exp(sigma_k)^2

  mu = (X - (plogis(beta)-0.5)*2)

  theta = plogis(lapse)/2 + (1-2*plogis(lapse)/2) * pnorm( mu / sqrt(sigma1))

  resp = rbinom(length(X), 1, theta)        # Simulated response

  # Accuracy based on simulated response
  ACC = ifelse(X < 0 & resp == 0, 1,
               ifelse(X > 0 & resp == 1, 1, 0))

  # -----------------------------
  # Simulated confidence
  # -----------------------------
  sigma_total = sqrt(exp(sigma_k)^2 + exp(sigma_e)^2)

  z = mu / sigma_total

  # Correction factor
  correction_factor = exp(sigma_e)^2 / sigma_total

  # Conditional expectation (different Mills ratios for each choice)
  mills_pos  = exp(dnorm(z, log=TRUE) - pnorm(z, log.p=TRUE))
  mills_neg  = exp(dnorm(z, log=TRUE) - pnorm(-z, log.p=TRUE))

  e_cond = ifelse(resp == 1,
                  mu + correction_factor * mills_pos,
                  mu - correction_factor * mills_neg)

  # Now use e_cond in the confidence formula
  Cc = 2/1.7

  sigma2 = exp(sigma_e)^2 + exp(sigma_m +  sigmam_beta * interval)^2

  conf_mu = ifelse(resp == 1,
                   pnorm((1/(sqrt(1 + (Cc^2*1^2) / sigma2))) * (e_cond * 1 * Cc) / sigma2),
                   1-pnorm((1/(sqrt(1 + (Cc^2*1^2) / sigma2))) * (e_cond * 1 * Cc) / sigma2))

  conf_mu = ifelse(conf_mu > 0.999, 0.999, ifelse(conf_mu < 0.001,0.001,conf_mu))

  conf_mu = plogis(qlogis(conf_mu) + meta_bias + meta_bias_beta * interval)   # was interval[i]

  data.frame(
    sigmam_beta = sigmam_beta,
    meta_bias_beta = meta_bias_beta,
    X = X,
    interval = interval,
    ACC = ACC,
    resp = resp,
    c_mu = conf_mu,
    theta = theta
  ) %>% mutate(trial = 1:n())
}

# Fig 1C / supplement plot, laid out like the group posterior predictive check (Figure 3A):
# expected confidence after an up / down response (top) and P(up) (bottom) against signed coherence,
# at a short and a long interval. c_mu and theta are expected values, so there is no noise to show.
#   scenarios: "H1" (sigma_m changes with the interval), "H2" (bias changes; control), or both.
#   h1_slope: change in log sigma_m per s. Default: sigma_m halves from 2 to 5 s.
#   h2_slope: change in confidence bias (logit) per s. Default: +0.6 logit from 2 to 5 s.
#   base_size: text size in pt; 9 suits the 6.5 x 6 cm print size, e.g.
#     ggsave(file, plot, width = 6.5, height = 6, units = "cm", dpi = 300)
fig1_predictions = function(scenarios = c("H1", "H2"), h1_slope = log(0.5) / 3, h2_slope = 0.2,
                            windows = c(2, 5), reps = 60, seed = 1997, base_size = 9){
  scenarios = match.arg(scenarios, c("H1", "H2"), several.ok = TRUE)

  labels = c(H1 = sprintf("H1: sigma_m x %.2g from %g to %g s", exp(h1_slope * diff(range(windows))), min(windows), max(windows)),
             H2 = sprintf("H2: bias %+.2g logit from %g to %g s", h2_slope * diff(range(windows)), min(windows), max(windows)))

  sims = bind_rows(lapply(scenarios, function(sc)
    sim_trials_fix_pub(seed,
                       sigmam_beta = if (sc == "H1") h1_slope else 0,
                       meta_bias_beta = if (sc == "H2") h2_slope else 0,
                       interval_values = windows, reps = reps) %>%
      mutate(scenario = sc)))

  pred = bind_rows(
    sims %>%
      filter(interval == min(windows)) %>%               # P(up) does not depend on the interval
      group_by(scenario, X, interval) %>%
      summarize(mean = mean(theta), .groups = "drop") %>%
      mutate(variable = "Type-1", action = "choice"),
    sims %>%
      mutate(action = ifelse(resp == 1, "up", "down")) %>%
      group_by(scenario, X, interval, action) %>%
      summarize(mean = mean(c_mu), .groups = "drop") %>%
      mutate(variable = "Confidence")
  ) %>%
    mutate(variable = factor(variable, levels = c("Confidence", "Type-1"), labels = c("Confidence", "P(a=1)")),
           window = factor(paste0(interval, " s"), levels = paste0(windows, " s")),
           scenario = factor(scenario, levels = scenarios, labels = labels[scenarios]))

  plot = ggplot(pred, aes(x = X, y = mean, col = action, linetype = window, group = interaction(action, window))) +
    geom_line(linewidth = 0.4) +
    geom_point(aes(fill = action), shape = 21, col = "black", size = 0.9, stroke = 0.3) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
    # row facet labels on the left act as the y-axis labels (Confidence / P(a=1))
    facet_grid(variable ~ scenario, scales = "free_y", switch = "y") +
    scale_fill_manual(values = c(down = "#F8766D", up = "#00BFC4", choice = "grey50"), breaks = c("up", "down")) +
    scale_color_manual(values = c(down = "#F8766D", up = "#00BFC4", choice = "grey30"), breaks = c("up", "down")) +
    scale_linetype_manual(values = c("solid", "22")) +
    theme_classic(base_size = base_size) +
    guides(col = guide_legend(order = 1), fill = guide_legend(order = 1), linetype = guide_legend(order = 2)) +
    labs(x = "X", y = NULL, fill = NULL, col = NULL, linetype = NULL) +   # legend without titles; no key for the grey P(a=1) curve
    theme(strip.placement = "outside",
          strip.background = element_blank(),
          strip.text.y.left = element_text(size = base_size, angle = 90),
          # legend in the empty top-left corner of the P(a=1) panel
          legend.position = "inside",
          legend.position.inside = c(0.02, 0.47),
          legend.justification = c(0, 1),
          legend.box = "vertical",
          legend.spacing.y = unit(0, "cm"),
          legend.margin = margin(0, 0, 0, 0),
          legend.background = element_blank(),
          legend.key.size = unit(0.3, "cm"),
          legend.spacing.x = unit(0.1, "cm"),
          legend.title = element_text(size = base_size - 1),
          legend.text = element_text(size = base_size - 2))

  # a single scenario needs no column label
  if (length(scenarios) == 1) plot = plot + theme(strip.text.x = element_blank())

  list(plot = plot, pred = pred)
}
