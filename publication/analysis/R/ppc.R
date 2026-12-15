# Requires tidyverse and posterior.

# Posterior predictive check evaluated at the observed trials.
#
# Every observed trial gets a prediction from its own subject's parameters, its own signed
# coherence and interval, and (for confidence) its observed action. Predictions are then binned
# and averaged exactly like the observed data. This replaces the comparison in pp_hier_nolapse(),
# where (1) each subject's curve is evaluated on a common grid from -1 to 1 (extrapolating beyond
# the coherences that subject was shown) and then averaged over subjects, while the observed bins
# only contain the subjects that were actually shown those coherences; and (2) the predicted
# confidence is the location of the ordered beta distribution rather than its expected value
# (which also depends on the cutpoints, i.e. the probability of 0 and 1 ratings).
#
# Use lapse = TRUE for models with a lapse parameter.
#
# weighting (group plot and table only):
#   "trial"   - all trials in a bin are pooled across participants (trial-weighted means);
#               intervals for the data: Beta(k+1, n-k+1) for choices, +-2 SE over trials for confidence.
#   "subject" - data and predictions are first averaged within each participant and bin, then
#               across participants, so every participant counts equally; intervals for the data:
#               95% interval from trial noise only. The participants are the fitted ones, so the
#               differences between them are not uncertainty here: the within-participant variance
#               is pooled over participant x coherence-level cells in the bin (cells with >= 2 trials),
#               and SE = sqrt(sum_i s2 / n_i) / N for the mean of N participant means.
#
# type:
#   "expected"  - per draw, the expected choice probability and expected confidence of each trial
#                 are averaged; the ribbon only shows parameter uncertainty.
#   "replicate" - per draw, a replicated data set is simulated at the observed trials (choice ~
#                 Bernoulli; confidence ~ ordered beta given the observed action, the trial's
#                 coherence and interval) and summarised like the data; the ribbon is the posterior
#                 predictive interval of the binned means, so it includes trial-level noise. The
#                 data are then shown as points without error bars. Needs "confprec" in the draws.
#
# group_x (group plot and table):
#   "bins"   - signed coherence pooled over participants and cut into n_bins equal-width bins.
#   "levels" - each participant's own staircase level: the rank of |coherence| within the
#              participant (1 = lowest target accuracy), signed by the motion direction (D; also
#              used for 0% coherence), so X_bin runs from -5 to 5 and every participant contributes
#              to every point. Needs D in dd.
#
# sub_x (participant plots, sub_plots):
#   "bins"   - each participant's signed coherence is cut into n_bins equal-width bins.
#   "levels" - each participant's own coherence levels are used as they are (no binning).
pp_hier_trialwise = function(fit, dd, n_bins = 10, n_draws = 200, lapse = FALSE, seed = 123,
                             weighting = c("trial", "subject"), type = c("expected", "replicate"),
                             sub_x = c("bins", "levels"), group_x = c("bins", "levels")){
  
  weighting = match.arg(weighting)
  type = match.arg(type)
  sub_x = match.arg(sub_x)
  group_x = match.arg(group_x)
  
  set.seed(seed)
  Cc = 2/1.7
  S_id = as.numeric(as.factor(dd$ID))   # same subject indexing as in the Stan data
  
  pars = c("beta","sigma_e","sigma_k","sigma_m","meta_bias","sigmam_beta","meta_bias_beta","c0","c1")
  if(lapse) pars = c(pars, "lapse")
  if(type == "replicate") pars = c(pars, "confprec")
  
  draws = unclass(posterior::as_draws_matrix(fit$draws(pars)))
  idx = sample(seq_len(nrow(draws)), min(n_draws, nrow(draws)))
  
  pred = lapply(idx, function(d){
    g = function(p) as.numeric(draws[d, paste0(p, "[", S_id, "]")])
    
    se = exp(g("sigma_e"))
    sk = exp(g("sigma_k"))
    sm = exp(g("sigma_m") + g("sigmam_beta") * dd$interval)
    
    mu = dd$X - (plogis(g("beta")) - 0.5) * 2
    sigma1 = sqrt(se^2 + sk^2)
    z = mu / sigma1
    
    p_up = pnorm(z)
    if(lapse){
      gam = plogis(g("lapse"))
      p_up = gam / 2 + (1 - gam) * p_up
    }
    
    sigma2 = se^2 + sm^2
    K = 1 / sqrt(1 + Cc^2 / sigma2)
    mills_up = exp(dnorm(z, log = TRUE) - pnorm(z, log.p = TRUE))
    mills_down = exp(dnorm(z, log = TRUE) - pnorm(-z, log.p = TRUE))
    
    conf_up = pnorm(((mu + se^2 / sigma1 * mills_up) * Cc / sigma2) * K)
    conf_down = 1 - pnorm(((mu - se^2 / sigma1 * mills_down) * Cc / sigma2) * K)
    theta_conf = ifelse(dd$Y == 1, conf_up, conf_down)
    theta_conf = pmin(pmax(theta_conf, 0.001), 0.999)
    
    m = qlogis(theta_conf) + g("meta_bias") + g("meta_bias_beta") * dd$interval
    p_one = plogis(m - g("c1"))
    p_mid = plogis(m - g("c0")) - p_one
    
    if(type == "expected"){
      # expected value of the ordered beta distribution
      return(data.frame(trial = seq_len(nrow(dd)), draw = d, p_up = p_up, conf = p_one + p_mid * plogis(m)))
    }
    
    # one replicated data set: choice ~ Bernoulli(p_up); confidence (given the observed action) is
    # 1 with p_one, in (0, 1) with p_mid (then Beta(mu * kappa, (1 - mu) * kappa)), and 0 otherwise
    n = nrow(dd)
    kappa = exp(g("confprec"))
    mu_c = plogis(m)
    u = runif(n)
    conf_rep = ifelse(u < p_one, 1,
                      ifelse(u < p_one + p_mid, rbeta(n, mu_c * kappa, (1 - mu_c) * kappa), 0))
    data.frame(trial = seq_len(n), draw = d, p_up = rbinom(n, 1, p_up), conf = conf_rep)
  }) %>% bind_rows()
  
  bin_centers = function(x, n_bins){
    breaks = seq(min(x), max(x), length.out = n_bins + 1)
    centers = (head(breaks, -1) + tail(breaks, -1)) / 2
    centers[cut(x, breaks, labels = FALSE, include.lowest = TRUE)]
  }
  
  trials = dd %>% 
    mutate(trial = row_number(),
           action = ifelse(Y == 1, "up", "down"),
           X_bin = bin_centers(X, n_bins)) %>% 
    group_by(ID) %>% 
    mutate(X_bin_sub = if (sub_x == "levels") X else bin_centers(X, n_bins),
           X_bin = if (group_x == "levels") dense_rank(round(abs(X), 6)) * ifelse(X != 0, sign(X), D) else X_bin) %>% 
    ungroup() %>% 
    select(trial, ID, X, X_bin, X_bin_sub, action, Y, Confidence)
  
  pred = pred %>% left_join(trials, by = "trial")
  
  summarise_pp = function(group_vars){
    
    obs = bind_rows(
      trials %>% 
        group_by(across(all_of(group_vars))) %>% 
        summarize(variable = "Type-1", action = "choice",
                  n_subjects = n_distinct(ID),
                  mean = mean(Y),
                  q5 = qbeta(0.025, sum(Y) + 1, n() - sum(Y) + 1),
                  q95 = qbeta(0.975, sum(Y) + 1, n() - sum(Y) + 1),
                  .groups = "drop"),
      trials %>% 
        group_by(across(all_of(c(group_vars, "action")))) %>% 
        summarize(variable = "Confidence",
                  n_subjects = n_distinct(ID),
                  mean = mean(Confidence),
                  q5 = pmax(mean - 2 * sd(Confidence) / sqrt(n()), 0),
                  q95 = pmin(mean + 2 * sd(Confidence) / sqrt(n()), 1),
                  .groups = "drop")
    )
    
    prd = bind_rows(
      pred %>% 
        group_by(across(all_of(c(group_vars, "draw")))) %>% 
        summarize(value = mean(p_up), .groups = "drop") %>% 
        mutate(variable = "Type-1", action = "choice"),
      pred %>% 
        group_by(across(all_of(c(group_vars, "action", "draw")))) %>% 
        summarize(value = mean(conf), .groups = "drop") %>% 
        mutate(variable = "Confidence")
    ) %>% 
      group_by(across(all_of(c(group_vars, "variable", "action")))) %>% 
      summarize(mean = mean(value),
                q5 = quantile(value, 0.025),
                q95 = quantile(value, 0.975),
                .groups = "drop")
    
    list(obs = obs, pred = prd)
  }
  
  # average within participant x bin first, then across participants (each participant counts once)
  summarise_pp_subject = function(group_vars){
    
    # mean of participant means with a 95% interval from trial noise only (see header)
    obs_subject = function(gv, yvar){
      s2 = trials %>% 
        group_by(across(all_of(c(gv, "ID", "X")))) %>% 
        summarize(n_c = n(), s2_c = if (n() > 1) var(.data[[yvar]]) else NA_real_, .groups = "drop") %>% 
        group_by(across(all_of(gv))) %>% 
        summarize(s2 = sum((n_c - 1) * s2_c, na.rm = TRUE) / sum(n_c - 1), .groups = "drop")
      trials %>% 
        group_by(across(all_of(c(gv, "ID")))) %>% 
        summarize(value = mean(.data[[yvar]]), n_i = n(), .groups = "drop") %>% 
        left_join(s2, by = gv) %>% 
        group_by(across(all_of(gv))) %>% 
        summarize(n_subjects = n(),
                  mean = mean(value),
                  se = sqrt(sum(s2 / n_i)) / n(),
                  .groups = "drop") %>% 
        mutate(q5 = mean - 1.96 * se, q95 = mean + 1.96 * se)
    }
    
    obs = bind_rows(
      obs_subject(group_vars, "Y") %>% mutate(variable = "Type-1", action = "choice"),
      obs_subject(c(group_vars, "action"), "Confidence") %>% mutate(variable = "Confidence")
    )
    
    prd = bind_rows(
      pred %>% 
        group_by(across(all_of(c(group_vars, "ID", "draw")))) %>% 
        summarize(value = mean(p_up), .groups = "drop") %>% 
        mutate(variable = "Type-1", action = "choice"),
      pred %>% 
        group_by(across(all_of(c(group_vars, "action", "ID", "draw")))) %>% 
        summarize(value = mean(conf), .groups = "drop") %>% 
        mutate(variable = "Confidence")
    ) %>% 
      group_by(across(all_of(c(group_vars, "variable", "action", "draw")))) %>% 
      summarize(value = mean(value), .groups = "drop") %>% 
      group_by(across(all_of(c(group_vars, "variable", "action")))) %>% 
      summarize(mean = mean(value),
                q5 = quantile(value, 0.025),
                q95 = quantile(value, 0.975),
                .groups = "drop")
    
    list(obs = obs, pred = prd)
  }
  
  plot_pp = function(obs, prd, xvar){
    ggplot() +
      geom_ribbon(data = prd, aes(x = .data[[xvar]], ymin = q5, ymax = q95, fill = action), alpha = 0.4) +
      geom_line(data = prd, aes(x = .data[[xvar]], y = mean, col = action)) +
      geom_pointrange(data = obs, aes(x = .data[[xvar]], y = mean, ymin = q5, ymax = q95, fill = action),
                      shape = 21, col = "black") +
      geom_vline(xintercept = 0, linetype = 2) +
      facet_wrap(~variable, ncol = 1, scales = "free_y") +
      scale_fill_manual(values = c(down = "#F8766D", up = "#00BFC4", choice = "grey50")) +
      scale_color_manual(values = c(down = "#F8766D", up = "#00BFC4", choice = "grey30")) +
      theme_classic(base_size = 14) +
      labs(x = "Signed Stimulus (XD)", y = "P(a=1) Or Confidence", fill = "action", col = "action")
  }
  
  group = if (weighting == "subject") summarise_pp_subject("X_bin") else summarise_pp("X_bin")
  # with replicated data the ribbon already contains the sampling noise, so the data are plotted as points
  if (type == "replicate") group$obs = group$obs %>% mutate(q5 = mean, q95 = mean)
  group_plot = plot_pp(group$obs, group$pred, "X_bin") +
    geom_text(data = group$obs %>% filter(variable == "Type-1"),
              aes(x = X_bin, y = 1.05, label = n_subjects), size = 3) +
    labs(subtitle = paste0("Numbers: participants per bin; points: data; ribbons: 95% ",
                           if (type == "replicate") "posterior predictive interval (replicated data)" else "posterior interval of the expected value",
                           if (weighting == "subject") "\nAveraged within participant, then across participants" else "",
                           if (weighting == "subject" && type == "expected") "; error bars: 95% interval from trial noise only" else "")) +
    theme(plot.subtitle = element_text(size = 10))
  
  subj = summarise_pp(c("ID", "X_bin_sub"))
  sub_plots = lapply(unique(dd$ID), function(id){
    plot_pp(subj$obs %>% filter(ID == id), subj$pred %>% filter(ID == id), "X_bin_sub") + ggtitle(id)
  })
  names(sub_plots) = unique(dd$ID)
  
  table = full_join(group$obs %>% rename(obs_mean = mean, obs_q5 = q5, obs_q95 = q95),
                    group$pred %>% rename(pred_mean = mean, pred_q5 = q5, pred_q95 = q95),
                    by = c("X_bin", "variable", "action"))
  
  return(list(group_plot = group_plot, sub_plots = sub_plots, table = table))
}
