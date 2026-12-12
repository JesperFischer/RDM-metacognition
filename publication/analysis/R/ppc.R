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
pp_hier_trialwise = function(fit, dd, n_bins = 10, n_draws = 200, lapse = FALSE, seed = 123){
  
  set.seed(seed)
  Cc = 2/1.7
  S_id = as.numeric(as.factor(dd$ID))   # same subject indexing as in the Stan data
  
  pars = c("beta","sigma_e","sigma_k","sigma_m","meta_bias","sigmam_beta","meta_bias_beta","c0","c1")
  if(lapse) pars = c(pars, "lapse")
  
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
    
    # expected value of the ordered beta distribution
    m = qlogis(theta_conf) + g("meta_bias") + g("meta_bias_beta") * dd$interval
    p_one = plogis(m - g("c1"))
    p_mid = plogis(m - g("c0")) - p_one
    
    data.frame(trial = seq_len(nrow(dd)), draw = d, p_up = p_up, conf = p_one + p_mid * plogis(m))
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
    mutate(X_bin_sub = bin_centers(X, n_bins)) %>% 
    ungroup() %>% 
    select(trial, ID, X_bin, X_bin_sub, action, Y, Confidence)
  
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
                  q5 = mean - 2 * sd(Confidence) / sqrt(n()),
                  q95 = mean + 2 * sd(Confidence) / sqrt(n()),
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
  
  group = summarise_pp("X_bin")
  group_plot = plot_pp(group$obs, group$pred, "X_bin") +
    geom_text(data = group$obs %>% filter(variable == "Type-1"),
              aes(x = X_bin, y = 1.05, label = n_subjects), size = 3) +
    labs(subtitle = "Numbers: participants per bin; points: data; ribbons: 95% posterior interval") +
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
