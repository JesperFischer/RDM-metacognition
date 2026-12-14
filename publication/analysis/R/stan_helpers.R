# Helpers for fitting and summarising the hand-written Stan models.
# Requires cmdstanr, posterior and tidyverse.

stan_dir = here::here("publication", "analysis", "stan")
fit_dir = here::here("publication", "analysis", "fits")

sampler_defaults = list(chains = 4, parallel_chains = 4,
                        iter_warmup = 1000, iter_sampling = 1000,
                        adapt_delta = 0.99, max_treedepth = 12,
                        init = 0, refresh = 200)

# Fit one of the hierarchical regression models in stan/ (hier_bernoulli_logit, hier_normal,
# hier_ordbeta). The design matrix is built from a one-sided formula; every coefficient gets a
# subject-level deviation (full random-effects structure). Fits are cached in fits/<name>.rds;
# use refit = TRUE to refit.
#
# For hier_ordbeta, `group` names the column(s) defining the units that get their own precision
# and cutpoints (default: the subject id).
#
# Returns list(fit, coef_names, X, prior_mu_mean, prior_mu_sd).
fit_hier = function(model_name, data, formula, y, name,
                    prior_mu_mean = 0, prior_mu_sd = 1, prior_tau_sd = 1,
                    X_pred = NULL, n_sim = 200, id = "ID", group = id,
                    sampler = list(), refit = FALSE){

  X = model.matrix(formula, data)
  stopifnot("missing values in predictors" = nrow(X) == nrow(data),
            "missing values in outcome" = !anyNA(data[[y]]))
  K = ncol(X)
  rep_k = function(v) if (length(v) == 1) rep(v, K) else v

  standata = list(N = nrow(X), S = dplyr::n_distinct(data[[id]]), K = K,
                  subj = as.integer(factor(data[[id]])),
                  X = X, y = data[[y]],
                  prior_mu_mean = rep_k(prior_mu_mean),
                  prior_mu_sd = rep_k(prior_mu_sd),
                  prior_tau_sd = rep_k(prior_tau_sd))

  if (model_name == "hier_bernoulli_logit") {
    standata$y = as.integer(standata$y)
    if (is.null(X_pred)) X_pred = matrix(0, 0, K)
    standata$M = nrow(X_pred)
    standata$X_pred = X_pred
    standata$n_sim = n_sim
  }
  
  if (model_name == "hier_ordbeta") {
    grp = interaction(data[group], drop = TRUE)
    standata$G = nlevels(grp)
    standata$grp = as.integer(grp)
  }

  # The cache stores the Stan data (incl. priors) with the fit; if either changed, the model is refit,
  # so Bayes factors are never computed against a prior the cached fit did not use.
  file = file.path(fit_dir, paste0(name, ".rds"))
  cached = if (file.exists(file) && !refit) readRDS(file) else NULL
  if (!is.null(cached) && is.list(cached) && !is.null(cached$standata) &&
      isTRUE(all.equal(cached$standata, standata, check.attributes = FALSE))) {
    fit = cached$fit
  } else {
    if (!is.null(cached)) message(name, ": data or priors changed since the cached fit; refitting")
    model = cmdstanr::cmdstan_model(file.path(stan_dir, paste0(model_name, ".stan")))
    fit = do.call(model$sample, c(list(data = standata), modifyList(sampler_defaults, sampler)))
    fit$draws()   # load draws into memory before saving
    dir.create(fit_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(list(fit = fit, standata = standata), file)
  }

  list(fit = fit, coef_names = colnames(X), X = X,
       prior_mu_mean = standata$prior_mu_mean, prior_mu_sd = standata$prior_mu_sd)
}

# Posterior draws of the group-level coefficients (mu), named by design-matrix column
mu_draws = function(h){
  d = posterior::as_draws_matrix(h$fit$draws("mu"))
  d = matrix(as.numeric(d), nrow = nrow(d))
  colnames(d) = h$coef_names
  d
}

# Summary of a group-level effect: a single coefficient, c("acc_c" = 1), or a linear combination,
# e.g. c("coh_z" = 1, "coh_z:acc_c" = 0.5) for the coherence slope on correct trials.
#  - mean, 95% HDI, P(effect > 0)
#  - BF10 (effect != 0 vs. effect = 0), Savage-Dickey: prior density at 0 / posterior density at 0.
#    The prior on each group mean is normal and independent, so the prior of any linear combination
#    is normal with mean sum(w * m) and sd sqrt(sum(w^2 * s^2)) (exact). The posterior density at 0
#    is estimated with logspline, as in the sequential-sampling analysis. When 0 lies far in the
#    tail of the posterior the estimate is unreliable, so BF10 is reported as "> 1000" / "< 1/1000".
effect_summary = function(h, weights, ci = 0.95){
  if (is.character(weights)) weights = setNames(rep(1, length(weights)), weights)
  d = mu_draws(h)
  stopifnot("unknown coefficient" = all(names(weights) %in% colnames(d)))
  x = as.numeric(d[, names(weights), drop = FALSE] %*% weights)
  k = match(names(weights), h$coef_names)
  prior_mean = sum(weights * h$prior_mu_mean[k])
  prior_sd = sqrt(sum(weights^2 * h$prior_mu_sd[k]^2))
  hdi = HDInterval::hdi(x, credMass = ci)
  post0 = logspline::dlogspline(0, logspline::logspline(x))
  prior0 = dnorm(0, prior_mean, prior_sd)
  tibble::tibble(mean = mean(x), hdi_lower = unname(hdi[1]), hdi_upper = unname(hdi[2]),
                 p_positive = mean(x > 0),
                 bf10 = prior0 / post0,
                 prior = sprintf("N(%.3g, %.3g)", prior_mean, prior_sd))
}

format_bf = function(bf){
  ifelse(bf > 1000, "> 1000",
         ifelse(bf < 1 / 1000, "< 1/1000",
                ifelse(bf >= 1, sprintf("%.2f", bf), sprintf("1/%.2f", 1 / bf))))
}

# Text for the paper: posterior mean, 95% HDI, P(β > 0), BF10
report_effect = function(h, weights, digits = 2){
  s = effect_summary(h, weights)
  fmt = paste0("β = %.", digits, "f, 95%% HDI [%.", digits, "f, %.", digits, "f], P(β > 0) = %.3f, BF10 = %s")
  sprintf(fmt, s$mean, s$hdi_lower, s$hdi_upper, s$p_positive, format_bf(s$bf10))
}

# Table of all group-level coefficients of a model
coef_table = function(h){
  purrr::map_dfr(h$coef_names, ~ dplyr::mutate(effect_summary(h, .x), term = .x, .before = 1))
}

# Preregistered convergence criteria, applied to the group-level parameters
check_convergence = function(fit, variables = c("mu", "tau")){
  s = fit$summary(variables, "rhat", "ess_bulk", "ess_tail")
  d = fit$diagnostic_summary(quiet = TRUE)
  tibble::tibble(max_rhat = max(s$rhat),
                 min_ess_bulk = min(s$ess_bulk),
                 min_ess_tail = min(s$ess_tail),
                 divergences = sum(d$num_divergent),
                 treedepth_hits = sum(d$num_max_treedepth),
                 converged = max_rhat < 1.03 & min_ess_bulk > 400 & min_ess_tail > 400 &
                   divergences == 0 & treedepth_hits == 0)
}

# Savage-Dickey density ratio as used in the sequential-sampling analysis
# (copied unchanged from "Sequential sampling/utility.R")
get_bf = function(prior,post){
  library(logspline)
  post_fit  <- logspline(post)
  prior_fit <- logspline(prior)

  post_at_0  <- dlogspline(0, post_fit)
  prior_at_0 <- dlogspline(0, prior_fit)

  BF_01 <- prior_at_0 / post_at_0

  return(BF_01)
}
