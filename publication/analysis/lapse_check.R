# Does the clamped model converge when the lapse rate is kept?
#
# The lapse rate was removed at N = 15 because of non-convergence (pre-reg update 1); the clamp on
# the latent confidence mean was added later, at N = 30 (pre-reg update 2). This script checks
# whether the clamped model *with* the lapse rate meets the preregistered convergence criteria, and
# compares it to the confirmatory clamped model without lapse. Both are fitted to the same data
# (corrected exclusions) with identical sampler settings.

pacman::p_load(cmdstanr, tidyverse, posterior, loo, patchwork)
source(here::here("publication", "analysis", "R", "data.R"))
source(here::here("publication", "analysis", "R", "ppc.R"))
source(here::here("publication", "analysis", "R", "stan_helpers.R"))

# ------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------
data_dir = here::here("Sequential sampling", "Data")
n_subjects = c(15, 50)   # 15 = where the lapse model originally failed; 50 = final sample (uses all if fewer)

sampler = list(chains = 4, iter_sampling = 1000, iter_warmup = 1000,
               adapt_delta = 0.99, max_treedepth = 12, init = 0)   # as in "Sequential sampling/Run_all_models.R"

models = list(
  nolapse = list(file = here::here("Sequential sampling", "Stanmodels", "Hierarchical_nolapse_clamped_standard.stan"),
                 lapse = FALSE,
                 gm_names = c("beta","sigma_e","sigma_k","sigma_m","meta_bias","conf_prec","sigmam_beta","metabias_beta")),
  lapse   = list(file = here::here("publication", "analysis", "stan", "Hierarchical_lapse_clamped_standard.stan"),
                 lapse = TRUE,
                 gm_names = c("beta","sigma_e","sigma_k","sigma_m","meta_bias","lapse","conf_prec","sigmam_beta","metabias_beta"))
)

out_fits = file.path(fit_dir, "lapse_check")
out_dir = here::here("publication", "analysis", "results", "lapse_check")
dir.create(out_fits, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------
# Data (with the corrected exclusions)
# ------------------------------------------------------------------
prep = prepare_model_data(load_data(data_dir))
print(prep$exclusions, n = Inf)
dd_all = prep$data
all_ids = unique(dd_all$ID)

make_standata = function(dd){
  list(N = nrow(dd),
       S = length(unique(dd$ID)),
       S_id = as.numeric(as.factor(dd$ID)),
       a = dd$Y,
       C = dd$Confidence,
       X = dd$X * dd$D,
       XD = dd$X,
       ACC = dd$Correct,
       interval = dd$interval)
}

# ------------------------------------------------------------------
# Fit
# ------------------------------------------------------------------
results = list()

for(n in n_subjects){
  ids = all_ids[1:min(n, length(all_ids))]
  dd = dd_all %>% filter(ID %in% ids)

  for(m in names(models)){
    file = file.path(out_fits, paste0(m, "_clamped_", length(ids), ".rds"))

    if(file.exists(file)){
      fit = readRDS(file)
    }else{
      model = cmdstan_model(models[[m]]$file)
      fit = do.call(model$sample, c(list(data = make_standata(dd), refresh = 100,
                                         parallel_chains = sampler$chains), sampler))
      fit$save_object(file)
    }

    gm = fit$summary("gm") %>% mutate(parameter = models[[m]]$gm_names)
    draws_gm = function(name) as.numeric(as_draws_df(fit$draws(paste0("gm[", which(models[[m]]$gm_names == name), "]")))[[1]])

    results[[paste(m, length(ids))]] = list(
      model = m, n = length(ids), fit = fit, dd = dd,
      convergence = check_convergence(fit, c("gm", "tau_u")),
      group_means = gm,
      bf = tibble(parameter = c("sigmam_beta", "metabias_beta"),
                  BF = c(get_bf(prior = rnorm(4000, 0, 0.5), post = draws_gm("sigmam_beta")),
                         get_bf(prior = rnorm(4000, 0, 0.5), post = draws_gm("metabias_beta"))))
    )
  }
}

# ------------------------------------------------------------------
# Summaries
# ------------------------------------------------------------------
convergence = map_dfr(results, ~ mutate(.x$convergence, model = .x$model, n = .x$n))
print(convergence)

group_means = map_dfr(results, ~ mutate(.x$group_means, model = .x$model, n = .x$n)) %>%
  select(model, n, parameter, mean, q5, q95, rhat, ess_bulk)
print(group_means, n = Inf)

bayes_factors = map_dfr(results, ~ mutate(.x$bf, model = .x$model, n = .x$n))
print(bayes_factors)

# Posterior predictive checks evaluated at the observed trials
for(r in results){
  pp = pp_hier_trialwise(r$fit, r$dd, n_bins = 10, lapse = models[[r$model]]$lapse)
  ggsave(file.path(out_dir, paste0("pp_", r$model, "_", r$n, ".png")), pp$group_plot, width = 8, height = 7, dpi = 300)
}

# Predictive performance at the largest N (both models fitted to identical data)
n_max = max(map_dbl(results, "n"))
loo_nolapse = results[[paste("nolapse", n_max)]]$fit$loo(variables = "log_lik")
loo_lapse   = results[[paste("lapse", n_max)]]$fit$loo(variables = "log_lik")
loo_comparison = loo::loo_compare(list(nolapse = loo_nolapse, lapse = loo_lapse))
print(loo_comparison)

saveRDS(list(convergence = convergence, group_means = group_means, bayes_factors = bayes_factors,
             loo_comparison = loo_comparison, exclusions = prep$exclusions),
        file.path(out_dir, "lapse_check_summary.rds"))
