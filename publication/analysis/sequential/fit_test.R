# Fits an alternative model (stan/<model>.stan) to all 50 participants with the same data and sampler
# settings as the preregistered model, and computes PSIS-LOO from its trial-level log likelihoods
# (log_lik = choice + confidence, and the two parts separately) for the model comparison.
# Usage: Rscript fit_test.R <model> [iter]
#   model: file name in stan/ without .stan, e.g. test
#   iter:  warmup = sampling iterations per chain (default 1000)
# Run from the folder that contains seq_data.rds and stan/. Needs the R package loo.

args = commandArgs(trailingOnly = TRUE)
model_name = args[1]
iter = if (length(args) > 1) as.integer(args[2]) else 1000

library(cmdstanr)
library(posterior)
library(loo)
if (nzchar(Sys.getenv("CMDSTAN"))) set_cmdstan_path(Sys.getenv("CMDSTAN"))

d = readRDS("seq_data.rds")
dd = d$data

# same data list as fit_seq.R
standata = list(N = nrow(dd),
                S = length(unique(dd$ID)),
                S_id = as.numeric(factor(dd$ID, levels = d$id_order)),
                a = dd$Y,
                C = dd$Confidence,
                X = dd$X * dd$D,
                XD = dd$X,
                ACC = dd$Correct,
                interval = dd$interval)

model = cmdstan_model(file.path("stan", paste0(model_name, ".stan")), dir = "stan")

csv_dir = file.path("csv", paste0(model_name, "_50"))
dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)

fit = model$sample(data = standata,
                   chains = 4,
                   parallel_chains = 4,
                   iter_warmup = iter,
                   iter_sampling = iter,
                   adapt_delta = 0.99,
                   max_treedepth = 12,
                   init = 0,
                   refresh = 100,
                   output_dir = csv_dir)

# PSIS-LOO for the joint log likelihood and for choices and confidence separately
loo_of = function(var) {
  ll = fit$draws(var, format = "draws_array")
  loo(ll, r_eff = relative_eff(exp(ll)), cores = 4)
}

res = list(model = model_name, n_trials = nrow(dd), ids = d$id_order,
           draws = fit$draws(c("gm", "tau_u"), format = "draws_df"),
           summary = fit$summary(c("gm", "tau_u")),
           diagnostics = fit$diagnostic_summary(),
           time = fit$time(),
           loo = loo_of("log_lik"),
           loo_bin = loo_of("log_lik_bin"),
           loo_conf = loo_of("log_lik_conf"))

dir.create("results", showWarnings = FALSE)
saveRDS(res, file.path("results", paste0(model_name, "_50.rds")))

cat("done:", model_name, "\n")
print(res$diagnostics)
print(res$loo)
