# Fits the confirmatory model to the first n participants with one prior width.
# Usage: Rscript fit_seq.R <prior> <n>
#   prior: standard (N(0, 0.5), preregistered), wide, narrow, supernarrow, superdupernarrow
#   n: number of participants (15, 20, ..., 50)
# Run from the folder that contains seq_data.rds and stan/.

args = commandArgs(trailingOnly = TRUE)
prior = args[1]
n = as.integer(args[2])
iter = if (length(args) > 2) as.integer(args[3]) else 1000   # 3rd argument only for quick tests

library(cmdstanr)
library(posterior)
if (nzchar(Sys.getenv("CMDSTAN"))) set_cmdstan_path(Sys.getenv("CMDSTAN"))   # conda's cmdstan

prior_sd = c(standard = 0.5, wide = 1, narrow = 0.25, supernarrow = 0.05, superdupernarrow = 0.01)[[prior]]

d = readRDS("seq_data.rds")
dd = d$data[d$data$ID %in% d$id_order[1:n], ]

# same data list as the as-run analysis (Sequential sampling/Run_all_models.R)
standata = list(N = nrow(dd),
                S = length(unique(dd$ID)),
                S_id = as.numeric(factor(dd$ID, levels = d$id_order[1:n])),
                a = dd$Y,
                C = dd$Confidence,
                X = dd$X * dd$D,
                XD = dd$X,
                ACC = dd$Correct,
                interval = dd$interval)

model = cmdstan_model(file.path("stan", paste0("Hierarchical_nolapse_clamped_", prior, ".stan")),
                      dir = "stan")

csv_dir = file.path("csv", paste0(prior, "_", n))
dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)

fit = model$sample(data = standata,
                   chains = 4,
                   parallel_chains = 4,
                   iter_warmup = iter,
                   iter_sampling = iter,
                   adapt_delta = 0.99,
                   max_treedepth = 12,
                   init = 0,
                   refresh = 200,
                   output_dir = csv_dir)

# keep only what the sequential analysis needs (the full CSVs stay in csv/ on the cluster)
gm = fit$draws(c("gm", "tau_u"), format = "draws_df")
diag = fit$diagnostic_summary()
summ = fit$summary(c("gm", "tau_u"))

slope_sigma_m = gm$`gm[7]`
slope_bias = gm$`gm[8]`
bf10 = function(draws) dnorm(0, 0, prior_sd) / logspline::dlogspline(0, logspline::logspline(draws))

res = list(prior = prior, prior_sd = prior_sd, n = n, n_trials = nrow(dd),
           ids = d$id_order[1:n],
           bf10_sigma_m = bf10(slope_sigma_m),
           bf10_bias = bf10(slope_bias),
           draws = gm, summary = summ, diagnostics = diag,
           time = fit$time())

dir.create("results", showWarnings = FALSE)
saveRDS(res, file.path("results", paste0(prior, "_", n, ".rds")))

# The CSVs hold all trial-level quantities (several GB per fit). Keep them only for the
# preregistered prior at the full sample, which is needed for posterior predictive checks.
if (!(prior == "standard" && n == 50)) unlink(csv_dir, recursive = TRUE)

cat("done:", prior, n, " BF10 sigma_m slope =", res$bf10_sigma_m, " BF10 bias slope =", res$bf10_bias, "\n")
print(diag)
