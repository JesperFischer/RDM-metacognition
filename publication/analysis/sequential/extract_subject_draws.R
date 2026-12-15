# Run on the cluster, in the rdm_seq work directory (where csv/standard_50 is):
#   Rscript extract_subject_draws.R
# Reads only the subject-level parameters needed for the posterior predictive checks
# (R/ppc.R, pp_hier_trialwise) from the full CSVs and saves them as a small rds
# (about 30 MB instead of several GB). Copy results/standard_50_subject_draws.rds to
# publication/analysis/fits/comp_model/standard/.

library(cmdstanr)
library(posterior)

files = list.files(file.path("csv", "standard_50"), pattern = "\\.csv$", full.names = TRUE)
pars = c("beta", "sigma_e", "sigma_k", "sigma_m", "meta_bias",
         "sigmam_beta", "meta_bias_beta", "c0", "c1", "confprec")

x = read_cmdstan_csv(files, variables = pars)
saveRDS(x$post_warmup_draws, file.path("results", "standard_50_subject_draws.rds"))
cat("saved", ndraws(x$post_warmup_draws), "draws of", nvariables(x$post_warmup_draws), "variables\n")
