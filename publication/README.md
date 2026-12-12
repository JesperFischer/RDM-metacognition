# Publication

Analyses for the paper. The sequential-sampling analysis as it was run during data collection
is kept unchanged in `../Sequential sampling/`; everything here starts from the same raw data
(`Sequential sampling/Data`, not in the repository).

```
analysis/
  R/data.R              load_data(), prepare_model_data(): raw data and exclusions
  R/stan_helpers.R      fit_hier() and summaries for the hierarchical Stan models
  R/ppc.R               pp_hier_trialwise(): posterior predictive check at the observed trials
  stan/                 hand-written Stan models
  positive_controls.R   staircase, targeted accuracies, confidence and visibility checks
  lapse_check.R         clamped confirmatory model with vs. without the lapse rate
  fits/                 cached model fits (not in the repository)
  results/              reports and figures
```

Exclusions (`prepare_model_data()`) follow the preregistration: trials with RT < 150 ms are
no-response trials and are removed; participants with > 30% no-response trials (no decision,
no rating, or RT < 150 ms) or < 60% accuracy are excluded, both computed over all main-task
trials. In addition, high-coherence trials are removed for sub001 and sub010 (dotlife
staircase bug) and the final block for sub030 (not completed).
