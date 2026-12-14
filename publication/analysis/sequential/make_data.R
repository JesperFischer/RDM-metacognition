# Builds the data for the sequential-sampling refit (run locally, where the raw data are).
# Uses the corrected exclusions in R/data.R. Participants are kept in recruitment order
# (subject number), so "the first n participants" matches the order of data collection.

library(tidyverse)
source(here::here("publication", "analysis", "R", "data.R"))

df = load_data(here::here("Sequential sampling", "Data"), trialtypes = "Main")
prep = prepare_model_data(df, min_rt = 0.150)

dd = prep$data %>%
  arrange(subject) %>%
  select(ID, subject, X, D, Y, Correct, RT, Confidence, interval)

id_order = unique(dd$ID)

saveRDS(list(data = dd, id_order = id_order, exclusions = prep$exclusions),
        here::here("publication", "analysis", "sequential", "seq_data.rds"))

cat("participants:", length(id_order), " trials:", nrow(dd), "\n")
print(prep$exclusions %>% filter(excluded))
