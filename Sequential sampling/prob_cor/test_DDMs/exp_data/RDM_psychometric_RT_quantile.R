library(tidyverse)

data_path <- "/mnt/slow_scratch/Conf_database/Confidence Database/"

# ==============================================================================
# Load and preprocess each dataset
# Signed coherence: positive = rightward stimulus, negative = leftward
# resp_bin: 1 = chose right / chose stimulus=1 direction, 0 = other
# ==============================================================================

# ---- 1. Desender 2021 --------------------------------------------------------
# Stimulus: 0=left, 1=right  |  Response: 0/1  |  4 coherence levels
# Condition 0 = simultaneous (no separate RT_dec; use RT_decConf)
# Condition 1/2 = post-decisional (RT_dec available)
des2021 <- read.csv(paste0(data_path, "data_Desender_2021_Cognit.csv")) %>%
  filter(Training == 0) %>%
  mutate(
    rt = ifelse(Condition == 0, RT_decConf, RT_dec)
  ) %>%
  filter(is.finite(rt), rt > 0, is.finite(Response)) %>%
  mutate(
    dataset    = "Desender 2021",
    signed_coh = Coherence * (2 * Stimulus - 1),
    resp_bin   = as.numeric(Response)
  ) %>%
  select(Subj_idx, dataset, signed_coh, resp_bin, rt)

# ---- 2. Sherman unpub Expt2 --------------------------------------------------
# Stimulus: 0=left, 1=right  |  NoiseLevel = Gaussian SD (higher = harder)
# Condition 1-3: easy trials (~80% acc); Condition 4-6: hard trials (~60% acc)
# No explicit coherence; map easy/hard to representative values 0.8 / 0.6
sher <- read.csv(paste0(data_path, "data_Sherman_unpub_Expt2.csv")) %>%
  filter(is.finite(RT_dec), is.finite(Response)) %>%
  mutate(
    dataset    = "Sherman unpub Exp2",
    eff_coh    = ifelse(Condition %in% 1:3, 0.8, 0.6),  # easy / hard
    signed_coh = eff_coh * (2 * Stimulus - 1),
    resp_bin   = as.numeric(Response),
    rt         = RT_dec
  ) %>%
  select(Subj_idx, dataset, signed_coh, resp_bin, rt)

# ---- 3. Rausch 2014 ----------------------------------------------------------
# 360-degree motion direction task; joystick response
# Project onto left/right axis via sign(cos(angle))
# "Response = 1" defined as response pointing rightward (cos > 0)
rausch <- read.csv(paste0(data_path, "data_Rausch_2014.csv")) %>%
  filter(Training == 0, is.finite(RT_dec)) %>%
  mutate(
    dataset    = "Rausch 2014",
    stim_right = cos(Stimulus * pi / 180) > 0,
    resp_right = cos(Response * pi / 180) > 0,
    signed_coh = coherence * ifelse(stim_right, 1, -1),
    resp_bin   = as.numeric(resp_right),
    rt         = RT_dec
  ) %>%
  select(Subj_idx, dataset, signed_coh, resp_bin, rt)

# ==============================================================================
# Combine, clean, and label RT quantile groups (per-subject, per-dataset)
# ==============================================================================

all_data <- bind_rows(des2021, sher, rausch) %>%
  filter(is.finite(resp_bin), is.finite(rt), rt > 0)

# Assign all four RT quartiles per subject per dataset
all_data <- all_data %>%
  group_by(dataset, Subj_idx) %>%
  mutate(
    rt_group = case_when(
      rt <= quantile(rt, 0.25) ~ "Q1 (fastest)",
      rt <= quantile(rt, 0.50) ~ "Q2",
      rt <= quantile(rt, 0.75) ~ "Q3",
      TRUE                     ~ "Q4 (slowest)"
    )
  ) %>%
  ungroup()

# ==============================================================================
# Summarise: subject-level then group-level
# ==============================================================================

# Subject-level: mean P(resp=1) per [dataset, subject, signed_coh, rt_group]
subj_dat <- all_data %>%
  group_by(dataset, Subj_idx, signed_coh, rt_group) %>%
  summarise(p_resp1 = mean(resp_bin), n_trials = n(), .groups = "drop")

# Group-level: mean ± SE across subjects
grp_dat <- subj_dat %>%
  group_by(dataset, signed_coh, rt_group) %>%
  summarise(
    mean_p = mean(p_resp1),
    se_p   = sd(p_resp1) / sqrt(n()),
    n_subj = n(),
    .groups = "drop"
  )

# ==============================================================================
# Plot
# ==============================================================================

q_levels  <- c("Q1 (fastest)", "Q2", "Q3", "Q4 (slowest)")
rt_pal    <- c("Q1 (fastest)" = "#1E88E5", "Q2" = "#43A047",
               "Q3" = "#FB8C00", "Q4 (slowest)" = "#E53935")
fill_pal  <- rt_pal

subj_dat$rt_group <- factor(subj_dat$rt_group, levels = q_levels)
grp_dat$rt_group  <- factor(grp_dat$rt_group,  levels = q_levels)

# Consistent dataset ordering
dataset_order <- c("Desender 2021", "Sherman unpub Exp2", "Rausch 2014")
subj_dat$dataset <- factor(subj_dat$dataset, levels = dataset_order)
grp_dat$dataset  <- factor(grp_dat$dataset,  levels = dataset_order)

p <- ggplot() +

  # --- Subject-level thin lines and points ---
  geom_line(
    data = subj_dat,
    aes(x     = signed_coh,
        y     = p_resp1,
        color = rt_group,
        group = interaction(Subj_idx, rt_group)),
    alpha = 0.18, linewidth = 0.3
  ) +
  geom_point(
    data = subj_dat,
    aes(x = signed_coh, y = p_resp1, color = rt_group),
    alpha = 0.20, size = 0.8, shape = 16
  ) +

  # --- Group-level ribbon + line + points ---
  geom_ribbon(
    data = grp_dat,
    aes(x     = signed_coh,
        ymin  = mean_p - se_p,
        ymax  = mean_p + se_p,
        fill  = rt_group,
        group = rt_group),
    alpha = 0.20
  ) +
  geom_line(
    data = grp_dat,
    aes(x     = signed_coh,
        y     = mean_p,
        color = rt_group,
        group = rt_group),
    linewidth = 1.6
  ) +
  geom_point(
    data = grp_dat,
    aes(x = signed_coh, y = mean_p, color = rt_group),
    size = 3.5, shape = 21,
    fill = "white", stroke = 1.8
  ) +

  # --- Reference lines ---
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray55", linewidth = 0.4) +
  geom_vline(xintercept = 0,   linetype = "dashed", color = "gray55", linewidth = 0.4) +

  # --- Facets and scales ---
  facet_wrap(~ dataset, scales = "free_x", ncol = 3) +
  scale_color_manual(values = rt_pal,  name = "RT quantile") +
  scale_fill_manual( values = fill_pal, name = "RT quantile") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = scales::percent_format(accuracy = 1)) +

  labs(
    x        = "Signed coherence  (coherence \u00d7 stimulus direction)",
    y        = "P(response = 1  /  rightward)",
    title    = "Psychometric functions split by RT quartile",
    subtitle = paste0(
      "Thin = individual subjects  \u2022  Thick + ribbon = group mean \u00b1 SE\n",
      "RT quartiles computed per subject per dataset  \u2022  ",
      "Blue=Q1 (fastest), Green=Q2, Orange=Q3, Red=Q4 (slowest)\n",
      "Sherman: coherence proxy = easy (0.8) / hard (0.6)  \u2022  ",
      "Rausch: rightward defined via cos(direction)"
    )
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position    = "bottom",
    legend.key.width   = unit(1.5, "cm"),
    strip.background   = element_rect(fill = "gray92", color = "gray70"),
    strip.text         = element_text(face = "bold", size = 10),
    panel.grid.minor   = element_blank(),
    plot.subtitle      = element_text(size = 8, color = "gray40"),
    plot.title         = element_text(face = "bold")
  )

print(p)
