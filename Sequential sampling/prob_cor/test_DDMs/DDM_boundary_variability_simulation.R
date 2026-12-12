library(tidyverse)

set.seed(42)

# ==============================================================================
# Parameters
# ==============================================================================
delta     <- 5.0     # drift coefficient  (v = delta * coherence * direction)
a         <- 1.0     # mean absorbing boundary
sigma     <- 1.0     # within-trial diffusion noise
t0        <- 0.3     # non-decision time (s)

sigma_a_fixed <- 0.0   # Variant 1: no trial-to-trial boundary variability
sigma_a_var   <- 0.5   # Variant 2: trial-to-trial boundary SD
a_min         <- 0.15  # minimum boundary (keep positive)

dt        <- 0.01
max_time  <- 10.0
max_steps <- ceiling(max_time / dt)

coh_levels <- c(0.05, 0.1, 0.2, 0.4)
directions <- c(-1L, 1L)
n_per_cond <- 8000    # trials per (coherence × direction)

# ==============================================================================
# Euler-Maruyama absorbing-boundary simulation
#
# Drift is always fixed at v = delta * coh * dir (no inter-trial drift noise).
# Boundary a_i is either constant or drawn per trial from:
#   a_i ~ TruncNormal(a, sigma_a, lower = a_min)
#
# The key prediction:
#   Variable boundary → fast trials crossed a LOW boundary (less evidence)
#                       slow trials crossed a HIGH boundary (more evidence)
#   → Q4 (slowest) should be steepest  [opposite of drift variability]
# ==============================================================================
simulate_ddm_varboundary <- function(sigma_a) {

  conditions     <- expand.grid(coh = coh_levels, dir = directions)
  N              <- n_per_cond * nrow(conditions)
  signed_coh_vec <- rep(conditions$coh * conditions$dir, each = n_per_cond)

  # Fixed drift — no eta
  v_trial <- delta * signed_coh_vec

  # Trial-level boundaries (truncated normal, lower = a_min)
  if (sigma_a > 0) {
    a_trial <- pmax(a_min, rnorm(N, a, sigma_a))
  } else {
    a_trial <- rep(a, N)
  }

  x      <- numeric(N)
  rt     <- rep(NA_real_, N)
  resp   <- rep(NA_integer_, N)
  active <- rep(TRUE, N)

  message(sprintf("  Simulating %d trials (sigma_a = %.2f) ...", N, sigma_a))

  for (step in seq_len(max_steps)) {
    if (!any(active)) break
    idx    <- which(active)
    x[idx] <- x[idx] + v_trial[idx] * dt +
               rnorm(length(idx), 0, sigma * sqrt(dt))

    hit_up <- active & (x >=  a_trial)
    hit_lo <- active & (x <= -a_trial)

    rt[hit_up]   <- step * dt + t0
    resp[hit_up] <- 1L
    rt[hit_lo]   <- step * dt + t0
    resp[hit_lo] <- 0L
    active[hit_up | hit_lo] <- FALSE
  }

  # Trials that never crossed: resolve by final position
  left <- is.na(rt)
  resp[left] <- as.integer(x[left] >= 0)
  rt[left]   <- max_time + t0

  data.frame(signed_coh = signed_coh_vec, resp_bin = resp, rt = rt,
             a_used = a_trial)
}

# ==============================================================================
# Run both variants
# ==============================================================================
message("Variant 1: fixed boundary (no trial-to-trial boundary variability)")
sim_fixed <- simulate_ddm_varboundary(sigma_a = sigma_a_fixed) |>
  mutate(variant = sprintf("Fixed boundary  (\u03c3_a = %.1f)", sigma_a_fixed))

message("Variant 2: variable boundary (trial-to-trial boundary variability)")
sim_var   <- simulate_ddm_varboundary(sigma_a = sigma_a_var) |>
  mutate(variant = sprintf("Variable boundary  (\u03c3_a = %.1f)", sigma_a_var))

all_sim <- bind_rows(sim_fixed, sim_var)

# ==============================================================================
# RT quartiles  (pooled across coherence — no subjects here)
# ==============================================================================
q_levels <- c("Q1 (fastest)", "Q2", "Q3", "Q4 (slowest)")

all_sim <- all_sim |>
  group_by(variant) |>
  mutate(
    rt_group = case_when(
      rt <= quantile(rt, 0.25) ~ "Q1 (fastest)",
      rt <= quantile(rt, 0.50) ~ "Q2",
      rt <= quantile(rt, 0.75) ~ "Q3",
      TRUE                     ~ "Q4 (slowest)"
    ),
    rt_group = factor(rt_group, levels = q_levels)
  ) |>
  ungroup()

# ==============================================================================
# Summarise threshold-DDM P(resp=1) per (variant, signed_coh, RT quartile)
# ==============================================================================
grp_dat <- all_sim |>
  group_by(variant, signed_coh, rt_group) |>
  summarise(
    p_resp1  = mean(resp_bin),
    n_trials = n(),
    .groups  = "drop"
  )

# ==============================================================================
# Free-diffusion (interrogation) reference:
#   P = Phi(delta * signed_coh * sqrt(t_D) / sigma)
# evaluated at mean (RT - t0) per quartile per variant
# ==============================================================================
rt_quartile_means <- all_sim |>
  group_by(variant, rt_group) |>
  summarise(mean_rt = mean(rt), .groups = "drop") |>
  mutate(t_D = pmax(mean_rt - t0, 0.001))

interrog_curves <- expand.grid(
  signed_coh = unique(grp_dat$signed_coh),
  rt_group   = q_levels,
  variant    = unique(grp_dat$variant)
) |>
  left_join(rt_quartile_means, by = c("variant", "rt_group")) |>
  mutate(
    p_interrog = pnorm(delta * signed_coh * sqrt(t_D) / sigma),
    rt_group   = factor(rt_group, levels = q_levels)
  )

# ==============================================================================
# Also show mean boundary used per quartile (variable boundary only)
# ==============================================================================
boundary_by_quartile <- all_sim |>
  filter(grepl("Variable", variant)) |>
  group_by(rt_group) |>
  summarise(
    mean_a = mean(a_used),
    .groups = "drop"
  )

message("\nMean boundary crossed per RT quartile (variable boundary variant):")
print(boundary_by_quartile)

# ==============================================================================
# Plot
# ==============================================================================
rt_pal <- c("Q1 (fastest)" = "#1E88E5", "Q2" = "#43A047",
            "Q3"           = "#FB8C00", "Q4 (slowest)" = "#E53935")

variant_order <- c(
  sprintf("Fixed boundary  (\u03c3_a = %.1f)", sigma_a_fixed),
  sprintf("Variable boundary  (\u03c3_a = %.1f)", sigma_a_var)
)
grp_dat$variant         <- factor(grp_dat$variant,         levels = variant_order)
interrog_curves$variant <- factor(interrog_curves$variant, levels = variant_order)

p <- ggplot() +

  # ---- Threshold DDM (solid) ----
  geom_line(
    data = grp_dat,
    aes(x = signed_coh, y = p_resp1, color = rt_group, group = rt_group),
    linewidth = 1.4
  ) +
  geom_point(
    data = grp_dat,
    aes(x = signed_coh, y = p_resp1, color = rt_group),
    size = 3.2, shape = 21, fill = "white", stroke = 1.6
  ) +

  # ---- Free-diffusion / interrogation reference (dashed) ----
  geom_line(
    data = interrog_curves,
    aes(x = signed_coh, y = p_interrog, color = rt_group, group = rt_group),
    linetype = "dashed", linewidth = 0.7, alpha = 0.50
  ) +

  # ---- Reference lines ----
  geom_hline(yintercept = 0.5, linetype = "dotted", color = "gray50", linewidth = 0.4) +
  geom_vline(xintercept = 0,   linetype = "dotted", color = "gray50", linewidth = 0.4) +

  facet_wrap(~ variant, ncol = 2) +

  scale_color_manual(values = rt_pal, name = "RT quartile") +
  scale_y_continuous(
    limits = c(0, 1), breaks = seq(0, 1, 0.25),
    labels = scales::percent_format(accuracy = 1)
  ) +
  scale_x_continuous(
    breaks = c(-0.4, -0.2, -0.1, -0.05, 0, 0.05, 0.1, 0.2, 0.4)
  ) +

  labs(
    x     = "Signed coherence  (coherence \u00d7 direction)",
    y     = "P(response = 1  /  rightward)",
    title = "RT-conditional psychometric curves: boundary variability simulation",
    subtitle = paste0(
      "Solid = threshold DDM (absorbing boundaries)  \u2022  ",
      "Dashed = free-diffusion/interrogation prediction at mean RT per quartile\n",
      "Drift is fixed at v = \u03b4 \u00d7 coh \u00d7 dir in both panels (no inter-trial drift variability)\n",
      "Left: constant boundary  \u2022  ",
      "Right: boundary drawn per trial from TruncNorm(a, \u03c3_a)  \u2014  ",
      "fast trials hit LOW boundary (less evidence), slow trials hit HIGH boundary\n",
      sprintf(
        "Parameters: \u03b4 = %.1f,  a = %.1f,  \u03c3 = %.1f,  t\u2080 = %.1f s,  \u03c3_a = 0 vs %.1f",
        delta, a, sigma, t0, sigma_a_var
      )
    )
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position  = "bottom",
    legend.key.width = unit(1.5, "cm"),
    strip.background = element_rect(fill = "gray92", color = "gray70"),
    strip.text       = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank(),
    plot.subtitle    = element_text(size = 8, color = "gray35"),
    plot.title       = element_text(face = "bold"),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 8)
  )

print(p)
