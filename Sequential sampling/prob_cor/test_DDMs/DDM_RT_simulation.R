library(tidyverse)

set.seed(42)

# ==============================================================================
# Parameters
# ==============================================================================
delta     <- 5.0     # drift coefficient  (v = delta * coherence * direction)
a         <- 1.0     # absorbing boundary (at +a and -a)
sigma     <- 1.0     # within-trial diffusion noise
t0        <- 0.3     # non-decision time (s)

eta_novar <- 0.0     # Variant 1: no inter-trial drift variability
eta_var   <- 1.5     # Variant 2: inter-trial drift SD

dt        <- 0.01    # Euler-Maruyama step (s)
max_time  <- 10.0    # hard deadline (s)
max_steps <- ceiling(max_time / dt)

coh_levels <- c(0.05, 0.1, 0.2, 0.4)
directions <- c(-1L, 1L)
n_per_cond <- 8000    # trials per (coherence × direction) cell  → 6400 total

# ==============================================================================
# Euler-Maruyama absorbing-boundary simulation
#
# For each trial:
#   dX = v_i * dt  +  sigma * sqrt(dt) * N(0,1)
#   v_i = delta * coh * dir           (no variability)
#   v_i ~ N(delta*coh*dir,  eta^2)    (with variability)
#
# Stop when |X| >= a; record RT = t_hit + t0 and resp = sign(X_hit)
# Trials still active at max_time are resolved by final position.
# ==============================================================================
simulate_ddm <- function(eta) {

  conditions     <- expand.grid(coh = coh_levels, dir = directions)
  N              <- n_per_cond * nrow(conditions)
  signed_coh_vec <- rep(conditions$coh * conditions$dir, each = n_per_cond)
  v_mean         <- delta * signed_coh_vec

  v_trial <- if (eta > 0) rnorm(N, v_mean, eta) else v_mean

  x      <- numeric(N)
  rt     <- rep(NA_real_, N)
  resp   <- rep(NA_integer_, N)
  active <- rep(TRUE, N)

  message(sprintf("  Simulating %d trials (eta = %.2f) ...", N, eta))

  for (step in seq_len(max_steps)) {
    if (!any(active)) break
    idx   <- which(active)
    x[idx] <- x[idx] + v_trial[idx] * dt +
              rnorm(length(idx), 0, sigma * sqrt(dt))

    hit_up <- active & (x >=  a)
    hit_lo <- active & (x <= -a)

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

  data.frame(signed_coh = signed_coh_vec, resp_bin = resp, rt = rt)
}

# ==============================================================================
# Run both variants
# ==============================================================================
message("Variant 1: fixed drift (no inter-trial variability)")
sim_fixed <- simulate_ddm(eta = eta_novar) |>
  mutate(variant = sprintf("Fixed drift  (η = %.1f)", eta_novar))

message("Variant 2: variable drift (inter-trial variability)")
sim_var   <- simulate_ddm(eta = eta_var) |>
  mutate(variant = sprintf("Variable drift  (η = %.1f)", eta_var))

all_sim <- bind_rows(sim_fixed, sim_var)

# ==============================================================================
# Label RT quartiles  (within variant, as one "group" — no subjects here)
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
# Summarise: P(resp=1) per (variant, signed_coh, RT quartile)
# ==============================================================================
grp_dat <- all_sim |>
  group_by(variant, signed_coh, rt_group) |>
  summarise(
    p_resp1  = mean(resp_bin),
    n_trials = n(),
    .groups  = "drop"
  )

# ==============================================================================
# Add theoretical curve from the free-diffusion (interrogation) model:
#   P(resp=1 | t_D, coh, dir) = Phi(delta * coh * dir * sqrt(t_D) / sigma)
# evaluated at the mean t_D (RT - t0) for each RT quartile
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
# Plot
# ==============================================================================
rt_pal <- c("Q1 (fastest)" = "#1E88E5", "Q2" = "#43A047",
            "Q3"           = "#FB8C00", "Q4 (slowest)" = "#E53935")

variant_order <- c(
  sprintf("Fixed drift  (η = %.1f)", eta_novar),
  sprintf("Variable drift  (η = %.1f)", eta_var)
)
grp_dat$variant       <- factor(grp_dat$variant,       levels = variant_order)
interrog_curves$variant <- factor(interrog_curves$variant, levels = variant_order)

p <- ggplot() +

  # ---- Simulated DDM (threshold) curves: solid lines + points ----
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

  # ---- Interrogation / free-diffusion reference: dashed lines ----
  geom_line(
    data = interrog_curves,
    aes(x = signed_coh, y = p_interrog, color = rt_group, group = rt_group),
    linetype = "dashed", linewidth = 0.7, alpha = 0.55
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
  scale_x_continuous(breaks = c(-0.4, -0.2, -0.1, -0.05, 0, 0.05, 0.1, 0.2, 0.4)) +

  labs(
    x     = "Signed coherence  (coherence \u00d7 direction)",
    y     = "P(response = 1  /  rightward)",
    title = "RT-conditional psychometric curves: DDM simulation",
    subtitle = paste0(
      "Solid = threshold DDM (absorbing boundaries \u00b1a)  \u2022  ",
      "Dashed = free-diffusion/interrogation prediction at mean RT per quartile\n",
      "Left: no inter-trial drift variability  \u2022  ",
      "Right: with inter-trial drift variability (\u03b7 > 0)\n",
      sprintf(
        "Parameters: \u03b4 = %.1f,  a = %.1f,  \u03c3 = %.1f,  t\u2080 = %.1f s,  \u03b7 = 0 vs %.1f",
        delta, a, sigma, t0, eta_var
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
    plot.subtitle    = element_text(size = 8.5, color = "gray35"),
    plot.title       = element_text(face = "bold"),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 8)
  )

print(p)
