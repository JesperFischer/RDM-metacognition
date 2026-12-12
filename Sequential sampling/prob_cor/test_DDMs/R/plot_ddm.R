# =============================================================================
# plot_rt_conditional_psychometric()
#
# Takes one or more simulate_ddm() outputs (combined via dplyr::bind_rows)
# and produces a ggplot of RT-conditional psychometric curves.
#
# Each panel = one variant.
# Each colour = one RT quartile (Q1 fastest ... Q4 slowest).
# Solid lines  = threshold DDM data.
# Dashed lines = free-diffusion / interrogation model reference:
#                  P = Phi( delta * signed_coh * sqrt(t_D) / sigma )
#                evaluated at the mean (RT - t0) per quartile.
#
# Arguments:
#   data               data.frame from simulate_ddm() or bind_rows() of several
#   show_interrogation logical; overlay the free-diffusion reference (default TRUE)
#   delta              drift coefficient used in the interrogation formula
#   sigma              noise used in the interrogation formula
#   t0                 non-decision time used to compute t_D = RT - t0
#   rt_quantile_by     "variant" (default) or "all" — whether quartiles are
#                      computed separately per variant or pooled
#   ncol               number of facet columns (default = number of variants)
#   title              plot title string
#   palette            named character vector of 4 colours for Q1..Q4
#
# Returns a ggplot object.
# =============================================================================
plot_rt_conditional_psychometric <- function(

  data,
  show_interrogation = TRUE,
  delta              = 3.0,
  sigma              = 1.0,
  t0                 = 0.3,
  rt_quantile_by     = "variant",
  ncol               = NULL,
  title              = "RT-conditional psychometric curves",
  palette = c(
    "Q1 (fastest)"  = "#1E88E5",
    "Q2"            = "#43A047",
    "Q3"            = "#FB8C00",
    "Q4 (slowest)"  = "#E53935"
  )

) {

  library(ggplot2)
  library(dplyr)

  q_levels <- c("Q1 (fastest)", "Q2", "Q3", "Q4 (slowest)")

  # ---- Assign RT quartiles ------------------------------------------------
  if (rt_quantile_by == "variant") {
    data <- data |>
      group_by(variant) |>
      mutate(
        rt_group = case_when(
          rt <= quantile(rt, 0.25) ~ "Q1 (fastest)",
          rt <= quantile(rt, 0.50) ~ "Q2",
          rt <= quantile(rt, 0.75) ~ "Q3",
          TRUE                     ~ "Q4 (slowest)"
        )
      ) |>
      ungroup()
  } else {
    data <- data |>
      mutate(
        rt_group = case_when(
          rt <= quantile(rt, 0.25) ~ "Q1 (fastest)",
          rt <= quantile(rt, 0.50) ~ "Q2",
          rt <= quantile(rt, 0.75) ~ "Q3",
          TRUE                     ~ "Q4 (slowest)"
        )
      )
  }
  data$rt_group <- factor(data$rt_group, levels = q_levels)

  # ---- Summarise: P(resp=1) per (variant, signed_coh, quartile) -----------
  grp_dat <- data |>
    group_by(variant, signed_coh, rt_group) |>
    summarise(p_resp1 = mean(resp_bin), n = n(), .groups = "drop") |>
    mutate(model = "Threshold DDM")

  # ---- Facet / variant ordering (preserve input order) --------------------
  variant_order <- unique(data$variant)
  grp_dat$variant <- factor(grp_dat$variant, levels = variant_order)

  # ---- Optionally build interrogation model rows --------------------------
  if (show_interrogation) {

    rt_means <- data |>
      group_by(variant, rt_group) |>
      summarise(mean_rt = mean(rt), .groups = "drop") |>
      mutate(t_D = pmax(mean_rt - t0, 1e-3))

    interrog <- expand.grid(
      signed_coh = sort(unique(grp_dat$signed_coh)),
      rt_group   = q_levels,
      variant    = variant_order,
      stringsAsFactors = FALSE
    ) |>
      left_join(rt_means, by = c("variant", "rt_group")) |>
      mutate(
        p_resp1  = pnorm(delta * signed_coh * sqrt(t_D) / sigma),
        model    = "Interrogation model",
        rt_group = factor(rt_group, levels = q_levels),
        variant  = factor(variant,  levels = variant_order),
        n        = NA_integer_
      ) |>
      select(variant, signed_coh, rt_group, p_resp1, n, model)

    plot_dat <- bind_rows(grp_dat, interrog) |>
      mutate(model = factor(model, levels = c("Threshold DDM", "Interrogation model")))
  } else {
    plot_dat <- grp_dat |>
      mutate(model = factor(model))
  }

  if (is.null(ncol)) ncol <- length(variant_order)

  # ---- Plot ---------------------------------------------------------------
  p <- ggplot(plot_dat,
              aes(x = signed_coh, y = p_resp1,
                  color = rt_group, group = rt_group)) +
    geom_hline(yintercept = 0.5, linetype = "dotted", color = "gray55",
               linewidth = 0.4) +
    geom_vline(xintercept = 0,   linetype = "dotted", color = "gray55",
               linewidth = 0.4) +
    geom_line(linewidth = 1.4) +
    geom_point(size = 3.2, shape = 21, fill = "white", stroke = 1.6)

  # ---- Scales and theme ---------------------------------------------------
  facet_formula <- if (show_interrogation) variant~model else ~ variant
  cols <- if (show_interrogation) 2 else ~ 1
  
  p <- p +
    facet_wrap(facet_formula, ncol = cols) +
    scale_color_manual(values = palette, name = "RT quartile") +
    scale_y_continuous(
      limits = c(0, 1), breaks = seq(0, 1, 0.25),
      labels = scales::percent_format(accuracy = 1)
    ) +
    scale_x_continuous(
      breaks = sort(unique(plot_dat$signed_coh))
    ) +
    labs(
      x        = "Signed coherence  (coherence \u00d7 direction)",
      y        = "P(response = 1)",
      title    = title,
      subtitle = NULL
    ) +
    theme_minimal(base_size = 16) +
    theme(
      legend.position  = "bottom",
      legend.key.width = unit(1.5, "cm"),
      strip.background = element_rect(fill = "gray92", color = "gray70"),
      strip.text       = element_text(face = "bold", size = 10),
      panel.grid.minor = element_blank(),
      plot.subtitle    = element_text(size = 9, color = "gray40"),
      plot.title       = element_text(face = "bold"),
      axis.text.x      = element_text(angle = 45, hjust = 1, size = 8)
    )

  p
}
