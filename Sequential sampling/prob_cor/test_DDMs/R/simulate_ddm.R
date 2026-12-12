# =============================================================================
# simulate_ddm()
#
# Euler-Maruyama simulation of a threshold (absorbing-boundary) DDM.
#
# The accumulator evolves as:
#   dX = v_i * dt  +  sigma * sqrt(dt) * N(0,1)
# and the response is committed when |X| >= a(t).
#
# Two sources of trial-to-trial variability can be independently switched on:
#
#   eta          > 0  -->  drift v_i  ~ N(delta*coh*dir,  eta^2)
#   sigma_a      > 0  -->  boundary a_i ~ TruncNorm(a, sigma_a, lower = a_min)
#
# A within-trial collapsing boundary can also be added:
#
#   collapse_rate > 0  -->  a(t) = a_min + (a - a_min) * exp(-collapse_rate * t_elapsed)
#                           (linear collapse; no trial-by-trial variability)
#
# In both cases the baseline drift is always anchored to coherence & direction:
#   v_mean = delta * coherence * direction
#
# Returns a data.frame with columns:
#   signed_coh  : coherence * direction  (negative = leftward)
#   resp_bin    : 0 or 1  (1 = crossed upper / rightward boundary)
#   correct     : 1 if resp_bin matches the sign of signed_coh, else 0
#   rt          : decision time + t0  (seconds)
#   a_used      : boundary AT THE TIME OF RESPONSE (or initial a for fixed)
#   v_used      : actual drift used on that trial
#   variant     : the label string passed in (or auto-generated)
#
# Parameters are stored as an attribute "params" on the returned data frame.
# =============================================================================
simulate_ddm <- function(

  # Stimulus
  coh_levels    = c(0.05, 0.1, 0.2, 0.4),  # coherence levels (positive)
  directions    = c(-1L, 1L),               # -1 = left, +1 = right
  n_per_cond    = 500,                      # trials per (coh x dir) cell

  # Core DDM parameters
  delta         = 3.0,    # drift coefficient:  v_mean = delta * coh * dir
  a             = 1.0,    # initial absorbing boundary (symmetric: +a and -a)
  sigma         = 1.0,    # within-trial diffusion noise (std per sqrt-second)
  t0            = 0.3,    # non-decision time added to all RTs (seconds)

  # Inter-trial variability
  eta           = 0.0,    # SD of drift across trials  (0 = fixed drift)
  sigma_a       = 0.0,    # SD of boundary across trials (0 = fixed boundary)
  a_min         = 0.05,   # hard minimum boundary

  # Collapsing boundary (within-trial, no trial-by-trial variability)
  collapse_rate = 0.0,    # boundary decays as a(t) = a_min + (a - a_min)*exp(-collapse_rate*t)

  # Simulation settings
  dt            = 0.005,  # Euler-Maruyama step size (seconds)
  max_time      = 10.0,   # hard deadline; unfinished trials resolved by sign(X)

  # Labelling
  variant       = NULL,   # string label; auto-generated from parameters if NULL
  seed          = NULL

) {

  if (!is.null(seed)) set.seed(seed)

  # Auto-label if not provided
  if (is.null(variant)) {
    variant <- sprintf(
      "delta=%.1f  a=%.1f  eta=%.2f  sigma_a=%.2f",
      delta, a, eta, sigma_a
    )
  }

  conditions     <- expand.grid(coh = coh_levels, dir = directions)
  N              <- n_per_cond * nrow(conditions)
  signed_coh_vec <- rep(conditions$coh * conditions$dir, each = n_per_cond)

  # --- Trial-level drift ---
  v_mean  <- delta * signed_coh_vec
  v_trial <- if (eta > 0) rnorm(N, v_mean, eta) else v_mean

  # --- Trial-level boundary (initial value; may collapse within trial) ---
  a_trial <- if (sigma_a > 0) pmax(a_min, rnorm(N, a, sigma_a)) else rep(a, N)

  # --- Euler-Maruyama integration ---
  max_steps  <- ceiling(max_time / dt)
  x          <- numeric(N)
  rt         <- rep(NA_real_, N)
  resp       <- rep(NA_integer_, N)
  a_at_resp  <- rep(NA_real_, N)   # boundary height when response was made
  active     <- rep(TRUE, N)

  for (step in seq_len(max_steps)) {
    if (!any(active)) break
    t_elapsed <- step * dt

    # Current boundary (exponential decay toward a_min if collapse_rate > 0)
    a_now <- if (collapse_rate > 0)
      a_min + (a_trial - a_min) * exp(-collapse_rate * t_elapsed)
    else
      a_trial

    idx    <- which(active)
    noise  <- rnorm(length(idx), 0, sigma * sqrt(dt))
    x[idx] <- x[idx] + v_trial[idx] * dt + noise

    hit_up        <- active & (x >=  a_now)
    hit_lo        <- active & (x <= -a_now)
    t_hit         <- t_elapsed + t0

    rt[hit_up]        <- t_hit
    resp[hit_up]      <- 1L
    a_at_resp[hit_up] <- a_now[hit_up]

    rt[hit_lo]        <- t_hit
    resp[hit_lo]      <- 0L
    a_at_resp[hit_lo] <- a_now[hit_lo]

    active[hit_up | hit_lo] <- FALSE
  }

  # Trials still active at deadline: resolve by final accumulator position
  timed_out            <- is.na(rt)
  resp[timed_out]      <- as.integer(x[timed_out] >= 0)
  rt[timed_out]        <- max_time + t0
  a_at_resp[timed_out] <- a_min + (a_trial[timed_out] - a_min) * exp(-collapse_rate * max_time)

  out <- data.frame(
    signed_coh = signed_coh_vec,
    resp_bin   = resp,
    correct    = as.integer(
      (resp == 1L & signed_coh_vec > 0) |
      (resp == 0L & signed_coh_vec < 0)
    ),
    rt         = rt,
    a_used     = a_at_resp,
    v_used     = v_trial,
    variant    = variant,
    stringsAsFactors = FALSE
  )

  # Store parameters as attribute for downstream use
  attr(out, "params") <- list(
    delta = delta, a = a, sigma = sigma, t0 = t0,
    eta = eta, sigma_a = sigma_a,
    collapse_rate = collapse_rate, variant = variant
  )

  message(sprintf(
    "  [%s]  N=%d trials  |  median RT = %.2f s  |  mean acc = %.2f",
    variant, N,
    median(out$rt),
    mean(out$resp_bin == as.integer(out$signed_coh > 0))
  ))

  out
}
