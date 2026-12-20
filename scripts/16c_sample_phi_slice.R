#==============================================================================
# COMPONENT: scripts/16c_sample_phi_slice.R
#
# PURPOSE:
# Slice sampler for the persistence parameter phi.
#
# MODEL:
# h[t+1] = mu + phi(h[t] - mu) + eta[t]
#
# Prior:
# phi ~ N(phi_prior_mean, phi_prior_var), restricted to (-1, 1).
#
# The conditional posterior incorporates:
# 1. The Gaussian prior.
# 2. The AR(1) transition densities.
# 3. The stationary initial-state density.
#
# This component is experimental and does not replace the original
# rejection sampler in scripts/16_sample_phi.R.
#==============================================================================

cat("\n--- Loading Component 16c: Phi Slice Sampler ---\n")


sample_phi_slice <- function(
    h,
    mu,
    sigma2,
    current_phi,
    phi_prior_mean = 0.95,
    phi_prior_var  = 0.05,
    slice_width    = 0.10,
    max_steps      = 1000
) {

  #------------------------------------------------------------
  # 1. Validation
  #------------------------------------------------------------

  T_months <- length(h)

  if (T_months < 2) {
    stop("At least two latent states are required.")
  }

  if (!is.finite(sigma2) || sigma2 <= 0) {
    stop("sigma2 must be finite and positive.")
  }

  if (!is.finite(phi_prior_var) || phi_prior_var <= 0) {
    stop("phi_prior_var must be finite and positive.")
  }

  if (!is.finite(current_phi) ||
      current_phi <= -1 || current_phi >= 1) {
    stop("current_phi must lie strictly between -1 and 1.")
  }

  if (!is.finite(slice_width) || slice_width <= 0) {
    stop("slice_width must be positive.")
  }

  #------------------------------------------------------------
  # 2. Gaussian kernel from prior and transition densities
  #------------------------------------------------------------

  h_centered <- h - mu

  x_reg <- h_centered[1:(T_months - 1)]
  y_reg <- h_centered[2:T_months]

  prior_precision <- 1 / phi_prior_var

  posterior_precision <-
    prior_precision + sum(x_reg^2) / sigma2

  posterior_var <- 1 / posterior_precision

  posterior_mean <- posterior_var * (
    prior_precision * phi_prior_mean +
      sum(x_reg * y_reg) / sigma2
  )

  posterior_sd <- sqrt(posterior_var)

  #------------------------------------------------------------
  # 3. Initial-state contribution
  #------------------------------------------------------------

  initial_deviation_sq <- (h[1] - mu)^2

  #------------------------------------------------------------
  # 4. Complete conditional log posterior
  #------------------------------------------------------------

  log_target <- function(phi) {

    if (!is.finite(phi) || phi <= -1 || phi >= 1) {
      return(-Inf)
    }

    log_gaussian_kernel <-
      -0.5 * ((phi - posterior_mean) / posterior_sd)^2

    log_initial_factor <-
      0.5 * log1p(-phi^2) -
      0.5 * (1 - phi^2) *
      initial_deviation_sq / sigma2

    log_gaussian_kernel + log_initial_factor
  }

  #------------------------------------------------------------
  # 5. Generate slice height
  #------------------------------------------------------------

  current_log_density <- log_target(current_phi)

  if (!is.finite(current_log_density)) {
    stop("Invalid current conditional log density.")
  }

  log_slice_height <-
    current_log_density + log(runif(1))

  #------------------------------------------------------------
  # 6. Initial interval
  #------------------------------------------------------------

  left <- max(
    -1,
    current_phi - runif(1) * slice_width
  )

  right <- min(
    1,
    left + slice_width
  )

  #------------------------------------------------------------
  # 7. Step out
  #------------------------------------------------------------

  left_steps <- 0L
  right_steps <- 0L

  while (
    left > -1 &&
    log_target(left) > log_slice_height &&
    left_steps < max_steps
  ) {

    left <- max(-1, left - slice_width)
    left_steps <- left_steps + 1L
  }

  while (
    right < 1 &&
    log_target(right) > log_slice_height &&
    right_steps < max_steps
  ) {

    right <- min(1, right + slice_width)
    right_steps <- right_steps + 1L
  }

  #------------------------------------------------------------
  # 8. Shrink interval
  #------------------------------------------------------------

  for (attempt in seq_len(max_steps)) {

    phi_candidate <- runif(
      1,
      min = left,
      max = right
    )

    if (log_target(phi_candidate) >= log_slice_height) {
      return(phi_candidate)
    }

    if (phi_candidate < current_phi) {
      left <- phi_candidate
    } else {
      right <- phi_candidate
    }
  }

  stop("Phi slice sampler failed to find an acceptable value.")
}
