#==============================================================================
# COMPONENT: scripts/16_sample_phi.R
# PURPOSE:
# Exact conditional sampler for the persistence parameter phi
#
# Prior:
# phi ~ N(phi_prior_mean, phi_prior_var), restricted to (-1, 1)
#
# The sampler incorporates:
# 1. The AR(1) transition densities
# 2. The stationarity restriction |phi| < 1
# 3. The stationary initial-state density
#==============================================================================

cat("\n--- Loading Component 16: Phi Sampler subroutine ---\n")

sample_phi <- function(
    h,
    mu,
    sigma2,
    phi_prior_mean = 0.95,
    phi_prior_var  = 0.05,
    max_attempts   = 10000
) {

  #---------------------------------------------------------------------------
  # Validation
  #---------------------------------------------------------------------------

  T_months <- length(h)

  if(T_months < 2) {
    stop("sample_phi requires at least two latent states.")
  }

  if(!is.finite(sigma2) || sigma2 <= 0) {
    stop("sigma2 must be finite and strictly positive.")
  }

  if(!is.finite(phi_prior_var) || phi_prior_var <= 0) {
    stop("phi_prior_var must be finite and strictly positive.")
  }

  #---------------------------------------------------------------------------
  # Centre the latent states around mu
  #
  # h_{t+1} - mu = phi(h_t - mu) + eta_t
  #---------------------------------------------------------------------------

  h_centered <- h - mu

  y_reg <- h_centered[2:T_months]
  x_reg <- h_centered[1:(T_months - 1)]

  #---------------------------------------------------------------------------
  # Gaussian kernel obtained from the prior and transition densities
  #---------------------------------------------------------------------------

  prior_precision <-
    1 / phi_prior_var

  posterior_precision <-
    prior_precision +
    sum(x_reg^2) / sigma2

  posterior_var <-
    1 / posterior_precision

  posterior_mean <-
    posterior_var * (
      prior_precision * phi_prior_mean +
        sum(x_reg * y_reg) / sigma2
    )

  posterior_sd <- sqrt(posterior_var)


  #---------------------------------------------------------------------------
  # Stationary initial-state correction
  #---------------------------------------------------------------------------

  initial_deviation    <- h[1] - mu
  initial_deviation_sq <- initial_deviation^2

  #---------------------------------------------------------------------------
  # Calculate the tight rejection bound
  #
  # Let z = 1 - phi^2. The stationary correction is
  #
  # g(phi) = sqrt(z) * exp[-z * (h1 - mu)^2 / (2 * sigma2)].
  #
  # Its maximum occurs at
  #
  # z_star = min(1, sigma2 / (h1 - mu)^2).
  #---------------------------------------------------------------------------

  if(initial_deviation_sq <= .Machine$double.eps) {

    z_star <- 1

  } else {

    z_star <- min(
      1,
      sigma2 / initial_deviation_sq
    )

  }

  log_envelope <-
    0.5 * log(z_star) -
    0.5 * z_star *
    initial_deviation_sq / sigma2

  #---------------------------------------------------------------------------
  # Exact accept-reject sampler
  #---------------------------------------------------------------------------

  for(attempt in seq_len(max_attempts)) {

    # Candidate from the Gaussian kernel based on the prior and transitions

    phi_candidate <- rnorm(
      n    = 1,
      mean = posterior_mean,
      sd   = posterior_sd
    )

    # Reject candidates outside the stationary region

    if(phi_candidate <= -1 || phi_candidate >= 1) {
      next
    }

    # Log stationary initial-state factor

    log_initial_factor <-
      0.5 * log1p(-phi_candidate^2) -
      0.5 * (1 - phi_candidate^2) *
      initial_deviation_sq / sigma2

    # Normalised acceptance probability: g(phi) / M

    log_acceptance_probability <-
      log_initial_factor -
      log_envelope

    # Protect against tiny positive values caused by numerical rounding

    log_acceptance_probability <-
      min(0, log_acceptance_probability)

    if(log(runif(1)) < log_acceptance_probability) {
      return(phi_candidate)
    }
  }

  stationary_mass <-
    pnorm(
      1,
      mean = posterior_mean,
      sd   = posterior_sd
    ) -
    pnorm(
      -1,
      mean = posterior_mean,
      sd   = posterior_sd
    )

  stop(
    sprintf(
      paste0(
        "sample_phi failed after %d attempts; ",
        "posterior_mean = %.6f, posterior_sd = %.6f, ",
        "normal mass within (-1,1) = %.6e, ",
        "|h1 - mu| / sigma = %.6f."
      ),
      max_attempts,
      posterior_mean,
      posterior_sd,
      stationary_mass,
      abs(initial_deviation) / sqrt(sigma2)
    )
  )
}

cat("Component 16 loaded successfully.\n")
