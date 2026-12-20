#==============================================================================
# COMPONENT: scripts/15_sample_mu.R
# PURPOSE:
# Exact conjugate Gibbs update for the long-run mean mu
#
# Prior:
#   mu ~ N(mu_prior_mean, mu_prior_var)
#
# Initial state:
#   h_1 | mu, phi, sigma2
#     ~ N(mu, sigma2 / (1 - phi^2))
#
# State transition:
#   h_{t+1} = (1 - phi) * mu + phi * h_t + eta_t
#   eta_t ~ N(0, sigma2)
#==============================================================================

cat("\n--- Loading Component 15: Mu Sampler subroutine ---\n")

sample_mu <- function(
    h,
    phi,
    sigma2,
    mu_prior_mean = 0,
    mu_prior_var = 10
) {

  #---------------------------------------------------------------------------
  # Validation
  #---------------------------------------------------------------------------

  T_months <- length(h)

  stopifnot(
    T_months >= 2L,
    all(is.finite(h)),
    is.finite(phi),
    abs(phi) < 1,
    is.finite(sigma2),
    sigma2 > 0,
    is.finite(mu_prior_mean),
    is.finite(mu_prior_var),
    mu_prior_var > 0
  )

  #---------------------------------------------------------------------------
  # State-transition quantities
  #---------------------------------------------------------------------------

  h_current <- h[2:T_months]
  h_lagged  <- h[1:(T_months - 1)]

  transition_residuals <-
    h_current - phi * h_lagged

  residual_sum <- sum(transition_residuals)

  #---------------------------------------------------------------------------
  # Precision contributions
  #---------------------------------------------------------------------------

  # Prior precision
  precision_prior <- 1 / mu_prior_var

  # Initial-state precision:
  # h_1 | mu, phi, sigma2 ~
  # N(mu, sigma2 / (1 - phi^2))
  precision_initial <- (1 - phi^2) / sigma2

  # Precision from the T - 1 state transitions
  precision_transitions <-
    (T_months - 1) * (1 - phi)^2 / sigma2

  #---------------------------------------------------------------------------
  # Conditional posterior variance
  #---------------------------------------------------------------------------

  posterior_precision <-
    precision_prior +
    precision_initial +
    precision_transitions

  posterior_var <- 1 / posterior_precision

  #---------------------------------------------------------------------------
  # Conditional posterior mean
  #---------------------------------------------------------------------------

  posterior_numerator <-
    precision_prior * mu_prior_mean +
    precision_initial * h[1] +
    ((1 - phi) / sigma2) * residual_sum

  posterior_mean <-
    posterior_var * posterior_numerator

  #---------------------------------------------------------------------------
  # Exact Gibbs draw
  #---------------------------------------------------------------------------

  mu_draw <- rnorm(
    n = 1,
    mean = posterior_mean,
    sd = sqrt(posterior_var)
  )

  return(mu_draw)
}

cat("Component 15 loaded successfully.\n")
