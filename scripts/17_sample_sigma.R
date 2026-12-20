#==============================================================================
# COMPONENT: scripts/17_sample_sigma.R
# PURPOSE:
# Conjugate Gibbs sampler for the state-innovation variance sigma2
#
# Prior:
# sigma2 ~ Inverse-Gamma(shape_prior, scale_prior)
#
# Parameterisation:
# p(sigma2) proportional to
# (sigma2)^(-shape_prior - 1) *
# exp(-scale_prior / sigma2)
#==============================================================================

cat("\n--- Loading Component 17: Sigma Sampler subroutine ---\n")

sample_sigma <- function(
    h,
    mu,
    phi,
    shape_prior = 2.5,
    scale_prior = 0.025
) {

  #---------------------------------------------------------------------------
  # Validation
  #---------------------------------------------------------------------------

  T_months <- length(h)

  if(T_months < 2) {
    stop("sample_sigma requires at least two latent states.")
  }

  if(!all(is.finite(h)) || !is.finite(mu) || !is.finite(phi)) {
    stop("h, mu and phi must contain finite values.")
  }

  if(abs(phi) >= 1) {
    stop("The stationary specification requires abs(phi) < 1.")
  }

  if(shape_prior <= 0 || scale_prior <= 0) {
    stop("Inverse-gamma parameters must be strictly positive.")
  }

  #---------------------------------------------------------------------------
  # State-transition innovations
  #
  # eta_t = (h_{t+1} - mu) - phi(h_t - mu)
  #---------------------------------------------------------------------------

  h_current <- h[2:T_months]
  h_lagged  <- h[1:(T_months - 1)]

  transition_errors <-
    (h_current - mu) -
    phi * (h_lagged - mu)

  transition_squared_errors <-
    sum(transition_errors^2)

  #---------------------------------------------------------------------------
  # Stationary initial-state contribution
  #
  # h_1 ~ N(mu, sigma2 / (1 - phi^2))
  #
  # Therefore:
  # sqrt(1 - phi^2) * (h_1 - mu) ~ N(0, sigma2)
  #---------------------------------------------------------------------------

  initial_squared_error <-
    (1 - phi^2) * (h[1] - mu)^2

  #---------------------------------------------------------------------------
  # Complete innovation sum:
  # one initial-state term plus T - 1 transition terms
  #---------------------------------------------------------------------------

  total_squared_errors <-
    initial_squared_error +
    transition_squared_errors

  #---------------------------------------------------------------------------
  # Conditional posterior parameters
  #
  # sigma2 | h, mu, phi ~
  # Inverse-Gamma(posterior_shape, posterior_scale)
  #---------------------------------------------------------------------------

  posterior_shape <-
    shape_prior +
    T_months / 2

  posterior_scale <-
    scale_prior +
    total_squared_errors / 2

  #---------------------------------------------------------------------------
  # Exact inverse-gamma Gibbs draw
  #
  # If X ~ IG(a,b), then 1/X ~ Gamma(a, rate = b)
  #---------------------------------------------------------------------------

  sigma2_draw <- 1 / rgamma(
    n     = 1,
    shape = posterior_shape,
    rate  = posterior_scale
  )

  stopifnot(
    is.finite(sigma2_draw),
    sigma2_draw > 0
  )

  return(list(
    sigma2           = sigma2_draw,
    sigma            = sqrt(sigma2_draw),
    posterior_shape  = posterior_shape,
    posterior_scale  = posterior_scale
  ))
}

cat("Component 17 loaded successfully.\n")
