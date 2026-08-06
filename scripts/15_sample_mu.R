#==============================================================================
# COMPONENT: scripts/15_sample_mu.R
# PURPOSE:
# Conjugate Gibbs sampler for mu (baseline log-volatility) in the SV model
#
# Prior: mu ~ N(mu_prior_mean, mu_prior_var)
#==============================================================================

cat("\n--- Loading Component 15: Mu Sampler subroutine ---\n")

sample_mu <- function(
    h, 
    phi, 
    sigma2, 
    mu_prior_mean = 0, 
    mu_prior_var = 10
) {
  
  T_months <- length(h)
  
  # Group time-series terms for the AR(1) state equation regression
  h_current <- h[2:T_months]
  h_lagged  <- h[1:(T_months - 1)]
  
  # Calculate precision (inverse variance) weights
  weight_prior <- 1 / mu_prior_var
  weight_data  <- ((1 - phi)^2) / sigma2
  
  # Conditional posterior precision and variance
  posterior_precision <- weight_prior + (T_months - 1) * weight_data
  posterior_var       <- 1 / posterior_precision
  
  # Conditional posterior mean computation
  residual_sum   <- sum(h_current - phi * h_lagged)
  posterior_mean <- posterior_var * (weight_prior * mu_prior_mean + ((1 - phi) / sigma2) * residual_sum)
  
  # Direct conjugate draw from an exact Normal distribution
  mu_draw <- rnorm(n = 1, mean = posterior_mean, sd = sqrt(posterior_var))
  
  return(mu_draw)
}

cat("Component 15 loaded successfully.\n")
