#==============================================================================
# COMPONENT: scripts/17_sample_sigma.R
# PURPOSE:
# Conjugate Gibbs sampler for sigma2 (volatility of volatility) in the SV model
#
# Prior: sigma2 ~ Inverse-Gamma(shape_prior, scale_prior)
# Standard uninformative/weakly informative macro defaults: shape=2.5, scale=0.025
#==============================================================================

cat("\n--- Loading Component 17: Sigma Sampler subroutine ---\n")

sample_sigma <- function(
    h, 
    mu, 
    phi, 
    shape_prior = 2.5, 
    scale_prior = 0.025
) {
  
  T_months <- length(h)
  
  # Extract the current and lagged values of the log-volatility vector
  h_current <- h[2:T_months]
  h_lagged  <- h[1:(T_months - 1)]
  
  # Compute the sum of squared errors from your AR(1) state propagation path
  # This measures the variance of the innovations driving uncertainty
  squared_errors <- sum((h_current - mu - phi * (h_lagged - mu))^2)
  
  # Update the Inverse-Gamma parameters using standard conjugate equations
  posterior_shape <- shape_prior + (T_months - 1) / 2
  posterior_scale <- scale_prior + squared_errors / 2
  
  # Draw from an Inverse-Gamma distribution by taking 1 / rgamma()
  sigma2_draw <- 1 / rgamma(n = 1, shape = posterior_shape, rate = posterior_scale)
  
  # Return both the variance (sigma2) and the standard deviation (sigma)
  return(list(
    sigma2 = sigma2_draw,
    sigma  = sqrt(sigma2_draw)
  ))
}

cat("Component 17 loaded successfully.\n")
