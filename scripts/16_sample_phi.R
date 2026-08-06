#==============================================================================
# COMPONENT: scripts/16_sample_phi.R
# PURPOSE:
# Conjugate Gibbs sampler for phi (volatility persistence) with truncation
#
# Prior: phi ~ N(phi_prior_mean, phi_prior_var) truncated to (-1, 1)
#==============================================================================

cat("\n--- Loading Component 16: Phi Sampler subroutine ---\n")

sample_phi <- function(
    h, 
    mu, 
    sigma2, 
    phi_prior_mean = 0.95, 
    phi_prior_var = 0.05,
    max_attempts = 100
) {
  
  T_months <- length(h)
  
  # Center the latent log-volatility vector around its mean anchor mu
  h_centered <- h - mu
  y_reg      <- h_centered[2:T_months]
  x_reg      <- h_centered[1:(T_months - 1)]
  
  # Compute posterior variance and mean parameters
  prior_precision     <- 1 / phi_prior_var
  posterior_precision <- prior_precision + sum(x_reg^2) / sigma2
  posterior_var       <- 1 / posterior_precision
  
  posterior_mean      <- posterior_var * (prior_precision * phi_prior_mean + sum(y_reg * x_reg) / sigma2)
  
  posterior_sd <- sqrt(posterior_var)
  
  # Rejection sampling loop to strictly enforce stationarity (|phi| < 1)
  # This guarantees your model remains stable for Bank of Ghana policy forecasts.
  # Bounded to max_attempts: if the posterior concentrates near the +-1
  # boundary, acceptance probability can collapse and an unbounded loop
  # would hang the sampler. Fall back to exact truncated-normal sampling
  # via the inverse-CDF method in that case.
  accepted  <- FALSE
  attempt   <- 0
  phi_draw  <- NA_real_
  
  while(!accepted && attempt < max_attempts) {
    attempt  <- attempt + 1
    phi_draw <- rnorm(n = 1, mean = posterior_mean, sd = posterior_sd)
    
    if(phi_draw > -1 && phi_draw < 1) {
      accepted <- TRUE
    }
  }
  
  if(!accepted) {
    # Inverse-CDF sampling from N(posterior_mean, posterior_var) truncated
    # to (-1, 1). Exact and immune to rejection-loop failure, but note
    # posterior mass largely outside (-1, 1) indicates a near-nonstationary
    # regime worth flagging.
    p_lower <- pnorm(-1, mean = posterior_mean, sd = posterior_sd)
    p_upper <- pnorm(1, mean = posterior_mean, sd = posterior_sd)
    
    # Guard against numerical collapse (p_lower == p_upper due to extreme
    # tail rounding to 0 or 1)
    if(p_upper <= p_lower) {
      phi_draw <- sign(posterior_mean) * (1 - 1e-8)
    } else {
      u        <- runif(n = 1, min = p_lower, max = p_upper)
      phi_draw <- qnorm(u, mean = posterior_mean, sd = posterior_sd)
      phi_draw <- min(max(phi_draw, -1 + 1e-8), 1 - 1e-8)
    }
    
    warning(sprintf(
      "sample_phi: rejection sampling exceeded %d attempts (posterior_mean = %.4f, posterior_sd = %.4f); used truncated-normal fallback.",
      max_attempts, posterior_mean, posterior_sd
    ))
  }
  
  return(phi_draw)
}

cat("Component 16 loaded successfully.\n")
