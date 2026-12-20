#==============================================================================
# COMPONENT: scripts/16b_sample_phi_sigma_joint.R
#
# PURPOSE:
# Joint Metropolis-Hastings update for (phi, sigma2) in the SV state equation.
#
# Motivation:
# Diagnostics showed substantial posterior dependence between phi and sigma2:
#
#   Pearson correlation  ~ -0.66
#   Spearman correlation ~ -0.63
#
# Separate Gibbs updates therefore move inefficiently along the correlated
# posterior geometry. This sampler updates the two parameters jointly.
#
# State equation:
#
#   h_t = mu + phi * (h_{t-1} - mu) + sigma * eta_t
#   eta_t ~ N(0,1)
#
# equivalently
#
#   h_t - mu = phi(h_{t-1} - mu) + eta_t
#   eta_t ~ N(0, sigma2)
#
# Constraints:
#
#   -1 < phi < 1
#   sigma2 > 0
#
# Transformation:
#
#   z_phi    = atanh(phi)
#   z_sigma2 = log(sigma2)
#
#   phi    = tanh(z_phi)
#   sigma2 = exp(z_sigma2)
#
#==============================================================================

cat("\n--- Loading Component 16b: Joint Phi-Sigma2 Sampler ---\n")


#==============================================================================
# FUNCTION: log_target_phi_sigma
#
# Evaluates the log posterior kernel for (phi, sigma2), conditional on
# the current latent path h and mu.
#
# IMPORTANT:
# This version deliberately matches the target used by the existing
# scripts 16 and 17: it uses h_2,...,h_T conditional on h_1.
#
# This allows a clean comparison of:
#
#   separate phi/sigma2 updates
#
# versus
#
#   joint phi/sigma2 updates
#
# without simultaneously changing the statistical target.
#==============================================================================

log_target_phi_sigma <- function(
    phi,
    sigma2,
    h,
    mu,
    phi_prior_mean = 0.95,
    phi_prior_var  = 0.05,
    shape_prior    = 2.5,
    scale_prior    = 0.025
){

  #--------------------------------------------------------------------------
  # Parameter constraints
  #--------------------------------------------------------------------------

  if(!is.finite(phi) ||
     !is.finite(sigma2) ||
     abs(phi) >= 1 ||
     sigma2 <= 0){

    return(-Inf)
  }


  T_months <- length(h)

  if(T_months < 2){
    stop("h must contain at least two latent states.")
  }


  #--------------------------------------------------------------------------
  # AR(1) state innovations
  #
  # h_t = mu + phi(h_{t-1} - mu) + eta_t
  #--------------------------------------------------------------------------

  h_current <- h[2:T_months]
  h_lagged  <- h[1:(T_months - 1)]

  state_residual <-
    h_current -
    mu -
    phi * (h_lagged - mu)


  #--------------------------------------------------------------------------
  # State-transition log likelihood
  #--------------------------------------------------------------------------

  log_state_likelihood <-
    sum(
      dnorm(
        state_residual,
        mean = 0,
        sd   = sqrt(sigma2),
        log  = TRUE
      )
    )


  #--------------------------------------------------------------------------
  # Prior for phi
  #
  # Existing implementation:
  #
  # phi ~ N(0.95, 0.05), truncated to (-1,1)
  #
  # The truncation normalizing constant is fixed with respect to phi,
  # therefore it cancels in the MH ratio.
  #--------------------------------------------------------------------------

  log_prior_phi <-
    dnorm(
      phi,
      mean = phi_prior_mean,
      sd   = sqrt(phi_prior_var),
      log  = TRUE
    )


  #--------------------------------------------------------------------------
  # Prior for sigma2
  #
  # sigma2 ~ Inverse-Gamma(shape_prior, scale_prior)
  #
  # density proportional to:
  #
  # sigma2^(-(a+1)) exp(-b/sigma2)
  #--------------------------------------------------------------------------

  log_prior_sigma2 <-
    -(shape_prior + 1) * log(sigma2) -
    scale_prior / sigma2


  #--------------------------------------------------------------------------
  # Posterior kernel on ORIGINAL parameter scale
  #--------------------------------------------------------------------------

  log_state_likelihood +
    log_prior_phi +
    log_prior_sigma2
}


#==============================================================================
# FUNCTION: log_target_transformed
#
# Target density on transformed coordinates:
#
#   z1 = atanh(phi)
#   z2 = log(sigma2)
#
# Because MH operates in z-space, we must include the Jacobian:
#
#   dphi/dz1     = 1 - phi^2
#   dsigma2/dz2  = sigma2
#
# Therefore:
#
#   log |J| = log(1 - phi^2) + log(sigma2)
#==============================================================================

log_target_transformed <- function(
    z,
    h,
    mu,
    phi_prior_mean = 0.95,
    phi_prior_var  = 0.05,
    shape_prior    = 2.5,
    scale_prior    = 0.025
){

  phi <-
    tanh(z[1])

  sigma2 <-
    exp(z[2])


  log_original <-
    log_target_phi_sigma(
      phi            = phi,
      sigma2         = sigma2,
      h              = h,
      mu             = mu,
      phi_prior_mean = phi_prior_mean,
      phi_prior_var  = phi_prior_var,
      shape_prior    = shape_prior,
      scale_prior    = scale_prior
    )


  if(!is.finite(log_original)){
    return(-Inf)
  }


  # Numerical protection near |phi| = 1

  one_minus_phi2 <-
    max(
      1 - phi^2,
      1e-14
    )


  log_jacobian <-
    log(one_minus_phi2) +
    log(sigma2)


  log_original +
    log_jacobian
}


#==============================================================================
# FUNCTION: sample_phi_sigma_joint
#
# Bivariate random-walk Metropolis-Hastings update.
#
# proposal_cov is the 2x2 covariance matrix in transformed coordinates:
#
#   (atanh(phi), log(sigma2))
#
#==============================================================================

sample_phi_sigma_joint <- function(
    current_phi,
    current_sigma2,
    h,
    mu,
    proposal_cov = matrix(
      c(
        0.010, -0.006,
        -0.006,  0.030
      ),
      nrow = 2,
      byrow = TRUE
    ),
    phi_prior_mean = 0.95,
    phi_prior_var  = 0.05,
    shape_prior    = 2.5,
    scale_prior    = 0.025
){

  #--------------------------------------------------------------------------
  # Validation
  #--------------------------------------------------------------------------

  if(abs(current_phi) >= 1){
    stop("current_phi must satisfy |phi| < 1.")
  }

  if(current_sigma2 <= 0){
    stop("current_sigma2 must be positive.")
  }

  if(!all(dim(proposal_cov) == c(2,2))){
    stop("proposal_cov must be a 2 x 2 covariance matrix.")
  }


  #--------------------------------------------------------------------------
  # Current transformed coordinates
  #--------------------------------------------------------------------------

  z_current <-
    c(
      atanh(current_phi),
      log(current_sigma2)
    )


  #--------------------------------------------------------------------------
  # Draw joint Gaussian random-walk proposal
  #
  # We generate it manually using chol(), so no extra package is required.
  #--------------------------------------------------------------------------

  chol_cov <-
    chol(proposal_cov)


  proposal_step <-
    as.numeric(
      t(chol_cov) %*%
        rnorm(2)
    )


  z_proposed <-
    z_current +
    proposal_step


  #--------------------------------------------------------------------------
  # Evaluate transformed posterior
  #--------------------------------------------------------------------------

  log_post_current <-
    log_target_transformed(
      z               = z_current,
      h               = h,
      mu              = mu,
      phi_prior_mean  = phi_prior_mean,
      phi_prior_var   = phi_prior_var,
      shape_prior     = shape_prior,
      scale_prior     = scale_prior
    )


  log_post_proposed <-
    log_target_transformed(
      z               = z_proposed,
      h               = h,
      mu              = mu,
      phi_prior_mean  = phi_prior_mean,
      phi_prior_var   = phi_prior_var,
      shape_prior     = shape_prior,
      scale_prior     = scale_prior
    )


  #--------------------------------------------------------------------------
  # Symmetric random-walk proposal
  #
  # q(z* | z) = q(z | z*)
  #
  # so proposal-density terms cancel.
  #--------------------------------------------------------------------------

  log_acceptance_ratio <-
    log_post_proposed -
    log_post_current


  #--------------------------------------------------------------------------
  # Accept / reject
  #--------------------------------------------------------------------------

  accepted <-
    log(runif(1)) <
    min(
      0,
      log_acceptance_ratio
    )


  if(accepted){

    final_z <-
      z_proposed

  } else {

    final_z <-
      z_current

  }


  #--------------------------------------------------------------------------
  # Transform back
  #--------------------------------------------------------------------------

  phi_new <-
    tanh(final_z[1])

  sigma2_new <-
    exp(final_z[2])


  list(

    phi =
      phi_new,

    sigma2 =
      sigma2_new,

    sigma =
      sqrt(sigma2_new),

    accepted =
      accepted,

    log_acceptance_ratio =
      log_acceptance_ratio,

    z_phi =
      final_z[1],

    z_sigma2 =
      final_z[2]

  )
}


cat("Component 16b loaded successfully.\n")
