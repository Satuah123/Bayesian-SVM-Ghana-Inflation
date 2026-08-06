#==============================================================================
# COMPONENT: scripts/13b_mixture_correction.R
# PURPOSE:
# Metropolis-Hastings correction for the approximation error introduced by
# linearising the SV-in-Mean observation equation via the 30-component
# non-central mixture (Hiraki et al., 2024; Omori et al., 2007).
#
# The FFBS draw of h in 13_FFBS.R is EXACT for the mixture-linearised model,
# but only APPROXIMATE for the true SV-in-Mean model, because the mixture
# itself only approximates log[noncentral chi-squared_1(beta^2)]. Both papers
# correct for this with an additional accept/reject (reweighting) step that
# compares the TRUE observation density to the mixture-implied density.
#
# Per-observation correction weight:
#
#   w_t(h_t) = f_true(y_t | h_t, beta) / f_mixture(y*_t | h_t, s_t)
#
# Acceptance probability for a full-path FFBS proposal h_new (drawn under
# mixture indicators s_new) against the current accepted path h_old
# (drawn under s_old):
#
#   alpha = min(1, [prod_t w_t(h_new_t)] / [prod_t w_t(h_old_t)])
#
# The Jacobian of y* = log(y^2) with respect to y depends only on the FIXED,
# observed data y_t (never on h), so it appears identically in numerator and
# denominator and cancels exactly from this ratio -- it does not need to be
# computed here.
#
# Usage within one Gibbs sweep:
#   08/12 draw mixture indicators s | beta, h_old
#   13     draws h_new via FFBS under the linear Gaussian approximation
#   13b    accepts/rejects h_new against h_old using this correction
#   14-17  update beta, mu, phi, sigma given the (possibly corrected) h
#==============================================================================

cat("\n--- Loading Component 13b: FFBS Mixture-Correction Step ---\n")

#==============================================================================
# Function: log_correction_weight
#
# log f_true(y | h, beta) - log f_mixture(y* | h, s), summed over t.
#==============================================================================

log_correction_weight <- function(
    y_raw,
    y_star,
    h,
    current_beta,
    mixture_mean_selected,
    mixture_var_selected
){

  #---------------------------------------------------------------------------
  # True SV-in-Mean observation density:
  #   y_t | h_t, beta ~ N(beta * exp(h_t/2), exp(h_t))
  #---------------------------------------------------------------------------

  log_f_true <- sum(
    dnorm(
      y_raw,
      mean = current_beta * exp(h / 2),
      sd   = exp(h / 2),
      log  = TRUE
    )
  )

  #---------------------------------------------------------------------------
  # Mixture-implied density used by the FFBS linearisation:
  #   y*_t | h_t, s_t ~ N(h_t + m_tilde(s_t), v2(s_t))
  #---------------------------------------------------------------------------

  log_f_mixture <- sum(
    dnorm(
      y_star,
      mean = h + mixture_mean_selected,
      sd   = sqrt(mixture_var_selected),
      log  = TRUE
    )
  )

  log_f_true - log_f_mixture

}

#==============================================================================
# Function: correct_ffbs_draw
#
# Independence Metropolis-Hastings accept/reject between the previously
# accepted state (h_old, mixture parameters for s_old) and a freshly-drawn
# FFBS proposal (h_new, mixture parameters for s_new), targeting the TRUE
# SV-in-Mean posterior rather than the mixture-linearised approximation.
#==============================================================================

correct_ffbs_draw <- function(
    y_raw,
    y_star,
    current_beta,
    h_old, mixture_mean_old, mixture_var_old,
    h_new, mixture_mean_new, mixture_var_new
){

  log_w_new <- log_correction_weight(
    y_raw, y_star, h_new, current_beta,
    mixture_mean_new, mixture_var_new
  )

  log_w_old <- log_correction_weight(
    y_raw, y_star, h_old, current_beta,
    mixture_mean_old, mixture_var_old
  )

  log_alpha <- min(0, log_w_new - log_w_old)

  accepted <- log(runif(1)) < log_alpha

  if(accepted){
    h_final <- h_new
  }else{
    h_final <- h_old
  }

  list(
    h         = h_final,
    accepted  = accepted,
    log_alpha = log_alpha,
    log_w_new = log_w_new,
    log_w_old = log_w_old
  )

}

cat("Component 13b loaded successfully.\n")

#==============================================================================
# TEST: correction between the placeholder path (12) and the FFBS draw (13)
#==============================================================================

cat("\nTesting FFBS mixture-correction step...\n")

correction_result <- correct_ffbs_draw(
  y_raw            = y_raw,
  y_star           = y_star,
  current_beta     = 0.5,
  h_old            = h_placeholder,
  mixture_mean_old = kalman_output$mixture_mean,
  mixture_var_old  = kalman_output$mixture_variance,
  h_new            = latent_states_draw,
  mixture_mean_new = kalman_output$mixture_mean,
  mixture_var_new  = kalman_output$mixture_variance
)

cat("=========================================\n")
cat(" FFBS MIXTURE-CORRECTION TEST\n")
cat("=========================================\n")
cat("log weight (new draw) :", round(correction_result$log_w_new, 4), "\n")
cat("log weight (old draw) :", round(correction_result$log_w_old, 4), "\n")
cat("log acceptance ratio  :", round(correction_result$log_alpha, 4), "\n")
cat("Accepted              :", correction_result$accepted, "\n")
cat("=========================================\n")
