#==============================================================================
# COMPONENT: scripts/12_kalman_filter.R
#
# PURPOSE:
# Kalman Filter for the Hiraki et al. (2024) SV-in-Mean model, operating on
# the non-central chi-squared mixture (see 05_mixture_weights.R and
# 08_sample_mixture_indicators.R).
#
# Model:
#   y_t = beta*exp(h_t/2) + exp(h_t/2)*epsilon_t
#
# As established in 08_sample_mixture_indicators.R, y_star = log(y_t^2) is
# FIXED (independent of beta and h) and must not be re-demeaned by beta here.
# All beta-dependence enters through the 30-component mixture
# (m_tilde(s_t), v(s_t)), which approximates log[noncentral chi-squared_1(beta^2)].
#==============================================================================

library(here)

source(here("scripts","03_transform_data.R"))
source(here("scripts","05_mixture_weights.R"))
source(here("scripts","08_sample_mixture_indicators.R"))
source(here("scripts","10_state_space_setup.R"))


run_kalman_filter <- function(
    y_star,
    h_current,
    current_beta,
    current_mu,
    current_phi,
    current_sigma,
    initial_mean,
    initial_variance
){

  # Basic validation checks
  if(length(y_star) != length(h_current)){
    stop("ERROR: y_star and h_current must have same length")
  }
  if(any(is.na(y_star))){
    stop("ERROR: Missing values detected in transformed data")
  }

  T_months <- length(y_star)

  # Beta-dependent 30-component mixture approximation of
  # log[noncentral chi-squared_1(beta^2)]  (Hiraki et al., Eq. 10)
  mixture_result <- recalculate_mixture_weights(current_beta)

  component_prob <- calculate_mixture_probabilities(
    y_star = y_star,
    h = h_current,
    mixture_result = mixture_result
  )

  mixture_indicators <- sample_mixture_states(component_prob)

  # Demean by the SELECTED mixture component only -- y_star itself is
  # never adjusted by beta (Hiraki et al., Eq. 11)
  y_star_star <- y_star - mixture_result$mean[mixture_indicators]
  v2          <- mixture_result$var[mixture_indicators]

  # Allocate memory
  a_pred              <- numeric(T_months)
  P_pred              <- numeric(T_months)
  a_filt              <- numeric(T_months)
  P_filt              <- numeric(T_months)
  innovation          <- numeric(T_months)
  innovation_variance <- numeric(T_months)
  kalman_gain         <- numeric(T_months)
  log_likelihood      <- 0

  # Initial state setup
  a_prev <- initial_mean
  P_prev <- initial_variance

  # Kalman Filter recursion loop
  for(t in 1:T_months){

    # State Prediction Step
    a_pred[t] <- current_mu * (1 - current_phi) + current_phi * a_prev
    P_pred[t] <- (current_phi^2) * P_prev + (current_sigma^2)

    # Observation Prediction & Innovations
    innovation[t]          <- y_star_star[t] - a_pred[t]
    innovation_variance[t] <- P_pred[t] + v2[t]

    # Kalman Gain
    kalman_gain[t] <- P_pred[t] / innovation_variance[t]

    # State Update Step
    a_filt[t] <- a_pred[t] + kalman_gain[t] * innovation[t]
    P_filt[t] <- (1 - kalman_gain[t]) * P_pred[t]

    # Accumulate Likelihood Contribution
    log_likelihood <- log_likelihood + dnorm(innovation[t], mean = 0, sd = sqrt(innovation_variance[t]), log = TRUE)

    # Progress forward
    a_prev <- a_filt[t]
    P_prev <- P_filt[t]
  }

  return(list(
    filtered_mean       = a_filt,
    filtered_variance   = P_filt,
    predicted_mean      = a_pred,
    predicted_variance  = P_pred,
    y_star              = y_star,
    y_star_star         = y_star_star,
    mixture_indicator   = mixture_indicators,
    mixture_mean        = mixture_result$mean[mixture_indicators],
    mixture_variance    = v2,
    innovation          = innovation,
    innovation_variance = innovation_variance,
    kalman_gain         = kalman_gain,
    log_likelihood      = log_likelihood
  ))
}

# Execute the filter.
#
# h_current is a placeholder path here (zeros): the true latent path is only
# available after FFBS runs (13_FFBS.R). In the full Gibbs sampler this
# function is called each iteration with the previous sweep's FFBS draw.
h_placeholder <- rep(0, length(y_star))

kalman_output <- run_kalman_filter(
  y_star           = y_star,
  h_current        = h_placeholder,
  current_beta     = 0.5,
  current_mu       = current_mu,
  current_phi      = current_phi,
  current_sigma    = current_sigma,
  initial_mean     = initial_mean,
  initial_variance = initial_variance
)

#==============================================================================
# COMPLETE KALMAN FILTER OUTPUT INSPECTION
#==============================================================================
cat("\n")
cat("=====================================================\n")
cat(" COMPLETE KALMAN FILTER VARIABLE INSPECTION\n")
cat("=====================================================\n")

cat("\nNumber of observations verified:\n")
print(length(kalman_output$filtered_mean))

cat("\n==============================\n")
cat("SV-IN-MEAN TRANSFORMATION\n")
cat("==============================\n")

cat("\nFirst 10 raw inflation observations (y_raw):\n")
print(head(y_raw, 10))

cat("\nFirst 10 placeholder latent states (h_placeholder):\n")
print(head(h_placeholder, 10))

cat("\nFirst 10 transformed observations (y_star):\n")
print(head(kalman_output$y_star, 10))

cat("\nFirst 10 mixture indicators (s_t):\n")
print(head(kalman_output$mixture_indicator, 10))

cat("\nFirst 10 mixture means (m_tilde):\n")
print(head(kalman_output$mixture_mean, 10))

cat("\nFirst 10 mixture variances (v2):\n")
print(head(kalman_output$mixture_variance, 10))

cat("\nFirst 10 adjusted observations (y_star_star):\n")
print(head(kalman_output$y_star_star, 10))

cat("\n==============================\n")
cat("KALMAN FILTER PREDICTION & FILTER QUANTITIES\n")
cat("==============================\n")

cat("\nPredicted states (a_pred):\n")
print(head(kalman_output$predicted_mean, 10))

cat("\nPredicted variances (P_pred):\n")
print(head(kalman_output$predicted_variance, 10))

cat("\nFiltered states (a_filt):\n")
print(head(kalman_output$filtered_mean, 10))

cat("\nFiltered variances (P_filt):\n")
print(head(kalman_output$filtered_variance, 10))

cat("\nKalman Gain values (K_t):\n")
print(head(kalman_output$kalman_gain, 10))

cat("\n=====================================================\n")
cat("Total Complete System Log-Likelihood:", kalman_output$log_likelihood, "\n")
cat("=====================================================\n")
