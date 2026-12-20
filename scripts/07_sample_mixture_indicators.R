#==============================================================================
# COMPONENT: scripts/07_sample_mixture_indicators.R
# PURPOSE:
# Gibbs update of the mixture-component indicators s_t for the Bayesian
# SV-in-Mean model, using the non-central chi-squared mixture approximation
# Hiraki, Chib and Omori (2026).
# Observation Equation (SV-in-Mean):
# y_t = beta * exp(h_t/2) + exp(h_t/2) *   epsilon_t,,     epsilon_t, ~ N(0,1)
# Since y_t * exp(-h_t/2) = beta +   epsilon_t, ~ N(beta, 1), it follows that
# y_t^2 * exp(-h_t) = (beta +   epsilon_t,)^2 ~ noncentral chi-squared_1(lambda = beta^2)
# y_star = log(y_t^2) is therefore fixed (computed once in 03_transform_data.R)
# and must NOT be re-demeaned by beta here. All dependence on beta enters
# through the mixtures probabilities, are functions of lambda = (beta^2)]
# means and variances do not change with beta
#  y*_t = m_tilde(s_t) + h_t + v(s_t) * z_t
#==============================================================================

cat("\n--- Loading Component 07: Mixture Indicator Sampler ---\n")

library(here)

source(here("scripts", "05_mixture_weights.R"))

#==============================================================================
# Function: calculate_mixture_probabilities
# Posterior probability that observation t belongs to each of the 30
# mixture components, given the current latent volatility path h and the
# Posterior probability that observation t belongs to each of the 30
# mixture components, conditional on the current latent-volatility path.
# The component weights depend on beta, whereas the catalogue of shifted
# component means and variances remains fixed.
#==============================================================================

calculate_mixture_probabilities <- function(
    y_star,
    h,
    mixture_result
){

  #---------------------------------------------------------------------------
  # Dimensions
  #---------------------------------------------------------------------------

  T_months <- length(y_star)
  K_comps  <- length(mixture_result$prob)

  stopifnot(
    length(h) == T_months,
    length(mixture_result$mean) == K_comps,
    length(mixture_result$var) == K_comps,
    all(is.finite(y_star)),
    all(is.finite(h)),
    all(is.finite(mixture_result$mean)),
    all(is.finite(mixture_result$var)),
    all(mixture_result$var > 0),
    all(mixture_result$prob >= 0),
    abs(sum(mixture_result$prob) - 1) < 1e-10
  )

  #---------------------------------------------------------------------------
  # Residual: y*_t - h_t  ~  sum_k prob_k * N(m_tilde_k, v2_k)
  #---------------------------------------------------------------------------

  residual <- y_star - h

  #---------------------------------------------------------------------------
  # Expand vectors into matrices
  #---------------------------------------------------------------------------

  residual_matrix <- matrix(
    residual,
    nrow = T_months,
    ncol = K_comps,
    byrow = FALSE
  )

  mean_matrix <- matrix(
    mixture_result$mean,
    nrow = T_months,
    ncol = K_comps,
    byrow = TRUE
  )

  var_matrix <- matrix(
    mixture_result$var,
    nrow = T_months,
    ncol = K_comps,
    byrow = TRUE
  )

  prob_matrix <- matrix(
    mixture_result$prob,
    nrow = T_months,
    ncol = K_comps,
    byrow = TRUE
  )

  #---------------------------------------------------------------------------
  # Log Gaussian densities
  #---------------------------------------------------------------------------

  deviation <- residual_matrix - mean_matrix

  log_densities <-
    -0.5 * log(2 * pi * var_matrix) -
    (deviation^2) / (2 * var_matrix)

  #---------------------------------------------------------------------------
  # Posterior mixture weights
  #---------------------------------------------------------------------------

  log_weights <-
    log(prob_matrix) +
    log_densities

  #---------------------------------------------------------------------------
  # Log-Sum-Exp stabilization
  #---------------------------------------------------------------------------

  max_log <- apply(log_weights, 1, max)

  log_weights_stable <-
    log_weights -
    matrix(
      max_log,
      nrow = T_months,
      ncol = K_comps
    )

  weights <- exp(log_weights_stable)

  weight_sum <- pmax(rowSums(weights), 1e-300)

  component_prob <- weights / weight_sum


  return(component_prob)

}

#==============================================================================
# Function: sample_mixture_states
#
# Draws s_t from the discrete distribution given by each row of
# component_prob (inverse-CDF method).
#==============================================================================

sample_mixture_states <- function(component_prob) {

  T_months <- nrow(component_prob)
  K_comps  <- ncol(component_prob)

  cumulative_prob <- t(
    apply(component_prob, 1, cumsum)
  )

  # Protect against small floating-point errors
  cumulative_prob[, K_comps] <- 1

  uniform_draws <- runif(T_months)

  sampled_states <-
    rowSums(
      cumulative_prob <
        matrix(
          uniform_draws,
          nrow = T_months,
          ncol = K_comps
        )
    ) + 1L

  stopifnot(
    all(sampled_states >= 1L),
    all(sampled_states <= K_comps)
  )

  as.integer(sampled_states)
}

#==============================================================================
# Function: sample_mixture_indicators
#
# Convenience wrapper: recomputes the beta-dependent 30-component mixture
# and draws indicators for the full Gibbs step in one call.
#==============================================================================

sample_mixture_indicators <- function(
    y_star,
    h,
    current_beta
){

  mixture_result <- recalculate_mixture_weights(current_beta)

  component_prob <- calculate_mixture_probabilities(
    y_star = y_star,
    h = h,
    mixture_result = mixture_result
  )

  sampled_states <- sample_mixture_states(component_prob)

  list(
    indicators    = sampled_states,
    probabilities = component_prob,
    mixture_result = mixture_result
  )

}

cat("Component 07 loaded successfully.\n")


#==============================================================================
# TEST THE COMPONENT
#==============================================================================

if (
  exists("RUN_COMPONENT_TESTS", inherits = TRUE) &&
  isTRUE(RUN_COMPONENT_TESTS)
) {

  cat("\nTesting mixture indicator sampler...\n")

  h_test_07 <- rep(0, length(y_star))

  indicator_draw <- sample_mixture_indicators(
    y_star       = y_star,
    h            = h_test_07,
    current_beta = 0.99
  )

  probability_error <-
    max(abs(rowSums(indicator_draw$probabilities) - 1))

  cat("=========================================\n")
  cat(" MIXTURE INDICATOR SAMPLER TEST\n")
  cat("=========================================\n")
  cat("Observations             :",
      length(indicator_draw$indicators), "\n")
  cat("Maximum probability error:",
      probability_error, "\n")
  cat("First 10 indicators      :",
      head(indicator_draw$indicators, 10), "\n")
  cat("Minimum indicator        :",
      min(indicator_draw$indicators), "\n")
  cat("Maximum indicator        :",
      max(indicator_draw$indicators), "\n")
  cat("=========================================\n")
}
