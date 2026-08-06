#==============================================================================
# COMPONENT: scripts/08_sample_mixture_indicators.R
# PURPOSE:
# Gibbs update of the mixture-component indicators s_t for the Bayesian
# SV-in-Mean model, using the non-central chi-squared mixture approximation
# of Hiraki, Chib and Omori (2024).
#
# Observation Equation (SV-in-Mean):
#   y_t = beta * exp(h_t/2) + exp(h_t/2) * eta_t,   eta_t ~ N(0,1)
#
# Since y_t * exp(-h_t/2) = beta + eta_t ~ N(beta, 1), it follows that
#   y_t^2 * exp(-h_t) = (beta + eta_t)^2 ~ noncentral chi-squared_1(lambda = beta^2)
#
# y_star = log(y_t^2) is therefore fixed (computed once in 03_transform_data.R)
# and must NOT be re-demeaned by beta here. All dependence on beta enters
# through the 30-component mixture (mean/var/weight), which approximates
# log[noncentral chi-squared_1(beta^2)] via recalculate_mixture_weights()
# in 05_mixture_weights.R (Hiraki et al., Equation 10):
#
#   y*_t = m_tilde(s_t) + h_t + v(s_t) * z_t      (Hiraki et al., Equation 11)
#==============================================================================

cat("\n--- Loading Component 08: Mixture Indicator Sampler ---\n")

library(here)

source(here("scripts", "05_mixture_weights.R"))

#==============================================================================
# Function: calculate_mixture_probabilities
#
# Posterior probability that observation t belongs to each of the 30
# mixture components, given the current latent volatility path h and the
# beta-dependent mixture (mean/var/weight) supplied in mixture_result.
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

  #---------------------------------------------------------------------------
  # Residual: y*_t - h_t  ~  sum_k prob_k * N(m_tilde_k, v2_k)   (Eq. 11)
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

  component_prob <-
    weights /
    rowSums(weights)

  component_prob

}

#==============================================================================
# Function: sample_mixture_states
#
# Draws s_t from the discrete distribution given by each row of
# component_prob (inverse-CDF method).
#==============================================================================

sample_mixture_states <- function(component_prob){

  T_months <- nrow(component_prob)

  cumulative_prob <- t(
    apply(component_prob, 1, cumsum)
  )

  sampled_states <-
    rowSums(
      cumulative_prob <
        runif(T_months)
    ) + 1L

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

cat("Component 08 loaded successfully.\n")


#==============================================================================
# TEST THE COMPONENT
#==============================================================================

cat("\nTesting mixture indicator sampler...\n")

# Self-contained placeholder path for h; the real Gibbs sampler will pass
# the FFBS draw instead. Defined locally so this script does not depend on
# a variable created outside the pipeline.
h_test_08 <- rep(0, length(y_star))

indicator_draw <- sample_mixture_indicators(
  y_star       = y_star,
  h            = h_test_08,
  current_beta = 0.99
)

cat("=========================================\n")
cat(" MIXTURE INDICATOR SAMPLER TEST\n")
cat("=========================================\n")

cat("Observations        :", length(indicator_draw$indicators), "\n")

cat(
  "Probability sums   :",
  head(rowSums(indicator_draw$probabilities)),
  "\n"
)

cat(
  "First 10 indicators:",
  head(indicator_draw$indicators, 10),
  "\n"
)

cat("=========================================\n")
