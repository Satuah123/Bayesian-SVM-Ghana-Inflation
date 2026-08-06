#==============================================================================
# COMPONENT: scripts/05_mixture_weights.R
# PURPOSE : Construct the 30-component Gaussian mixture approximation
#           of log(χ²₁(β²)) following Equation (10) of Hiraki et al.
#==============================================================================

library(here)

#------------------------------------------------------------------------------
# Load the verified 10-component mixture parameters
#------------------------------------------------------------------------------

source(here("scripts", "04_mixture_setup.R"))

#==============================================================================
# Function: Recalculate 30-component mixture weights
#==============================================================================

recalculate_mixture_weights <- function(current_beta){
  
  # λ = β²
  lambda_val <- current_beta^2
  
  # Number of original Hiraki components
  K <- length(hiraki_p)
  
  # J = 2  (there are three sub-components: j = 0,1,2)
  J <- 2
  
  # Storage
  w_matrix       <- matrix(0, nrow = K, ncol = J + 1)
  m_tilde_matrix <- matrix(0, nrow = K, ncol = J + 1)
  
  #--------------------------------------------------------------------------
  # Compute unnormalised weights (Equation 10)
  #--------------------------------------------------------------------------
  
  for(i in 1:K){
    
    for(j in 0:J){
      
      gamma_part     <- gamma(0.5 + j)
      factorial_part <- factorial(j)
      power_of_two   <- 2^j
      
      numerator_j <- (lambda_val / 2)^j
      
      # Equation (10)
      exp_adjustment <- exp(
        hiraki_m[i] * j +
          (j^2 * hiraki_v2[i]) / 2
      )
      
      # Unnormalised weight
      w_matrix[i, j + 1] <-
        hiraki_p[i] *
        exp_adjustment *
        (1 / (power_of_two *
                factorial_part *
                gamma_part)) *
        numerator_j
      
      # Shifted mean
      m_tilde_matrix[i, j + 1] <-
        hiraki_m[i] +
        j * hiraki_v2[i]
      
    }
    
  }
  
  #--------------------------------------------------------------------------
  # Convert matrices to vectors
  #--------------------------------------------------------------------------
  
  p_tilde_vector <- as.vector(t(w_matrix))
  m_tilde_vector <- as.vector(t(m_tilde_matrix))
  v2_vector      <- rep(hiraki_v2, each = J + 1)
  
  #--------------------------------------------------------------------------
  # Normalise probabilities (Equation 10)
  #--------------------------------------------------------------------------
  
  p_tilde_vector <- p_tilde_vector / sum(p_tilde_vector)
  
  # Safety check
  stopifnot(abs(sum(p_tilde_vector) - 1) < 1e-12)
  
  #--------------------------------------------------------------------------
  # Return results
  #--------------------------------------------------------------------------
  
  return(list(
    
    prob = p_tilde_vector,
    
    mean = m_tilde_vector,
    
    var  = v2_vector
    
  ))
  
}

cat("[SETUP] 30-component mixture recalculator successfully loaded.\n")

#==============================================================================
# Example Test
#==============================================================================

current_beta <- 0.5

mixture_result <- recalculate_mixture_weights(current_beta)

cat("\n=====================================\n")
cat("30-COMPONENT MIXTURE APPROXIMATION\n")
cat("=====================================\n")

cat("Current beta :", current_beta, "\n\n")

cat("Mixture Probabilities\n")
print(round(mixture_result$prob, 8))

cat("\nMixture Means\n")
print(round(mixture_result$mean, 6))

cat("\nMixture Variances\n")
print(round(mixture_result$var, 6))

cat("\n-------------------------------------\n")
cat("Validation Checks\n")
cat("-------------------------------------\n")

cat("Number of Components :", length(mixture_result$prob), "\n")

cat("Sum of Probabilities :", sum(mixture_result$prob), "\n")

cat("Minimum Probability  :", min(mixture_result$prob), "\n")

cat("Maximum Probability  :", max(mixture_result$prob), "\n")

cat("Any NA?              :", any(is.na(mixture_result$prob)), "\n")

cat("Any Negative?        :", any(mixture_result$prob < 0), "\n")

#==============================================================================
# Create summary table
#==============================================================================

mixture_table <- data.frame(
  
  Component   = 1:length(mixture_result$prob),
  
  Probability = mixture_result$prob,
  
  Mean        = mixture_result$mean,
  
  Variance    = mixture_result$var
  
)

cat("\n=====================================\n")
cat("30-COMPONENT MIXTURE TABLE\n")
cat("=====================================\n")

print(mixture_table)

#==============================================================================
# Optional: Save for subsequent Gibbs sampler scripts
#==============================================================================

# save(
#   mixture_table,
#   file = here("output", "30_component_mixture.R")
# )