#==============================================================================
# COMPONENT: scripts/07_prepare_state_space.R
# PURPOSE : Prepare Gaussian state-space observation equation for FFBS
#
# Hiraki et al. Equation (11):
#
# y*_t = m_tilde(s_t) + h_t + v(s_t) z_t
#
# Therefore:
#
# y**_t = y*_t - m_tilde(s_t)
#       = h_t + v(s_t) z_t
#
#==============================================================================


library(here)


#------------------------------------------------------------------------------
# Load previous components
#------------------------------------------------------------------------------

source(here("scripts", "05_mixture_weights.R"))
source(here("scripts", "08_sample_mixture_indicators.R"))


#==============================================================================
# Function: Prepare state-space observation equation
#==============================================================================


prepare_state_space <- function(
    y_star,
    sampled_states,
    mixture_result
){
  
  T <- length(y_star)
  
  
  # Storage
  
  y_adjusted <- numeric(T)
  
  observation_variance <- numeric(T)
  
  
  #--------------------------------------------------------------------------
  # Extract component-specific parameters
  #--------------------------------------------------------------------------
  
  for(t in 1:T){
    
    # Selected mixture component
    k <- sampled_states[t]
    
    
    # Remove mixture mean
    y_adjusted[t] <-
      y_star[t] -
      mixture_result$mean[k]
    
    
    # Observation variance
    observation_variance[t] <-
      mixture_result$var[k]
    
  }
  
  
  return(
    list(
      
      y_adjusted = y_adjusted,
      
      observation_variance = observation_variance,
      
      observation_sd = sqrt(observation_variance),
      
      states = sampled_states
      
    )
  )
  
}



#==============================================================================
# Test Run
#==============================================================================


# Current beta

beta_test <- 0.5


# Generate mixture parameters

mixture_result <-
  recalculate_mixture_weights(beta_test)



# Temporary volatility

h_test <- rep(0,length(y_star))



# Calculate mixture probabilities

component_prob <-
  calculate_mixture_probabilities(
    y_star = y_star,
    h = h_test,
    mixture_result = mixture_result
  )



# Sample component indicators

s_test <-
  sample_mixture_states(component_prob)



# Prepare state-space data

state_space_data <-
  prepare_state_space(
    y_star = y_star,
    sampled_states = s_test,
    mixture_result = mixture_result
  )



#==============================================================================
# Diagnostics
#==============================================================================


cat("\n=====================================\n")
cat("STATE SPACE PREPARATION RESULTS\n")
cat("=====================================\n")


cat("\nFirst 10 sampled states:\n")

print(head(state_space_data$states,10))



cat("\nFirst 10 adjusted observations:\n")

print(head(state_space_data$y_adjusted,10))



cat("\nFirst 10 observation variances:\n")

print(head(state_space_data$observation_variance,10))



cat("\nNumber of observations:\n")

print(length(state_space_data$y_adjusted))



cat("\nAny missing values?\n")

print(any(is.na(state_space_data$y_adjusted)))

#==============================================================================
# FULL MANUAL VERIFICATION TABLE
#==============================================================================


# Number of observations to display

n_check <- 10


# Extract assigned component probabilities

assigned_probability <- numeric(n_check)

maximum_probability <- numeric(n_check)

maximum_component <- numeric(n_check)


for(t in 1:n_check){
  
  # Probability of the sampled component
  
  assigned_probability[t] <-
    component_prob[t, s_test[t]]
  
  
  # Maximum posterior probability
  
  maximum_probability[t] <-
    max(component_prob[t,])
  
  
  # Component with highest probability
  
  maximum_component[t] <-
    which.max(component_prob[t,])
  
}



verification_table <- data.frame(
  
  Time = 1:n_check,
  
  
  y_star = y_star[1:n_check],
  
  
  Sampled_Component = s_test[1:n_check],
  
  
  Sampled_Component_Probability =
    assigned_probability,
  
  
  Highest_Probability_Component =
    maximum_component,
  
  
  Highest_Component_Probability =
    maximum_probability,
  
  
  mixture_mean =
    mixture_result$mean[s_test[1:n_check]],
  
  
  mixture_variance =
    mixture_result$var[s_test[1:n_check]],
  
  
  y_star_star =
    state_space_data$y_adjusted[1:n_check]
  
)



cat("\n====================================================\n")
cat("MANUAL VERIFICATION: FIRST 10 OBSERVATIONS\n")
cat("====================================================\n")


print(
  round(
    verification_table,
    6
  )
)

plot(
  y_star,
  mixture_result$mean[s_test],
  xlab = "Observed y_star",
  ylab = "Assigned mixture mean",
  main = "Mixture Assignment Diagnostic"
)

abline(0,1)