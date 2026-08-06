#==============================================================================
# Purpose:
# Construct the Linear Gaussian State Space Representation
# after the 30-component mixture approximation.
#
# Reference:
# Hiraki et al. (Journal of Econometrics)
# Equations (11) and (12)
#==============================================================================

cat("\n")
cat("=====================================================\n")
cat("STATE SPACE MODEL SETUP\n")
cat("=====================================================\n")

#==============================================================================
# COMPONENT: scripts/05_state_space_setup.R
# PURPOSE: State Space Initialization for Bayesian SVM
#==============================================================================

library(here)

# Load transformed data
source(here("scripts","03_transform_data.R"))

#------------------------------------------------------------------------------
# Data dimensions
#------------------------------------------------------------------------------

if(!exists("y_star")){
  stop("y_star not found. Run 03_transform_data.R first.")
}

T_months <- length(y_star)

cat("Number of observations :", T_months, "\n")
cat("First transformed observations:\n")
print(head(y_star))
cat("\n")
# Load mixture table
source(here("scripts","04_mixture_setup.R"))

# Load beta-dependent weight function
source(here("scripts","05_mixture_weights.R"))
#------------------------------------------------------------------------------
# Current parameter values
#
# These are only initial values.
# During MCMC they will be updated every iteration.
#------------------------------------------------------------------------------

current_mu    <- 0.00
current_phi   <- 0.95
current_sigma <- 0.20

#------------------------------------------------------------------------------
# Initial state distribution
#
# h1 ~ N(mu, sigma²/(1-phi²))
# Equation (12)
#------------------------------------------------------------------------------

initial_mean <- current_mu

initial_variance <-
  current_sigma^2 /
  (1 - current_phi^2)

#------------------------------------------------------------------------------
# Transition Equation
#
# h(t+1) = mu(1-phi) + phi*h(t) + sigma*eta(t)
#
# Equation (12)
#------------------------------------------------------------------------------

transition_mean <- function(h){
  
  current_mu*(1-current_phi) +
    current_phi*h
  
}

transition_variance <- current_sigma^2

#------------------------------------------------------------------------------
# Observation Equation
#
# y* = m_tilde + h + error
#
# Equation (11)
#
# Mean:
#     m_tilde + h
#
# Variance:
#     v2
#------------------------------------------------------------------------------

observation_mean <- function(h, m_tilde){
  
  m_tilde + h
  
}

observation_variance <- function(v2){
  
  v2
  
}

#------------------------------------------------------------------------------
# Assemble State Space Model
#------------------------------------------------------------------------------

state_space <- list(
  
  observation_mean      = observation_mean,
  
  observation_variance  = observation_variance,
  
  transition_mean       = transition_mean,
  
  transition_variance   = transition_variance,
  
  initial_mean          = initial_mean,
  
  initial_variance      = initial_variance
  
)

#------------------------------------------------------------------------------
# Display Summary
#------------------------------------------------------------------------------

cat("=====================================================\n")
cat("STATE SPACE MODEL SUMMARY\n")
cat("=====================================================\n\n")

cat("Number of observations :", T_months, "\n\n")

cat("Initial Parameters\n")
cat("------------------\n")
cat("mu    =", current_mu, "\n")
cat("phi   =", current_phi, "\n")
cat("sigma =", current_sigma, "\n\n")

cat("Initial State Distribution\n")
cat("--------------------------\n")
cat("Mean     =", initial_mean, "\n")
cat("Variance =", round(initial_variance,6), "\n\n")

cat("Observation Equation\n")
cat("--------------------\n")
cat("y*_t = m_tilde(s_t) + h_t + epsilon_t\n")
cat("epsilon_t ~ N(0, v2(s_t))\n\n")

cat("State Transition Equation\n")
cat("-------------------------\n")
cat("h_{t+1} = mu(1-phi) + phi*h_t + sigma*eta_t\n")
cat("eta_t ~ N(0,1)\n\n")

cat("State Space Objects\n")
cat("-------------------\n")
print(names(state_space))

cat("\nPreview of transformed observations\n")
print(head(data.frame(
  Date = cpi$Date,
  Inflation = cpi$Inflation,
  y_star = y_star
)))

cat("\nState Space Setup Completed Successfully.\n")