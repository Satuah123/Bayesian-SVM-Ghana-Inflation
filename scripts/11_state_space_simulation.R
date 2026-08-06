#==============================================================================
# SCRIPT: 08_state_simulation.R
# PURPOSE: Simulate latent volatility states from the Bayesian SVM state space
#==============================================================================

library(here)

# Load state space structure
source(here("scripts","10_state_space_setup.R"))


set.seed(123)


# Number of observations
T_months <- length(y_star)


# Storage
h_sim <- numeric(T_months)


# Mixture component storage
component <- sample(
  1:30,
  size=T_months,
  replace=TRUE,
  prob=rep(1/30,30)
)


# Initial state
h_sim[1] <- rnorm(
  1,
  mean = initial_mean,
  sd = sqrt(initial_variance)
)


# Simulate latent volatility
for(t in 2:T_months){
  
  h_sim[t] <-
    transition_mean(h_sim[t-1]) +
    rnorm(
      1,
      mean=0,
      sd=sqrt(transition_variance)
    )
  
}


# Create simulated dataset

simulation_results <- data.frame(
  
  Date=cpi$Date,
  
  Inflation=cpi$Inflation,
  
  y_star=y_star,
  
  h=h_sim
  
)


print(head(simulation_results))

summary(h_sim)


plot(
  simulation_results$Date,
  simulation_results$h,
  type="l",
  main="Simulated Latent Volatility Process",
  xlab="Date",
  ylab="h_t"
)