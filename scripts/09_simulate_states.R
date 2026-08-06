#===========================================================
# 09_simulate_states.R
# Simulate latent volatility states
#===========================================================


library(here)


source(here("scripts","10_state_space_setup.R"))


set.seed(123)


T_months <- length(y_star)


h_sim <- numeric(T_months)


# Initial state

h_sim[1] <- rnorm(
  1,
  mean = initial_mean,
  sd = sqrt(initial_variance)
)


# Generate states

for(t in 2:T_months){
  
  h_sim[t] <- 
    transition_mean(h_sim[t-1]) +
    rnorm(
      1,
      mean=0,
      sd=sqrt(transition_variance)
    )
  
}


cat("Simulation completed\n\n")


summary(h_sim)


plot(
  h_sim,
  type="l",
  main="Simulated Latent Volatility h_t",
  ylab="h_t",
  xlab="Month"
)