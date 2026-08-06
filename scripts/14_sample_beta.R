#==============================================================================
# COMPONENT: scripts/14_sample_beta.R
# PURPOSE:
# Metropolis-Hastings sampler for beta in the Bayesian SV-in-Mean model
#
# Samples:
#     beta | y, h
#
# Observation equation:
#
#     y_t = beta * exp(h_t/2) + exp(h_t/2) * epsilon_t
#
#     epsilon_t ~ N(0,1)
#
# Therefore,
#
#     y_t | h_t, beta ~ N(beta exp(h_t/2), exp(h_t))
#
#==============================================================================

cat("\n")
cat("=========================================\n")
cat(" LOADING BETA SAMPLER\n")
cat("=========================================\n\n")

#------------------------------------------------------------------------------
# Metropolis-Hastings Beta Sampler
#------------------------------------------------------------------------------

sample_beta <- function(
    current_beta,
    y_raw,
    h,
    proposal_sd = 0.15
){
  
  #---------------------------------------------------------------------------
  # Prior
  #
  # beta ~ N(0,10^2)
  #---------------------------------------------------------------------------
  
  beta_mean <- 0
  
  beta_sd <- 10
  
  #---------------------------------------------------------------------------
  # Log Posterior
  #---------------------------------------------------------------------------
  
  log_posterior_beta <- function(beta){
    
    # Conditional mean
    
    mu_y <- beta * exp(h / 2)
    
    # Conditional standard deviation
    
    sd_y <- exp(h / 2)
    
    # Log-likelihood
    
    log_likelihood <- sum(
      
      dnorm(
        
        x = y_raw,
        
        mean = mu_y,
        
        sd = sd_y,
        
        log = TRUE
        
      )
      
    )
    
    # Log-prior
    
    log_prior <- dnorm(
      
      beta,
      
      mean = beta_mean,
      
      sd = beta_sd,
      
      log = TRUE
      
    )
    
    log_likelihood + log_prior
    
  }
  
  #---------------------------------------------------------------------------
  # Random-Walk Proposal
  #---------------------------------------------------------------------------
  
  proposed_beta <- rnorm(
    
    n = 1,
    
    mean = current_beta,
    
    sd = proposal_sd
    
  )
  
  #---------------------------------------------------------------------------
  # Metropolis-Hastings Ratio
  #---------------------------------------------------------------------------
  
  log_acceptance_ratio <-
    
    log_posterior_beta(proposed_beta) -
    
    log_posterior_beta(current_beta)
  
  #---------------------------------------------------------------------------
  # Accept / Reject
  #---------------------------------------------------------------------------
  
  if(log(runif(1)) < log_acceptance_ratio){
    
    beta_new <- proposed_beta
    
    accepted <- TRUE
    
  }else{
    
    beta_new <- current_beta
    
    accepted <- FALSE
    
  }
  
  return(
    
    list(
      
      beta = beta_new,
      
      accepted = accepted,
      
      log_acceptance_ratio = log_acceptance_ratio
      
    )
    
  )
  
}

cat("Beta sampler loaded successfully.\n")

#==============================================================================
# Test the Sampler
#==============================================================================

beta_test <- numeric(1000)

beta_current <- 0.5

accept_count <- 0

# Self-contained placeholder path for h; the real Gibbs sampler passes the
# FFBS draw instead. Defined locally so this demo does not depend on a
# variable created outside this script.
latent_states_test_14 <- rep(0, length(y_raw))

for(i in 1:1000){
  
  result <- sample_beta(
    
    current_beta = beta_current,
    
    y_raw = y_raw,
    
    h = latent_states_test_14,
    
    proposal_sd = 0.10
    
  )
  
  beta_current <- result$beta
  
  beta_test[i] <- beta_current
  
  if(result$accepted){
    
    accept_count <- accept_count + 1
    
  }
  
}


beta_clean <- beta_test[101:1000]


#==============================================================================
# Diagnostics
#==============================================================================

cat("\n=========================================\n")
cat(" BETA SAMPLER DIAGNOSTICS\n")
cat("=========================================\n")

cat("Acceptance rate :", round(accept_count/1000,3), "\n")

cat("Posterior mean  :", mean(beta_clean), "\n")

cat("Posterior SD    :", sd(beta_clean), "\n")

cat("Posterior median:", median(beta_clean), "\n")

cat("95% Credible Interval:\n")

print(quantile(beta_clean,c(.025,.975)))

cat("Academic Mean  :", mean(beta_clean), "\n")
cat("Academic Median:", median(beta_clean), "\n")

print(quantile(beta_clean, c(0.025, 0.975)))

cat("=========================================\n")

#------------------------------------------------------------------------------
# Trace Plot Presentation for Thesis
#------------------------------------------------------------------------------

# 1. Plot the FULL test array so the timeline matches your 1000 steps
plot(
  beta_test,
  type = "l",
  xlab = "Iteration",
  ylab = expression(beta),
  main = "Metropolis-Hastings Trace Plot for Beta",
  col = "gray40",       # Sophisticated slate color
  las = 1               # Turns y-axis text horizontally for easy reading
)

# 2. Overlay your clean post-burn-in academic mean line
abline(h = mean(beta_clean), lty = 2, col = "darkred", lwd = 2)

# 3. Add a vertical line explicitly showing where your burn-in cutoff is
abline(v = 100, lty = 3, col = "blue", lwd = 1.5)

# 4. Text annotation explaining the cutoff to your examiners
text(120, min(beta_test) + 0.05, "Burn-in Cutoff (100 steps)", col = "blue", pos = 4, cex = 0.8)
