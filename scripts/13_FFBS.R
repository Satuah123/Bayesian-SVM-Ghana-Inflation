#==============================================================================
# COMPONENT: scripts/13_ffbs.R
# PURPOSE: High-Performance Carter-Kohn FFBS for SV-in-Mean Model
#==============================================================================

sample_latent_states <- function(
    kf_output,       # Dynamic list output from run_kalman_filter()
    current_phi      # Current AR(1) state persistence parameter
){

  # Local aliases to guarantee high-speed vectorized pointer access
  a_f <- kf_output$filtered_mean
  P_f <- kf_output$filtered_variance
  a_p <- kf_output$predicted_mean
  P_p <- kf_output$predicted_variance
  phi <- current_phi

  T_months <- length(a_f)
  sampled_states <- numeric(T_months)

  #---------------------------------------------------------------------------
  # 1. Draw Terminal State h_T
  #---------------------------------------------------------------------------
  sampled_states[T_months] <- rnorm(
    n    = 1,
    mean = a_f[T_months],
    sd   = sqrt(max(P_f[T_months], 1e-10))
  )

  #---------------------------------------------------------------------------
  # 2. Backward Simulation Loop (T-1 down to 1)
  #---------------------------------------------------------------------------
  for (t in (T_months - 1):1) {

    # Backward Smoothing Gain
    J_t <- (P_f[t] * phi) / max(P_p[t + 1], 1e-12)

    # Conditional Mean
    h_mean <- a_f[t] + J_t * (sampled_states[t + 1] - a_p[t + 1])

    # Conditional Variance with Precision Floor Protection
    h_var  <- max(P_f[t] - (J_t^2) * P_p[t + 1], 1e-10)

    # Draw latent volatility state for month t
    sampled_states[t] <- rnorm(n = 1, mean = h_mean, sd = sqrt(h_var))
  }

  return(sampled_states)
}

#==============================================================================
# TESTING PASS & SAFE PERFORMANCE VERIFICATION
#==============================================================================

# check for the correct kf execution object
if (!exists("kalman_output")) {
  stop("Error: 'kalman_output' not found. Ensure your Kalman Filter script is run first.")
}

# Run one high-speed test state update pass
latent_states_draw <- sample_latent_states(
  kf_output   = kalman_output, # FIXED: Scoping mapped correctly
  current_phi = 0.95
)

# Print a tight summary statement
cat("\n=========================================\n")
cat(" FFBS Simulation Pass Completed Successfully\n")
cat("=========================================\n")
cat("Observations Evaluated :", length(latent_states_draw), "\n")
cat("Posterior Path Mean    :", round(mean(latent_states_draw), 4), "\n")
cat("Posterior Path SD      :", round(sd(latent_states_draw), 4), "\n")
cat("=========================================\n")


# Single optimized plotting display block

plot(
  seq_along(latent_states_draw),
  latent_states_draw,
  type = "l",
  col  = "darkblue",
  lwd  = 1.2,

  main = "FFBS Single Draw of Latent Inflation Volatility",
  xlab = "Month Index (t)",
  ylab = expression(h[t]),

  # Secondary labels: smaller and less prominent
  cex.main = 0.9,
  font.main = 1,
  col.main = "grey30",

  cex.lab = 0.8,
  col.lab = "grey35",

  cex.axis = 0.75,
  col.axis = "grey40",

  las = 1,
  bty = "l"
)


# Render a snapshot validation table
ffbs_check <- data.frame(
  Month       = 1:10,
  Filtered_h  = kalman_output$filtered_mean[1:10],
  Sampled_h   = latent_states_draw[1:10]
)
print(ffbs_check)

# NOTE: This draw is exact for the mixture-linearized approximating model,
# but only approximate for the true SV-in-Mean model. Before using
# latent_states_draw in 14-17, it must be passed through the
# Metropolis-Hastings correction in 13b_mixture_correction.R.
