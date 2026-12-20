
#==============================================================================
# SCRIPT: 10_simulate_states.R
#
# PURPOSE:
# Validate the stationary AR(1) latent volatility process through repeated
# simulations.
#
# STATE EQUATION:
# h_t = mu + phi(h_{t-1} - mu) + eta_t
# eta_t ~ N(0, sigma2)
#
# INITIAL STATE:
# h_1 ~ N(mu, sigma2 / (1 - phi^2))
#
# This script is a standalone simulation experiment. It does not estimate
# model parameters or modify the main estimation results.
#==============================================================================

#==============================================================================
# 1. SIMULATION SETTINGS
#==============================================================================

set.seed(123)

# Illustrative parameter values
mu <- -0.20
phi <- 0.93
sigma2 <- 0.14

# Simulation dimensions
n_simulations <- 100
T_months <- 194

#==============================================================================
# 2. VALIDATE PARAMETER SETTINGS
#==============================================================================

stopifnot(
  is.finite(mu),
  is.finite(phi),
  is.finite(sigma2),
  abs(phi) < 1,
  sigma2 > 0,
  n_simulations > 0,
  T_months > 1
)

# Theoretical stationary moments
theoretical_mean <- mu

theoretical_variance <- sigma2 / (1 - phi^2)

theoretical_sd <- sqrt(theoretical_variance)

cat("\n")
cat("============================================\n")
cat(" STATIONARY VOLATILITY PROCESS SIMULATION\n")
cat("============================================\n\n")

cat("Number of simulated paths:", n_simulations, "\n")
cat("Observations per path:", T_months, "\n\n")

cat("Theoretical stationary mean:", theoretical_mean, "\n")
cat("Theoretical stationary variance:", theoretical_variance, "\n")
cat("Theoretical stationary SD:", theoretical_sd, "\n\n")

#==============================================================================
# 3. SIMULATE LATENT VOLATILITY PATHS
#==============================================================================

h_simulations <- matrix(
  NA_real_,
  nrow = n_simulations,
  ncol = T_months
)

for (i in seq_len(n_simulations)) {

  # Draw initial state from stationary distribution
  h_simulations[i, 1] <- rnorm(
    1,
    mean = mu,
    sd = theoretical_sd
  )

  # Generate subsequent latent states
  for (t in 2:T_months) {

    h_simulations[i, t] <-
      mu +
      phi * (h_simulations[i, t - 1] - mu) +
      rnorm(1, mean = 0, sd = sqrt(sigma2))

  }
}

#==============================================================================
# 4. VALIDATE SIMULATED PATHS
#==============================================================================

if (any(!is.finite(h_simulations))) {
  stop("Non-finite values detected in simulated latent-state paths.")
}

cat("All simulated latent-state paths contain finite values.\n\n")

#==============================================================================
# 5. EMPIRICAL STATIONARY MOMENTS
#==============================================================================

# Calculate each path's empirical mean and variance
path_means <- rowMeans(h_simulations)

path_variances <- apply(
  h_simulations,
  1,
  var
)

simulation_summary <- data.frame(
  Statistic = c(
    "Mean",
    "Variance",
    "Standard deviation"
  ),

  Theoretical = c(
    theoretical_mean,
    theoretical_variance,
    theoretical_sd
  ),

  Simulation_Average = c(
    mean(path_means),
    mean(path_variances),
    mean(sqrt(path_variances))
  )
)

cat("\nEmpirical versus theoretical stationary moments:\n")
print(simulation_summary, row.names = FALSE, digits = 5)

#==============================================================================
# 6. PERSISTENCE VALIDATION
#==============================================================================

# Estimate lag-one autocorrelation for each simulated path
path_autocorrelations <- apply(
  h_simulations,
  1,
  function(x) {
    cor(x[-1], x[-length(x)])
  }
)

cat("\nPersistence assessment:\n")

cat(
  "Specified phi:",
  phi,
  "\n"
)

cat(
  "Average simulated lag-one autocorrelation:",
  mean(path_autocorrelations),
  "\n"
)

cat(
  "SD of simulated lag-one autocorrelation:",
  sd(path_autocorrelations),
  "\n"
)

#==============================================================================
# 7. FINAL VALIDATION SUMMARY
#==============================================================================

cat("\n============================================\n")
cat(" SIMULATION VALIDATION COMPLETED\n")
cat("============================================\n")

cat(
  "Total simulated paths:",
  nrow(h_simulations),
  "\n"
)

cat(
  "Total simulated latent states:",
  length(h_simulations),
  "\n"
)

cat(
  "All values finite:",
  all(is.finite(h_simulations)),
  "\n"
)

cat("\nNo estimation results or project files were modified.\n")

#==============================================================================
# SCRIPT: 10_simulate_states.R
#
# PURPOSE:
# Validate the stationary AR(1) latent volatility process through repeated
# simulations.
#
# STATE EQUATION:
# h_t = mu + phi(h_{t-1} - mu) + eta_t
# eta_t ~ N(0, sigma2)
#
# INITIAL STATE:
# h_1 ~ N(mu, sigma2 / (1 - phi^2))
#
# This script is a standalone simulation experiment. It does not estimate
# model parameters or modify the main estimation results.
#==============================================================================

#==============================================================================
# 1. SIMULATION SETTINGS
#==============================================================================

set.seed(123)

# Illustrative parameter values
mu <- -0.20
phi <- 0.93
sigma2 <- 0.14

# Simulation dimensions
n_simulations <- 100
T_months <- 194

#==============================================================================
# 2. VALIDATE PARAMETER SETTINGS
#==============================================================================

stopifnot(
  is.finite(mu),
  is.finite(phi),
  is.finite(sigma2),
  abs(phi) < 1,
  sigma2 > 0,
  n_simulations > 0,
  T_months > 1
)

# Theoretical stationary moments
theoretical_mean <- mu

theoretical_variance <- sigma2 / (1 - phi^2)

theoretical_sd <- sqrt(theoretical_variance)

cat("\n")
cat("============================================\n")
cat(" STATIONARY VOLATILITY PROCESS SIMULATION\n")
cat("============================================\n\n")

cat("Number of simulated paths:", n_simulations, "\n")
cat("Observations per path:", T_months, "\n\n")

cat("Theoretical stationary mean:", theoretical_mean, "\n")
cat("Theoretical stationary variance:", theoretical_variance, "\n")
cat("Theoretical stationary SD:", theoretical_sd, "\n\n")

#==============================================================================
# 3. SIMULATE LATENT VOLATILITY PATHS
#==============================================================================

h_simulations <- matrix(
  NA_real_,
  nrow = n_simulations,
  ncol = T_months
)

for (i in seq_len(n_simulations)) {

  # Draw initial state from stationary distribution
  h_simulations[i, 1] <- rnorm(
    1,
    mean = mu,
    sd = theoretical_sd
  )

  # Generate subsequent latent states
  for (t in 2:T_months) {

    h_simulations[i, t] <-
      mu +
      phi * (h_simulations[i, t - 1] - mu) +
      rnorm(1, mean = 0, sd = sqrt(sigma2))

  }
}

#==============================================================================
# 4. VALIDATE SIMULATED PATHS
#==============================================================================

if (any(!is.finite(h_simulations))) {
  stop("Non-finite values detected in simulated latent-state paths.")
}

cat("All simulated latent-state paths contain finite values.\n\n")

#==============================================================================
# 5. EMPIRICAL STATIONARY MOMENTS
#==============================================================================

# Calculate each path's empirical mean and variance
path_means <- rowMeans(h_simulations)

path_variances <- apply(
  h_simulations,
  1,
  var
)

simulation_summary <- data.frame(
  Statistic = c(
    "Mean",
    "Variance",
    "Standard deviation"
  ),

  Theoretical = c(
    theoretical_mean,
    theoretical_variance,
    theoretical_sd
  ),

  Simulation_Average = c(
    mean(path_means),
    mean(path_variances),
    mean(sqrt(path_variances))
  )
)

cat("\nEmpirical versus theoretical stationary moments:\n")
print(simulation_summary, row.names = FALSE, digits = 5)

#==============================================================================
# 6. PERSISTENCE VALIDATION
#==============================================================================

# Estimate lag-one autocorrelation for each simulated path
path_autocorrelations <- apply(
  h_simulations,
  1,
  function(x) {
    cor(x[-1], x[-length(x)])
  }
)

cat("\nPersistence assessment:\n")

cat(
  "Specified phi:",
  phi,
  "\n"
)

cat(
  "Average simulated lag-one autocorrelation:",
  mean(path_autocorrelations),
  "\n"
)

cat(
  "SD of simulated lag-one autocorrelation:",
  sd(path_autocorrelations),
  "\n"
)


#==============================================================================
# 7. VISUALISE SIMULATED LATENT VOLATILITY PATHS
#==============================================================================

matplot(
  t(h_simulations[1:10, ]),
  type = "l",
  lty = 1,
  col = gray.colors(10, start = 0.2, end = 0.8),
  xlab = "Month",
  ylab = expression(h[t]),
  main = "Simulated Latent Volatility Paths"
)

abline(
  h = theoretical_mean,
  lty = 2,
  lwd = 2
)

legend(
  "topright",
  legend = c("Simulated paths", "Theoretical mean"),
  col = c("grey50", "black"),
  lty = c(1, 2),
  bty = "n",
  cex = 0.75
)

#==============================================================================
# 8. VISUALISE EMPIRICAL AND THEORETICAL MOMENTS
#==============================================================================

par(mfrow = c(1, 2))

boxplot(
  path_means,
  main = "Simulated Path Means",
  ylab = "Mean",
  col = "grey85"
)

abline(
  h = theoretical_mean,
  lty = 2,
  lwd = 2
)

boxplot(
  path_variances,
  main = "Simulated Path Variances",
  ylab = "Variance",
  col = "grey85"
)

abline(
  h = theoretical_variance,
  lty = 2,
  lwd = 2
)

par(mfrow = c(1, 1))


#==============================================================================
# 7. VISUALISE SIMULATED LATENT VOLATILITY PATHS
#==============================================================================

matplot(
  t(h_simulations[1:10, ]),
  type = "l",
  lty = 1,
  col = gray.colors(10, start = 0.2, end = 0.8),
  xlab = "Month",
  ylab = expression(h[t]),
  main = "Simulated Latent Volatility Paths"
)

abline(
  h = theoretical_mean,
  lty = 2,
  lwd = 2
)

legend(
  "topright",
  legend = c("Simulated paths", "Theoretical mean"),
  col = c("grey50", "black"),
  lty = c(1, 2),
  bty = "n",
  cex = 0.75
)


#==============================================================================
# 8. VISUALISE EMPIRICAL AND THEORETICAL MOMENTS
#==============================================================================

par(
  mfrow = c(1, 2),
  mar = c(4, 4, 2.5, 1),
  mgp = c(2, 0.6, 0),
  cex.main = 0.8,
  cex.lab = 0.75,
  cex.axis = 0.7
)

# Simulated path means
boxplot(
  path_means,
  main = "Simulated Path Means",
  ylab = "Mean",
  col = "grey85",
  border = "grey40"
)

abline(
  h = theoretical_mean,
  lty = 2,
  lwd = 1
)

# Simulated path variances
boxplot(
  path_variances,
  main = "Simulated Path Variances",
  ylab = "Variance",
  col = "grey85",
  border = "grey40"
)

abline(
  h = theoretical_variance,
  lty = 2,
  lwd = 1
)

# Restore default graphical layout
par(mfrow = c(1, 1))
