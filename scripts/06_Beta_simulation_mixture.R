#==============================================================================
# COMPONENT: scripts/06_plot_mixture.R
# PURPOSE: 3-Panel Comparative Grid for Varying Beta Parameters
# APPLICATION: Structural Break Sensitivity Mapping 
#==============================================================================

library(here)

# Load layout parameters and your weight recalculation function
source(here("scripts", "05_mixture_weights.R"))

# Define a standard high-resolution grid for the measurement noise space
x_grid <- seq(-18, 5, length.out = 1000)

# Define the three beta values to evaluate
beta_values <- c(0.0, 0.4, 0.8)
plot_colors <- c("royalblue4", "forestgreen", "firebrick3")

# Configure a 1-row, 3-column structural layout window with clean margins
par(mfrow = c(1, 3), mar = c(5, 5, 4, 1) + 0.1)

# Loop across the selected macro regimes
for (v in 1:length(beta_values)) {
  current_b <- beta_values[v]
  mix_out   <- recalculate_mixture_weights(current_beta = current_b)
  
  # Initialize the aggregated density accumulator
  total_density <- numeric(length(x_grid))
  
  # Setup the individual panel canvas
  plot(NULL, NULL, 
       xlim = c(-16, 4), 
       ylim = c(0, 0.42),
       main = paste("Regime: Beta =", current_b),
       xlab = "Measurement Noise State", 
       ylab = if(v == 1) "Density Space" else "", # Y-label only on the first frame
       panel.first = grid(col = "gray95", lty = "solid"))
  
  # Draw all 30 inner layers
  for (k in 1:30) {
    k_density <- mix_out$prob[k] * dnorm(x_grid, mean = mix_out$mean[k], sd = sqrt(mix_out$var[k]))
    total_density <- total_density + k_density
    
    # Trace background normal layers as light transparent gray curves
    lines(x_grid, k_density, col = rgb(0.6, 0.6, 0.6, alpha = 0.2), lty = "dashed")
  }
  
  # Overlay the combined structural envelope
  lines(x_grid, total_density, col = plot_colors[v], lwd = 2.5)
  
  # Structural annotations for interpretation
  if (current_b == 0.0) {
    text(-14, 0.35, "Symmetric\nLog-Chisq\nBaseline", col = "royalblue4", font = 2, pos = 4, size = 0.9)
  } else if (current_b == 0.4) {
    text(-14, 0.35, "Perturbed\nSkewness\nActive", col = "forestgreen", font = 2, pos = 4, size = 0.9)
  } else if (current_b == 0.8) {
    text(-14, 0.35, "Severe\nLeft-Tail Shift\n(Crisis Mode)", col = "firebrick4", font = 2, pos = 4, size = 0.9)
  }
}

# Reset layout parameters back to normal default frame behavior
par(mfrow = c(1, 1))
cat("[DIAGNOSTIC COMPLETE] 3-Panel beta simulation envelope compiled successfully.\\n")
