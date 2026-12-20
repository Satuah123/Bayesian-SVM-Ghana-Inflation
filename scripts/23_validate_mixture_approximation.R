
#==============================================================================
# COMPONENT: scripts/06_validate_mixture_approximation.R
#
# PURPOSE:
# Compare the exact log non-central chi-squared density with the
# thirty-component normal-mixture approximation.
#
# VALIDATION:
# Evaluate the approximation across several beta values, including
# values around the posterior mean from the estimated SV-in-Mean model.
#==============================================================================

library(here)
library(ggplot2)

source(here("scripts", "05_mixture_weights.R"))

#==============================================================================
# 1. NUMERICAL INTEGRATION USING THE TRAPEZOIDAL RULE
#==============================================================================

trapezoidal_integral <- function(x, y) {

  sum(
    diff(x) *
      (head(y, -1) + tail(y, -1)) / 2
  )

}

#==============================================================================
# 2. EXACT DENSITY OF U = log(X)
#
# X ~ non-central chi-squared(df = 1, ncp = beta^2)
#
# Since X = exp(U), the Jacobian is:
#
# dx/du = exp(u)
#
# Therefore:
#
# f_U(u) = f_X(exp(u)) * exp(u)
#==============================================================================

exact_log_chisq_density <- function(u, beta) {

  lambda <- beta^2
  x      <- exp(u)

  log_density <-
    dchisq(
      x   = x,
      df  = 1,
      ncp = lambda,
      log = TRUE
    ) + u

  exp(log_density)

}

#==============================================================================
# 3. THIRTY-COMPONENT APPROXIMATION
#==============================================================================

approximate_mixture_density <- function(
    u,
    beta
) {

  mixture_result <-
    recalculate_mixture_weights(
      current_beta = beta
    )

  mixture_sd <-
    sqrt(mixture_result$var)

  approximate_density <-
    vapply(
      u,
      function(u_value) {

        sum(
          mixture_result$prob *
            dnorm(
              x    = u_value,
              mean = mixture_result$mean,
              sd   = mixture_sd
            )
        )

      },
      numeric(1)
    )

  list(
    density = approximate_density,
    mixture = mixture_result
  )

}

#==============================================================================
# 4. EVALUATION GRID AND BETA SCENARIOS
#==============================================================================

u_grid <- seq(
  from       = -25,
  to         = 6,
  length.out = 12000
)

# Include scenarios around the posterior beta estimate.

beta_values <- c(
  0.0,
  0.4,
  0.8,
  1.0,
  1.2
)

# Storage

plot_blocks   <- list()
metric_blocks <- list()

#==============================================================================
# 5. EVALUATE EXACT AND APPROXIMATE DENSITIES
#==============================================================================

for(index in seq_along(beta_values)) {

  current_beta   <- beta_values[index]
  current_lambda <- current_beta^2

  exact_density <-
    exact_log_chisq_density(
      u    = u_grid,
      beta = current_beta
    )

  approximation <-
    approximate_mixture_density(
      u    = u_grid,
      beta = current_beta
    )

  approximate_density <-
    approximation$density

  mixture_result <-
    approximation$mixture

  #--------------------------------------------------------------------------
  # Approximation errors
  #--------------------------------------------------------------------------

  signed_error <-
    approximate_density - exact_density

  absolute_error <-
    abs(signed_error)

  squared_error <-
    signed_error^2

  #--------------------------------------------------------------------------
  # Error measures
  #--------------------------------------------------------------------------

  maximum_absolute_error <-
    max(absolute_error)

  integrated_absolute_error <-
    trapezoidal_integral(
      u_grid,
      absolute_error
    )

  integrated_squared_error <-
    trapezoidal_integral(
      u_grid,
      squared_error
    )

  #--------------------------------------------------------------------------
  # Kullback-Leibler divergence:
  #
  # D_KL(exact || approximation)
  #
  # Used as an approximation-quality measure.
  #--------------------------------------------------------------------------

  density_floor <- 1e-300

  kl_integrand <-
    numeric(length(u_grid))

  positive_exact <-
    exact_density > 0

  kl_integrand[positive_exact] <-
    exact_density[positive_exact] *
    log(
      exact_density[positive_exact] /
        pmax(
          approximate_density[positive_exact],
          density_floor
        )
    )

  kl_divergence <-
    trapezoidal_integral(
      u_grid,
      kl_integrand
    )

  #--------------------------------------------------------------------------
  # Probability normalization checks
  #--------------------------------------------------------------------------

  exact_integral <-
    trapezoidal_integral(
      u_grid,
      exact_density
    )

  approximate_integral <-
    trapezoidal_integral(
      u_grid,
      approximate_density
    )

  mixture_probability_sum <-
    sum(mixture_result$prob)

  #--------------------------------------------------------------------------
  # Scenario label
  #--------------------------------------------------------------------------

  scenario_label <-
    sprintf(
      "\u03B2=%.1f | \u03BB=%.2f",
      current_beta,
      current_lambda
    )

  #--------------------------------------------------------------------------
  # Density comparison data
  #--------------------------------------------------------------------------

  plot_blocks[[length(plot_blocks) + 1]] <-
    data.frame(
      u        = u_grid,
      Value    = exact_density,
      Series   = "Exact density",
      Panel    = "Density comparison",
      Scenario = scenario_label
    )

  plot_blocks[[length(plot_blocks) + 1]] <-
    data.frame(
      u        = u_grid,
      Value    = approximate_density,
      Series   = "30-component approximation",
      Panel    = "Density comparison",
      Scenario = scenario_label
    )

  #--------------------------------------------------------------------------
  # Approximation error data
  #--------------------------------------------------------------------------

  plot_blocks[[length(plot_blocks) + 1]] <-
    data.frame(
      u        = u_grid,
      Value    = absolute_error,
      Series   = "Absolute error",
      Panel    = "Approximation error",
      Scenario = scenario_label
    )

  #--------------------------------------------------------------------------
  # Error summary
  #--------------------------------------------------------------------------

  metric_blocks[[index]] <-
    data.frame(
      Beta                         = current_beta,
      Lambda                       = current_lambda,
      Maximum_Absolute_Error       = maximum_absolute_error,
      Integrated_Absolute_Error    = integrated_absolute_error,
      Integrated_Squared_Error     = integrated_squared_error,
      KL_Divergence                = kl_divergence,
      Exact_Density_Integral       = exact_integral,
      Approximate_Density_Integral = approximate_integral,
      Mixture_Probability_Sum      = mixture_probability_sum
    )

}

#==============================================================================
# 6. COMBINE RESULTS
#==============================================================================

plot_data <-
  do.call(
    rbind,
    plot_blocks
  )

error_metrics <-
  do.call(
    rbind,
    metric_blocks
  )

plot_data$Panel <-
  factor(
    plot_data$Panel,
    levels = c(
      "Density comparison",
      "Approximation error"
    )
  )

plot_data$Series <-
  factor(
    plot_data$Series,
    levels = c(
      "Exact density",
      "30-component approximation",
      "Absolute error"
    )
  )

#==============================================================================
# 7. COMMON PUBLICATION THEME
#==============================================================================

mixture_theme <-
  theme_bw(
    base_size = 9
  ) +

  theme(

    plot.title = element_text(
      face = "plain",
      size = 10,
      colour = "grey25",
      hjust = 0.5
    ),

    axis.text = element_text(
      size = 7.5,
      colour = "grey40"
    ),

    axis.title = element_text(
      size = 8.5,
      colour = "grey35"
    ),

    strip.text = element_text(
      face = "plain",
      size = 8,
      colour = "grey35"
    ),

    strip.background = element_rect(
      fill = "grey97",
      colour = "grey85",
      linewidth = 0.3
    ),

    legend.position = "bottom",

    legend.text = element_text(
      size = 8,
      colour = "grey40"
    ),

    legend.title = element_text(
      size = 8,
      colour = "grey35"
    ),

    legend.key.width = grid::unit(
      1.2,
      "cm"
    ),

    panel.grid.major = element_line(
      colour = "grey92",
      linewidth = 0.3
    ),

    panel.grid.minor = element_blank(),

    panel.border = element_rect(
      colour = "grey85",
      linewidth = 0.35
    ),

    plot.margin = margin(
      10,
      12,
      10,
      12
    )

  )

#==============================================================================
# 8. CREATE VALIDATION FIGURE
#==============================================================================

approximation_plot <-
  ggplot(
    plot_data,
    aes(
      x        = u,
      y        = Value,
      colour   = Series,
      linetype = Series,
      group    = Series
    )
  ) +

  geom_line(
    linewidth = 0.7
  ) +

  facet_grid(
    Panel ~ Scenario,
    scales = "free_y",
    switch = "y"
  ) +

  coord_cartesian(
    xlim = c(-18, 4)
  ) +

  scale_colour_manual(
    values = c(
      "Exact density"              = "grey25",
      "30-component approximation" = "#2171B5",
      "Absolute error"             = "#CB6D35"
    )
  ) +

  scale_linetype_manual(
    values = c(
      "Exact density"              = "solid",
      "30-component approximation" = "22",
      "Absolute error"             = "solid"
    )
  ) +

  labs(

    x = expression(
      paste("Transformed disturbance, ", u)
    ),

    y = NULL,

    colour = NULL,

    linetype = NULL,

    title = paste(
      "Exact and Thirty-Component Approximate",
      "Log-Chi-Squared Densities"
    )

  ) +

  mixture_theme

print(approximation_plot)

#==============================================================================
# 9. PRINT VALIDATION METRICS
#==============================================================================

cat("\n============================================================\n")
cat("THIRTY-COMPONENT APPROXIMATION ERROR\n")
cat("============================================================\n")

print(
  error_metrics,
  digits = 8,
  row.names = FALSE
)

#==============================================================================
# 10. SAVE OUTPUTS
#==============================================================================

figure_directory <-
  here(
    "output",
    "figures"
  )

table_directory <-
  here(
    "output",
    "tables"
  )

dir.create(
  figure_directory,
  recursive    = TRUE,
  showWarnings = FALSE
)

dir.create(
  table_directory,
  recursive    = TRUE,
  showWarnings = FALSE
)

# Save validation figure

ggsave(
  filename = here(
    "output",
    "figures",
    "mixture_exact_vs_approximation_error.png"
  ),

  plot   = approximation_plot,

  width  = 13,

  height = 7.5,

  units  = "in",

  dpi    = 400,

  bg     = "white"
)

# Save validation metrics

write.csv(
  error_metrics,

  file = here(
    "output",
    "tables",
    "mixture_approximation_error_metrics.csv"
  ),

  row.names = FALSE
)

#==============================================================================
# 11. COMPLETION MESSAGE
#==============================================================================

cat("\n")
cat("============================================================\n")
cat(" MIXTURE APPROXIMATION VALIDATION COMPLETED\n")
cat("============================================================\n")

cat("\nFigure saved to:\n")

cat(
  here(
    "output",
    "figures",
    "mixture_exact_vs_approximation_error.png"
  ),
  "\n"
)

cat("\nError metrics saved to:\n")

cat(
  here(
    "output",
    "tables",
    "mixture_approximation_error_metrics.csv"
  ),
  "\n"
)
