
#==============================================================================
# COMPONENT: scripts/25_mcmc_trace_plots.R
# PURPOSE:
# Create trace plots for the four MCMC chains.
#==============================================================================

library(ggplot2)
library(here)

cat("\n--- Creating final MCMC trace plots ---\n")

#==============================================================================
# Load the final four-chain MCMC results
#==============================================================================

chain_results <- readRDS(
  here("results", "chain_results.rds")
)

if (length(chain_results) != 4L) {
  stop("Exactly four MCMC chains were expected.")
}

#==============================================================================
# Parameters and mathematical labels
#==============================================================================

parameter_names <- c("beta", "mu", "phi", "sigma2")

parameter_labels <- c(
  beta   = "beta",
  mu     = "mu",
  phi    = "phi",
  sigma2 = "sigma^2"
)

#==============================================================================
# Combine the four chains into one long data frame
#==============================================================================

all_parameter_draws <- do.call(
  rbind,
  lapply(seq_along(chain_results), function(chain_number) {

    current_chain <- chain_results[[chain_number]]

    do.call(
      rbind,
      lapply(parameter_names, function(parameter_name) {

        parameter_draws <- current_chain[[parameter_name]]

        data.frame(
          Chain = paste("Chain", chain_number),
          Parameter = unname(parameter_labels[parameter_name]),
          Retained_index = seq_along(parameter_draws),
          Iteration = current_chain$burn_in +
            seq_along(parameter_draws),
          Value = as.numeric(parameter_draws),
          stringsAsFactors = FALSE
        )
      })
    )
  })
)

#==============================================================================
# Set plotting order
#==============================================================================

all_parameter_draws$Chain <- factor(
  all_parameter_draws$Chain,
  levels = paste("Chain", 1:4)
)

all_parameter_draws$Parameter <- factor(
  all_parameter_draws$Parameter,
  levels = c("beta", "mu", "phi", "sigma^2")
)

#==============================================================================
# Visually thin the trace plot
#==============================================================================

trace_plot_interval <- 10L

trace_plot_data <- all_parameter_draws[
  all_parameter_draws$Retained_index %%
    trace_plot_interval == 0L,
]

#==============================================================================
# Colour-blind-friendly chain colours
#==============================================================================

chain_colours <- c(
  "Chain 1" = "#000000",
  "Chain 2" = "#0072B2",
  "Chain 3" = "#D55E00",
  "Chain 4" = "#009E73"
)

#==============================================================================
# Final trace plot
#==============================================================================

trace_plot_final <-
  ggplot(
    trace_plot_data,
    aes(
      x = Iteration,
      y = Value,
      colour = Chain,
      group = Chain
    )
  ) +
  geom_line(
    linewidth = 0.18,
    alpha = 0.50
  ) +
  facet_wrap(
    ~ Parameter,
    scales = "free_y",
    ncol = 2,
    labeller = label_parsed
  ) +
  scale_colour_manual(
    values = chain_colours
  ) +
  labs(
    x = "MCMC iteration",
    y = "Parameter value",
    colour = NULL
  ) +
  guides(
    colour = guide_legend(
      nrow = 1,
      override.aes = list(
        linewidth = 0.80,
        alpha = 1
      )
    )
  ) +
  theme_minimal(
    base_family = "sans",
    base_size = 9
  ) +
  theme(
    panel.grid.minor = element_blank(),

    panel.grid.major = element_line(
      colour = "grey88",
      linewidth = 0.30
    ),

    panel.border = element_rect(
      colour = "grey55",
      fill = NA,
      linewidth = 0.45
    ),

    strip.background = element_blank(),

    strip.text = element_text(
      family = "sans",
      face = "bold",
      size = 8.5,
      colour = "grey20"
    ),

    axis.title.x = element_text(
      family = "sans",
      face = "bold",
      size = 8,
      colour = "grey25",
      margin = margin(t = 5)
    ),

    axis.title.y = element_text(
      family = "sans",
      face = "bold",
      size = 8,
      colour = "grey25",
      margin = margin(r = 5)
    ),

    axis.text = element_text(
      family = "sans",
      face = "plain",
      size = 6.5,
      colour = "grey30"
    ),

    legend.position = "bottom",
    legend.title = element_blank(),

    legend.text = element_text(
      family = "sans",
      size = 6.5,
      colour = "grey30"
    ),

    legend.key.width = grid::unit(0.65, "cm"),

    plot.margin = margin(
      t = 6,
      r = 8,
      b = 6,
      l = 8
    )
  )

#==============================================================================
# Display the plot
#==============================================================================

print(trace_plot_final)

#==============================================================================
# Export as a vector PDF
#==============================================================================

dir.create(
  here("output"),
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  filename = here(
    "output",
    "mcmc_trace_plots_final.pdf"
  ),
  plot = trace_plot_final,
  width = 9,
  height = 6,
  units = "in",
  device = grDevices::pdf,
  bg = "white"
)

cat("\nTrace plot saved successfully to:\n")
cat(
  here("output", "mcmc_trace_plots_final.pdf"),
  "\n"
)
