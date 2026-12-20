#==============================================================================
# COMPONENT: scripts/20_create_mcmc_trace_plots.R
# PURPOSE:
# trace plots for the four MCMC chains.
#
# REQUIREMENT:
# The object chain_results must already exist in the R environment.
#==============================================================================

library(ggplot2)
library(here)

cat("\n--- Creating final MCMC trace plots ---\n")


#==============================================================================
# Check that chain_results exists
#==============================================================================

if (!exists("chain_results")) {

  stop(
    paste(
      "The object 'chain_results' is not available.",
      "Run or load the final four-chain MCMC results first."
    )
  )

}

if (length(chain_results) != 4L) {

  stop("Exactly four MCMC chains were expected.")

}


#==============================================================================
# Parameters and mathematical labels
#==============================================================================

parameter_names <- c(
  "beta",
  "mu",
  "phi",
  "sigma2"
)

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

          Parameter =
            unname(parameter_labels[parameter_name]),

          Retained_index =
            seq_along(parameter_draws),

          Iteration =
            current_chain$burn_in +
            seq_along(parameter_draws),

          Value =
            as.numeric(parameter_draws),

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

  levels = c(
    "Chain 1",
    "Chain 2",
    "Chain 3",
    "Chain 4"
  )

)

all_parameter_draws$Parameter <- factor(

  all_parameter_draws$Parameter,

  levels = c(
    "beta",
    "mu",
    "phi",
    "sigma^2"
  )

)


#==============================================================================
# Visually thin the trace plot
#
# This affects only the displayed figure.
# It does not change the stored posterior draws or diagnostics.
#==============================================================================

trace_plot_interval <- 10L

trace_plot_data <-
  all_parameter_draws[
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

    base_family = "Arial",

    base_size = 9

  ) +

  theme(

    # Remove dense minor grid lines

    panel.grid.minor = element_blank(),


    # Retain light major grid lines

    panel.grid.major = element_line(

      colour = "grey88",

      linewidth = 0.30

    ),


    # Add a subtle border around each panel

    panel.border = element_rect(

      colour = "grey55",

      fill = NA,

      linewidth = 0.45

    ),


    # Parameter headings

    strip.background = element_blank(),

    strip.text = element_text(

      family = "Arial",

      face = "bold",

      size = 8.5,

      colour = "grey20"

    ),


    # Horizontal axis title

    axis.title.x = element_text(

      family = "Arial",

      face = "bold",

      size = 8,

      colour = "grey25",

      margin = margin(t = 5)

    ),


    # Vertical axis title

    axis.title.y = element_text(

      family = "Arial",

      face = "bold",

      size = 8,

      colour = "grey25",

      margin = margin(r = 5)

    ),


    # Axis values

    axis.text = element_text(

      family = "Arial",

      face = "plain",

      size = 6.5,

      colour = "grey30"

    ),


    # Legend formatting

    legend.position = "bottom",

    legend.title = element_blank(),

    legend.text = element_text(

      family = "Arial",

      size = 6.5,

      colour = "grey30"

    ),

    legend.key.width = grid::unit(

      0.65,

      "cm"

    ),


    # Figure margins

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

  device = cairo_pdf,

  bg = "white"

)


cat("\nTrace plot saved successfully to:\n")

cat(

  here(

    "output",

    "mcmc_trace_plots_final.pdf"

  ),

  "\n"

)
