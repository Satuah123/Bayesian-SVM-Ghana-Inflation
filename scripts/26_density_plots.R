#==============================================================================
# CREATE POSTERIOR DENSITY PLOTS
#==============================================================================

cat("\n--- Creating final posterior-density plots ---\n")


#------------------------------------------------------------------------------
# Density plot
#------------------------------------------------------------------------------

density_plot_final <-

  ggplot(

    all_parameter_draws,

    aes(

      x = Value,

      colour = Chain,

      linetype = Chain

    )

  ) +

  geom_density(

    linewidth = 0.65,

    alpha = 0.85,

    adjust = 1.10,

    trim = TRUE,

    key_glyph = "path"

  ) +

  facet_wrap(

    ~ Parameter,

    scales = "free",

    ncol = 2,

    labeller = label_parsed

  ) +

  scale_colour_manual(

    values = chain_colours

  ) +

  scale_linetype_manual(

    values = c(

      "Chain 1" = "solid",

      "Chain 2" = "longdash",

      "Chain 3" = "dashed",

      "Chain 4" = "dotdash"

    )

  ) +

  labs(

    x = "Parameter value",

    y = "Posterior density",

    colour = NULL,

    linetype = NULL

  ) +

  guides(

    colour = guide_legend(

      nrow = 1,

      override.aes = list(

        linewidth = 0.90,

        alpha = 1

      )

    ),

    linetype = "none"

  ) +

  theme_minimal(

    base_family = "Arial",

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

      family = "Arial",

      face = "bold",

      size = 8.5,

      colour = "grey20"

    ),

    axis.title.x = element_text(

      family = "Arial",

      face = "bold",

      size = 8,

      colour = "grey25",

      margin = margin(t = 5)

    ),

    axis.title.y = element_text(

      family = "Arial",

      face = "bold",

      size = 8,

      colour = "grey25",

      margin = margin(r = 5)

    ),

    axis.text = element_text(

      family = "Arial",

      size = 6.5,

      colour = "grey30"

    ),

    legend.position = "bottom",

    legend.title = element_blank(),

    legend.text = element_text(

      family = "Arial",

      size = 6.5,

      colour = "grey30"

    ),

    legend.key.width = grid::unit(

      0.75,

      "cm"

    ),

    plot.margin = margin(

      t = 6,

      r = 8,

      b = 6,

      l = 8

    )

  )


#------------------------------------------------------------------------------
# Display the figure
#------------------------------------------------------------------------------

print(density_plot_final)


#------------------------------------------------------------------------------
# Export as a vector PDF
#------------------------------------------------------------------------------

ggsave(

  filename = here(

    "output",

    "mcmc_density_plots_final.pdf"

  ),

  plot = density_plot_final,

  width = 9,

  height = 6,

  units = "in",

  device = cairo_pdf,

  bg = "white"

)


cat("\nDensity plot saved successfully to:\n")

cat(

  here(

    "output",

    "mcmc_density_plots_final.pdf"

  ),

  "\n"

)
