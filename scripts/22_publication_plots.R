
#==============================================================================
# COMPONENT: scripts/22_plots.R
#
# PURPOSE:
# Publication-quality figures for the Bayesian SV-in-Mean thesis.
#
# FIGURE 1:
# Observed inflation + posterior predictive intervals
#
# FIGURE 2:
# Posterior volatility trajectory + 50%, 80%, 95% credible bands
#
# FIGURE 3:
# Standard SV vs SV-in-Mean posterior volatility
#==============================================================================

library(here)
library(ggplot2)

#==============================================================================
# 1. LOAD DATA
#==============================================================================

source(here("scripts", "03_transform_data.R"))

dates <- cpi$Date

#==============================================================================
# 2. LOAD FINAL SV-IN-MEAN RESULTS
#==============================================================================

chain_results <- readRDS(
  here("results", "chain_results.rds")
)

# Combine retained latent-state draws from all chains

h_svim <- do.call(
  rbind,
  lapply(chain_results, function(x) x$h)
)

cat("SV-in-Mean latent draws:", nrow(h_svim), "\n")
cat("Time periods:", ncol(h_svim), "\n")

# Check date alignment

if (length(dates) != ncol(h_svim)) {
  stop("Date and SV-in-Mean latent-state dimensions do not match.")
}

# Convert latent log-volatility to volatility scale
#
# sigma_t = exp(h_t / 2)

vol_svim <- exp(h_svim / 2)

#==============================================================================
# 3. POSTERIOR VOLATILITY QUANTILES
#==============================================================================

vol_summary <- data.frame(

  Date = dates,

  Median = apply(
    vol_svim,
    2,
    median
  ),

  Lower50 = apply(
    vol_svim,
    2,
    quantile,
    probs = 0.25
  ),

  Upper50 = apply(
    vol_svim,
    2,
    quantile,
    probs = 0.75
  ),

  Lower80 = apply(
    vol_svim,
    2,
    quantile,
    probs = 0.10
  ),

  Upper80 = apply(
    vol_svim,
    2,
    quantile,
    probs = 0.90
  ),

  Lower95 = apply(
    vol_svim,
    2,
    quantile,
    probs = 0.025
  ),

  Upper95 = apply(
    vol_svim,
    2,
    quantile,
    probs = 0.975
  )

)

#==============================================================================
# COMMON PUBLICATION THEME
#==============================================================================

publication_theme <- theme_minimal(
  base_size = 9
) +

  theme(

    plot.title = element_text(
      face = "plain",
      size = 10,
      colour = "grey25"
    ),

    plot.subtitle = element_text(
      size = 8,
      colour = "grey40"
    ),

    axis.text = element_text(
      size = 7.5,
      colour = "grey40"
    ),

    axis.title = element_text(
      size = 8.5,
      colour = "grey35"
    ),

    plot.caption = element_text(
      size = 7,
      colour = "grey50",
      hjust = 0
    ),

    panel.grid.major = element_line(
      colour = "grey92",
      linewidth = 0.3
    ),

    panel.grid.minor = element_blank(),

    legend.text = element_text(
      size = 8,
      colour = "grey40"
    ),

    legend.title = element_text(
      size = 8,
      colour = "grey35"
    )

  )

#==============================================================================
# FIGURE 1:
# OBSERVED INFLATION + POSTERIOR PREDICTIVE BAND
#==============================================================================

ppc_time <- readRDS(
  here(
    "results",
    "posterior_predictive",
    "ppc_time_summary.rds"
  )
)

# Ensure correct dates

if (nrow(ppc_time) != length(dates)) {
  stop("PPC summary and date dimensions do not match.")
}

ppc_time$Date <- dates

p1 <- ggplot(
  ppc_time,
  aes(x = Date)
) +

  geom_ribbon(
    aes(
      ymin = Lower_95,
      ymax = Upper_95
    ),
    fill = "#9ECAE1",
    alpha = 0.35
  ) +

  geom_line(
    aes(
      y = Predictive_Median
    ),
    colour = "#2171B5",
    linewidth = 0.8
  ) +

  geom_line(
    aes(
      y = Observed
    ),
    colour = "grey20",
    linewidth = 0.55
  ) +

  labs(

    title =
      "Observed Ghana Inflation and Posterior Predictive Distribution",

    subtitle =
      "Bayesian SV-in-Mean model",

    x = NULL,

    y = "Monthly Inflation (%)",

    caption =
      "Black line: observed inflation. Blue line: posterior predictive median.\nShaded region: 95% posterior predictive interval."

  ) +

  publication_theme +

  theme(
    legend.position = "none"
  )

print(p1)

#==============================================================================
# FIGURE 2:
# LATENT VOLATILITY WITH MULTIPLE CREDIBLE BANDS
#==============================================================================

p2 <- ggplot(
  vol_summary,
  aes(x = Date)
) +

  # 95% credible interval

  geom_ribbon(
    aes(
      ymin = Lower95,
      ymax = Upper95
    ),
    fill = "#DADAEB",
    alpha = 0.45
  ) +

  # 80% credible interval

  geom_ribbon(
    aes(
      ymin = Lower80,
      ymax = Upper80
    ),
    fill = "#9E9AC8",
    alpha = 0.40
  ) +

  # 50% credible interval

  geom_ribbon(
    aes(
      ymin = Lower50,
      ymax = Upper50
    ),
    fill = "#6A51A3",
    alpha = 0.35
  ) +

  # Posterior median

  geom_line(
    aes(
      y = Median
    ),
    colour = "#3F007D",
    linewidth = 0.85
  ) +

  labs(

    title =
      "Posterior Evolution of Inflation Volatility in Ghana",

    subtitle =
      "Bayesian SV-in-Mean posterior uncertainty bands",

    x = NULL,

    y = expression(
      sigma[t] == exp(h[t] / 2)
    ),

    caption =
      "Central line: posterior median volatility. Shaded regions represent 50%, 80%, and 95% credible intervals."

  ) +

  publication_theme +

  theme(

    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 7
    )

  )

print(p2)

#==============================================================================
# 4. LOAD STANDARD SV BENCHMARK
#==============================================================================

standard_results <- readRDS(
  here(
    "results",
    "standard_sv",
    "standard_sv_results.rds"
  )
)

h_standard <- do.call(
  rbind,
  lapply(
    standard_results,
    function(x) x$h
  )
)

if (ncol(h_standard) != length(dates)) {
  stop("Date and standard SV latent-state dimensions do not match.")
}

vol_standard <- exp(
  h_standard / 2
)

standard_median <- apply(
  vol_standard,
  2,
  median
)

standard_lower95 <- apply(
  vol_standard,
  2,
  quantile,
  probs = 0.025
)

standard_upper95 <- apply(
  vol_standard,
  2,
  quantile,
  probs = 0.975
)

#==============================================================================
# 5. COMPARISON DATA
#==============================================================================

comparison_vol <- data.frame(

  Date = dates,

  SVIM_Median =
    vol_summary$Median,

  SVIM_Lower =
    vol_summary$Lower95,

  SVIM_Upper =
    vol_summary$Upper95,

  Standard_Median =
    standard_median,

  Standard_Lower =
    standard_lower95,

  Standard_Upper =
    standard_upper95

)

#==============================================================================
# FIGURE 3:
# STANDARD SV VS SV-IN-MEAN
#==============================================================================

p3 <- ggplot(
  comparison_vol,
  aes(x = Date)
) +

  # Standard SV uncertainty

  geom_ribbon(
    aes(
      ymin = Standard_Lower,
      ymax = Standard_Upper
    ),
    fill = "#9ECAE1",
    alpha = 0.25
  ) +

  # SV-in-Mean uncertainty

  geom_ribbon(
    aes(
      ymin = SVIM_Lower,
      ymax = SVIM_Upper
    ),
    fill = "#FC9272",
    alpha = 0.20
  ) +

  # Standard SV median

  geom_line(
    aes(
      y = Standard_Median,
      colour = "Standard SV"
    ),
    linewidth = 0.75,
    linetype = "dashed"
  ) +

  # SV-in-Mean median

  geom_line(
    aes(
      y = SVIM_Median,
      colour = "SV-in-Mean"
    ),
    linewidth = 0.85
  ) +

  scale_colour_manual(
    values = c(
      "Standard SV" = "#2171B5",
      "SV-in-Mean" = "#CB181D"
    )
  ) +

  labs(

    title =
      "Comparison of Estimated Inflation Volatility",

    subtitle =
      "Standard Bayesian SV versus Bayesian SV-in-Mean",

    x = NULL,

    y = expression(
      sigma[t] == exp(h[t] / 2)
    ),

    colour = "Model",

    caption =
      "Lines show posterior median volatility. Shaded regions represent 95% credible intervals."

  ) +

  publication_theme +

  theme(

    legend.position = "bottom",

    legend.text = element_text(
      size = 7.5,
      colour = "grey40"
    ),

    legend.title = element_text(
      size = 8,
      colour = "grey35"
    )

  )

print(p3)

#==============================================================================
# 6. SAVE FIGURES
#==============================================================================

figure_dir <- here(
  "results",
  "figures"
)

dir.create(
  figure_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Figure 1: PNG

ggsave(
  filename = file.path(
    figure_dir,
    "Figure_PPC_Inflation.png"
  ),

  plot = p1,

  width = 10,

  height = 6,

  dpi = 400
)

# Figure 2: PNG

ggsave(
  filename = file.path(
    figure_dir,
    "Figure_Latent_Volatility_Credible_Bands.png"
  ),

  plot = p2,

  width = 10,

  height = 6,

  dpi = 400
)

# Figure 3: PNG

ggsave(
  filename = file.path(
    figure_dir,
    "Figure_StandardSV_vs_SVIM.png"
  ),

  plot = p3,

  width = 10,

  height = 6,

  dpi = 400
)

# Figure 2: PDF

ggsave(
  filename = file.path(
    figure_dir,
    "Figure_Latent_Volatility_Credible_Bands.pdf"
  ),

  plot = p2,

  width = 10,

  height = 6
)

# Figure 3: PDF

ggsave(
  filename = file.path(
    figure_dir,
    "Figure_StandardSV_vs_SVIM.pdf"
  ),

  plot = p3,

  width = 10,

  height = 6
)

#==============================================================================
# 7. COMPLETION MESSAGE
#==============================================================================

cat("\n")
cat("=====================================================\n")
cat(" PUBLICATION FIGURES COMPLETED\n")
cat("=====================================================\n")

cat(
  "Saved figures to:",
  figure_dir,
  "\n"
)
