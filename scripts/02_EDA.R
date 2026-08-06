#=========================================================
# Monthly Inflation Rate in Ghana (Publication Quality)
#=========================================================

# Load required packages for EDA
library(ggplot2)
library(dplyr)
library(here)

#---------------------------------------------------------
# Load data from script 01
#---------------------------------------------------------
# This automatically runs your data loading script and brings in 'cpi'
source(here("scripts", "01_load_data.R"))

#---------------------------------------------------------
# Crisis period (build-up to DDEP and implementation)
#---------------------------------------------------------
crisis_start <- as.Date("2022-07-01")
crisis_end   <- as.Date("2023-03-31")

#---------------------------------------------------------
# Publication Quality Plot
#---------------------------------------------------------
inflation_plot <- ggplot(cpi, aes(x = Date, y = Inflation)) +
  
  # Shade crisis period
  annotate(
    "rect",
    xmin = crisis_start,
    xmax = crisis_end,
    ymin = -Inf,
    ymax = Inf,
    fill = "firebrick",
    alpha = 0.15
  ) +
  
  # Inflation series
  geom_line(
    colour = "steelblue4",
    linewidth = 0.9
  ) +
  
  # Zero line
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40",
    linewidth = 0.5
  ) +
  
  # Label
  annotate(
    "text",
    x = as.Date("2022-11-15"),
    y = max(cpi$Inflation) * 0.95,
    label = "DDEP Crisis",
    colour = "firebrick4",
    fontface = "bold",
    size = 5
  ) +
  
  # Axes
  scale_x_date(
    date_breaks = "2 years",
    date_labels = "%Y",
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  
  scale_y_continuous(
    breaks = seq(-2, 9, 1)
  ) +
  
  # Labels
  labs(
    title = "Monthly Inflation Rate in Ghana",
    subtitle = "March 2010 – March 2026",
    x = "Year",
    y = "Monthly Inflation Rate (%)",
    caption = "Source: Ghana Statistical Service (Author's computation)"
  ) +
  
  # Theme
  theme_classic(base_size = 14) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 18,
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 13,
      hjust = 0.5
    ),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black"),
    plot.caption = element_text(
      hjust = 1,
      size = 10,
      face = "italic"
    )
  )

# Display the plot in RStudio
print(inflation_plot)
