
# ============================================================
# SCRIPT: 19b_construct_alternative_inflation.R
# PURPOSE: Construct alternative ordinary percentage inflation
# ============================================================

library(readr)
library(dplyr)
library(here)

project_dir <- here::here()

# Load the original CPI data
cpi_raw <- read_csv(
  file.path(project_dir, "data", "Ghana_CPI.csv")
)
stopifnot(
  all(is.finite(cpi_raw$CPI_Index)),
  all(cpi_raw$CPI_Index > 0)
)
# Prepare dates and calculate ordinary percentage inflation
alternative_cpi <- cpi_raw %>%
  mutate(Date = as.Date(TIME_PERIOD)) %>%
  arrange(Date) %>%
  mutate(
    Inflation_Ordinary = 100 * (
      (CPI_Index - lag(CPI_Index)) / lag(CPI_Index)
    )
  ) %>%
  filter(!is.na(Inflation_Ordinary)) %>%
  select(Date, Inflation_Ordinary)

# Display basic information
cat("Number of observations:", nrow(alternative_cpi), "\n")
cat("First observation:", as.character(min(alternative_cpi$Date)), "\n")
cat("Last observation:", as.character(max(alternative_cpi$Date)), "\n")

cat("\nSummary of ordinary percentage inflation:\n")
print(summary(alternative_cpi$Inflation_Ordinary))

# Validate the constructed series
stopifnot(
  nrow(alternative_cpi) == 194,
  all(is.finite(alternative_cpi$Inflation_Ordinary))
)

# Save the alternative inflation dataset
output_dir <- file.path(
  project_dir,
  "output",
  "sample_sensitivity"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(
  alternative_cpi,
  file.path(output_dir, "alternative_inflation_data.rds")
)

cat("\nOrdinary percentage inflation series constructed successfully.\n")
