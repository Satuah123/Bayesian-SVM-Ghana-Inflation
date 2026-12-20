


#==============================================================================
# COMPONENT: scripts/01_load_data.R
#
# PURPOSE:
# Load Ghana CPI data, prepare monthly dates, and compute monthly inflation.
#==============================================================================

# Load required packages
suppressPackageStartupMessages({
  library(here)
  library(readr)
  library(dplyr)
})

#------------------------------------------------------------------------------
# Locate and validate the data file
#------------------------------------------------------------------------------

data_file <- here::here("data", "Ghana_CPI.csv")

if (!file.exists(data_file)) {
  stop(
    "CPI data file not found: ", data_file,
    "\nCheck that Ghana_CPI.csv is located in the project's data folder."
  )
}

#------------------------------------------------------------------------------
# Read Ghana CPI data
#------------------------------------------------------------------------------

cpi <- readr::read_csv(
  data_file,
  show_col_types = FALSE
)

#------------------------------------------------------------------------------
# Validate required columns
#------------------------------------------------------------------------------

required_columns <- c("TIME_PERIOD", "CPI_Index")

missing_columns <- setdiff(required_columns, names(cpi))

if (length(missing_columns) > 0) {
  stop(
    "Missing required column(s): ",
    paste(missing_columns, collapse = ", ")
  )
}

#------------------------------------------------------------------------------
# Prepare dates and order observations
#------------------------------------------------------------------------------

cpi <- cpi %>%
  mutate(Date = as.Date(TIME_PERIOD)) %>%
  arrange(Date)

if (anyNA(cpi$Date)) {
  stop("Some TIME_PERIOD values could not be converted to dates.")
}

#------------------------------------------------------------------------------
# Compute monthly inflation
#------------------------------------------------------------------------------

cpi <- cpi %>%
  mutate(
    Inflation = 100 * (log(CPI_Index) - log(lag(CPI_Index)))
  ) %>%
  filter(!is.na(Inflation))

#------------------------------------------------------------------------------
# Display results
#------------------------------------------------------------------------------

cat("\nDATA LOADED SUCCESSFULLY\n")
cat("Number of observations:", nrow(cpi), "\n")
cat("First observation:", as.character(min(cpi$Date)), "\n")
cat("Last observation:", as.character(max(cpi$Date)), "\n\n")

print(head(cpi))
