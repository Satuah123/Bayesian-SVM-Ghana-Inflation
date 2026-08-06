
library(here)
library(readr)
library(dplyr)

# Read Ghana CPI data
cpi <- read_csv("data/Ghana_CPI.csv")

# Convert dates
cpi <- cpi %>%
  mutate(Date = as.Date(TIME_PERIOD)) %>%
  arrange(Date)

# Compute monthly inflation
cpi <- cpi %>%
  mutate(
    Inflation = 100 * (log(CPI_Index) - log(lag(CPI_Index)))
  ) %>%
  filter(!is.na(Inflation))

print(head(cpi))
