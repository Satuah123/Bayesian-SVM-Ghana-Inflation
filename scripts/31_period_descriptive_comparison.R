
#==============================================================================
# SCRIPT: 31_period_descriptive_comparison.R
# PURPOSE:
# Reproduce the thesis descriptive comparison of inflation and estimated
# volatility across the pre-2022 and post-2021 periods.
#
# The volatility estimates are derived from the original full-sample
# Bayesian SVM posterior draws.
#
# No new model estimation is performed.
#==============================================================================

library(here)

#------------------------------------------------------------------------------
# 1. Load original CPI data
#------------------------------------------------------------------------------

source(here("scripts", "01_load_data.R"))

#------------------------------------------------------------------------------
# 2. Load original full-sample posterior results
#------------------------------------------------------------------------------

main_results <- readRDS(
  here("results", "chain_results.rds")
)

#------------------------------------------------------------------------------
# 3. Validate posterior results
#------------------------------------------------------------------------------

stopifnot(
  length(main_results) == 4
)

stopifnot(
  all(vapply(
    main_results,
    function(chain) {
      is.matrix(chain$h) &&
        ncol(chain$h) == 194
    },
    logical(1)
  ))
)

#------------------------------------------------------------------------------
# 4. Extract saved latent-state draws from all chains
#------------------------------------------------------------------------------

h_draws <- do.call(
  rbind,
  lapply(main_results, function(chain) chain$h)
)

stopifnot(
  all(is.finite(h_draws))
)

#------------------------------------------------------------------------------
# 5. Transform log-volatility into conditional standard deviation
#------------------------------------------------------------------------------

volatility_draws <- exp(h_draws / 2)

# Posterior mean conditional SD for each month
estimated_volatility <- colMeans(volatility_draws)

#------------------------------------------------------------------------------
# 6. Construct monthly results
#------------------------------------------------------------------------------

period_results <- data.frame(
  Date = cpi$Date,
  Inflation = cpi$Inflation,
  Estimated_Volatility = estimated_volatility
)

stopifnot(
  nrow(period_results) == 194,
  all(is.finite(period_results$Estimated_Volatility))
)

#------------------------------------------------------------------------------
# 7. Divide observations into the two periods
#------------------------------------------------------------------------------

pre2022 <- subset(
  period_results,
  Date < as.Date("2022-01-01")
)

post2021 <- subset(
  period_results,
  Date >= as.Date("2022-01-01")
)

stopifnot(
  nrow(pre2022) == 143,
  nrow(post2021) == 51
)

#------------------------------------------------------------------------------
# 8. Calculate descriptive statistics
#------------------------------------------------------------------------------

descriptive_comparison <- data.frame(
  Statistic = c(
    "Number of observations",
    "Mean inflation",
    "Standard deviation of inflation",
    "Mean estimated volatility",
    "SD of estimated volatility"
  ),

  Pre_2022 = c(
    nrow(pre2022),
    mean(pre2022$Inflation),
    sd(pre2022$Inflation),
    mean(pre2022$Estimated_Volatility),
    sd(pre2022$Estimated_Volatility)
  ),

  Post_2021 = c(
    nrow(post2021),
    mean(post2021$Inflation),
    sd(post2021$Inflation),
    mean(post2021$Estimated_Volatility),
    sd(post2021$Estimated_Volatility)
  )
)

#------------------------------------------------------------------------------
# 9. Display results
#------------------------------------------------------------------------------

cat("\nDESCRIPTIVE COMPARISON OF INFLATION AND ESTIMATED VOLATILITY\n\n")

print(
  descriptive_comparison,
  row.names = FALSE,
  digits = 5
)

cat("\nDescriptive comparison completed successfully.\n")
