
#==============================================================================
# COMPONENT: scripts/27_autocorrelation_ess.R
# PURPOSE:
# Calculate autocorrelation and effective sample sizes for four MCMC chains.
#==============================================================================

library(posterior)
library(here)

cat("\n--- Calculating autocorrelation and effective sample sizes ---\n")

#==============================================================================
# Load final four-chain MCMC results
#==============================================================================

chain_results <- readRDS(
  here("results", "chain_results.rds")
)

#==============================================================================
# Validate MCMC chains
#==============================================================================

if (!is.list(chain_results) || length(chain_results) != 4L) {
  stop("Exactly four MCMC chains were expected.")
}

parameter_names <- c(
  "beta",
  "mu",
  "phi",
  "sigma2"
)

for (chain_number in seq_along(chain_results)) {

  missing_parameters <- setdiff(
    parameter_names,
    names(chain_results[[chain_number]])
  )

  if (length(missing_parameters) > 0L) {
    stop(
      paste(
        "Missing parameters in chain",
        chain_number,
        ":",
        paste(missing_parameters, collapse = ", ")
      )
    )
  }

  for (parameter_name in parameter_names) {

    parameter_draws <- chain_results[[chain_number]][[parameter_name]]

    if (
      !is.numeric(parameter_draws) ||
      length(parameter_draws) == 0L ||
      any(!is.finite(parameter_draws))
    ) {
      stop(
        paste(
          "Invalid posterior draws for",
          parameter_name,
          "in chain",
          chain_number
        )
      )
    }
  }
}

n_chains <- length(chain_results)

#==============================================================================
# Check retained draw lengths
#==============================================================================

draw_lengths <- sapply(
  chain_results,
  function(chain) length(chain$beta)
)

if (length(unique(draw_lengths)) != 1L) {
  stop("The chains contain different numbers of retained draws.")
}

n_draws <- draw_lengths[1]

for (chain_number in seq_len(n_chains)) {

  parameter_lengths <- sapply(
    parameter_names,
    function(parameter_name) {
      length(chain_results[[chain_number]][[parameter_name]])
    }
  )

  if (any(parameter_lengths != n_draws)) {
    stop(
      paste(
        "Inconsistent parameter draw lengths in chain",
        chain_number
      )
    )
  }
}

cat("\nNumber of chains:", n_chains, "\n")
cat("Retained draws per chain:", n_draws, "\n")
cat("Total retained draws:", n_draws * n_chains, "\n")

#==============================================================================
# Construct posterior draws array
# Dimensions: iterations x chains x parameters
#==============================================================================

draw_array <- array(
  NA_real_,
  dim = c(
    n_draws,
    n_chains,
    length(parameter_names)
  ),
  dimnames = list(
    iteration = seq_len(n_draws),
    chain = paste0("Chain_", seq_len(n_chains)),
    variable = parameter_names
  )
)

for (chain_number in seq_len(n_chains)) {

  for (parameter_name in parameter_names) {

    draw_array[
      ,
      chain_number,
      parameter_name
    ] <- as.numeric(
      chain_results[[chain_number]][[parameter_name]]
    )
  }
}

if (any(!is.finite(draw_array))) {
  stop("The posterior draws array contains non-finite values.")
}

posterior_draws <- posterior::as_draws_array(draw_array)

#==============================================================================
# R-hat and effective sample sizes
#==============================================================================

ess_table <- posterior::summarise_draws(
  posterior_draws,
  "mean",
  "sd",
  "rhat",
  "ess_bulk",
  "ess_tail"
)

total_draws <- n_draws * n_chains

ess_table$bulk_efficiency_percent <-
  100 * ess_table$ess_bulk / total_draws

ess_table$tail_efficiency_percent <-
  100 * ess_table$ess_tail / total_draws

cat("\n=========================================\n")
cat(" EFFECTIVE SAMPLE SIZE RESULTS\n")
cat("=========================================\n\n")

print(
  as.data.frame(ess_table),
  row.names = FALSE
)

#==============================================================================
# Autocorrelation by parameter and chain
#==============================================================================

maximum_lag <- 50L

acf_results <- do.call(
  rbind,
  lapply(parameter_names, function(parameter_name) {

    do.call(
      rbind,
      lapply(seq_len(n_chains), function(chain_number) {

        parameter_draws <-
          chain_results[[chain_number]][[parameter_name]]

        acf_values <- as.numeric(
          stats::acf(
            parameter_draws,
            lag.max = maximum_lag,
            plot = FALSE
          )$acf
        )

        data.frame(
          Parameter = parameter_name,
          Chain = paste("Chain", chain_number),
          Lag = 0:maximum_lag,
          Autocorrelation = acf_values
        )
      })
    )
  })
)

#==============================================================================
# Report selected autocorrelation lags
#==============================================================================

selected_lags <- c(1, 5, 10, 20, 50)

acf_selected <- acf_results[
  acf_results$Lag %in% selected_lags,
]

acf_summary <- aggregate(
  abs(Autocorrelation) ~ Parameter + Lag,
  data = acf_selected,
  FUN = max
)

names(acf_summary)[3] <-
  "Maximum_absolute_autocorrelation"

cat("\n=========================================\n")
cat(" AUTOCORRELATION SUMMARY\n")
cat("=========================================\n\n")

print(
  acf_summary,
  row.names = FALSE
)

#==============================================================================
# End of analysis
#==============================================================================

cat("\n=========================================\n")
cat(" AUTOCORRELATION AND ESS ANALYSIS COMPLETE\n")
cat("=========================================\n")
