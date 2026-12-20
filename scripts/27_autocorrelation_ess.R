#==============================================================================
# COMPONENT: scripts/27_autocorrelation_ess.R
# PURPOSE:
# Calculate autocorrelation and effective sample sizes for four MCMC chains
#==============================================================================

library(posterior)

if (!exists("chain_results")) {
  stop("The object 'chain_results' is not available.")
}

parameter_names <- c(
  "beta",
  "mu",
  "phi",
  "sigma2"
)

n_chains <- length(chain_results)

draw_lengths <- sapply(
  chain_results,
  function(chain) length(chain$beta)
)

if (length(unique(draw_lengths)) != 1L) {
  stop("The chains contain different numbers of retained draws.")
}

n_draws <- draw_lengths[1]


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
    ] <-
      chain_results[[chain_number]][[parameter_name]]

  }

}

posterior_draws <-
  posterior::as_draws_array(draw_array)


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
