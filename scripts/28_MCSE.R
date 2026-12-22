#==============================================================================
# MONTE CARLO STANDARD ERRORS
#==============================================================================

library(posterior)
library(here)
#------------------------------------------------------------------------------
# Load final MCMC results
#------------------------------------------------------------------------------

chain_results <- readRDS(
  here("results", "chain_results.rds")
)
parameters <- c(
  "beta",
  "mu",
  "phi",
  "sigma2"
)

mcse_results <- do.call(

  rbind,

  lapply(parameters, function(parameter_name) {

    # Iterations in rows and chains in columns
    parameter_matrix <- do.call(

      cbind,

      lapply(
        chain_results,
        function(current_chain) {
          current_chain[[parameter_name]]
        }
      )

    )

    pooled_draws <- as.vector(parameter_matrix)

    posterior_mean <- mean(pooled_draws)
    posterior_sd   <- sd(pooled_draws)

    mcse_mean_value <- posterior::mcse_mean(
      parameter_matrix
    )

    mcse_sd_value <- posterior::mcse_sd(
      parameter_matrix
    )

    bulk_ess_value <- posterior::ess_bulk(
      parameter_matrix
    )

    tail_ess_value <- posterior::ess_tail(
      parameter_matrix
    )

    rhat_value <- posterior::rhat(
      parameter_matrix
    )

    data.frame(

      Parameter = parameter_name,

      Mean = posterior_mean,

      SD = posterior_sd,

      MCSE_Mean = mcse_mean_value,

      MCSE_SD = mcse_sd_value,

      MCSE_Percent_SD =
        100 * mcse_mean_value / posterior_sd,

      Bulk_ESS = bulk_ess_value,

      Tail_ESS = tail_ess_value,

      Rhat = rhat_value

    )

  })

)


#------------------------------------------------------------------------------
# Round only for presentation
#------------------------------------------------------------------------------

mcse_table <- mcse_results

numeric_columns <- setdiff(
  names(mcse_table),
  "Parameter"
)

mcse_table[numeric_columns] <- lapply(

  mcse_table[numeric_columns],

  function(x) round(x, 6)

)

print(
  mcse_table,
  row.names = FALSE
)


#------------------------------------------------------------------------------
# Save the results
#------------------------------------------------------------------------------
dir.create(
  here("output"),
  recursive = TRUE,
  showWarnings = FALSE
)
write.csv(

  mcse_results,

  here(
    "output",
    "monte_carlo_standard_errors.csv"
  ),

  row.names = FALSE

)
