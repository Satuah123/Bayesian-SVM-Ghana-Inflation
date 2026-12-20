#==============================================================================
# ACCEPTANCE-RATE SUMMARY
#==============================================================================

beta_acceptance <- 100 * sapply(
  chain_results,
  function(current_chain) {
    current_chain$beta_acceptance_rate
  }
)

correction_acceptance <- 100 * sapply(
  chain_results,
  function(current_chain) {
    current_chain$correction_acceptance_rate
  }
)

acceptance_table <- data.frame(

  Chain = paste(
    "Chain",
    seq_along(chain_results)
  ),

  Beta_Acceptance_Percent =
    beta_acceptance,

  FFBS_Correction_Percent =
    correction_acceptance

)

overall_acceptance <- data.frame(

  Chain = "Mean",

  Beta_Acceptance_Percent =
    mean(beta_acceptance),

  FFBS_Correction_Percent =
    mean(correction_acceptance)

)

acceptance_table <- rbind(
  acceptance_table,
  overall_acceptance
)

acceptance_table[
  c(
    "Beta_Acceptance_Percent",
    "FFBS_Correction_Percent"
  )
] <- round(
  acceptance_table[
    c(
      "Beta_Acceptance_Percent",
      "FFBS_Correction_Percent"
    )
  ],
  2
)

print(
  acceptance_table,
  row.names = FALSE
)
