#==============================================================================
# COMPONENT: scripts/21_posterior_predictive_checks.R
#
# PURPOSE:
# Posterior Predictive Checks (PPC) for the Bayesian SV-in-Mean model
#
# Model:
#
#   y_t = beta * exp(h_t/2) + exp(h_t/2) * epsilon_t
#   epsilon_t ~ N(0,1)
#
# Generates replicated inflation series from the fitted posterior and
# compares them with the observed Ghana inflation series.
#
# IMPORTANT:
# This is an IN-SAMPLE posterior predictive diagnostic.
# It is NOT an out-of-sample forecasting exercise.
#==============================================================================

library(here)

cat("\n")
cat("=====================================================\n")
cat(" POSTERIOR PREDICTIVE CHECKS: SV-IN-MEAN MODEL\n")
cat("=====================================================\n\n")


#==============================================================================
# 1. LOAD DATA
#==============================================================================

source(here("scripts", "03_transform_data.R"))

# y_raw should be the x100-scaled inflation series used in the final
# 50,000-iteration estimation.

y_observed <- as.numeric(y_raw)

T_months <- length(y_observed)

cat("Observations:", T_months, "\n")
cat("Observed inflation summary:\n")
print(summary(y_observed))


#==============================================================================
# 2. LOAD 50,000-ITERATION MCMC RESULTS
#==============================================================================

# IMPORTANT:
# This assumes your latest 50k run is saved in results/chain_results.rds.
#
# If you saved it under another folder, change this path only.

chain_results_ppc <- readRDS(
  here("results", "chain_results.rds")
)

if(length(chain_results_ppc) != 4){
  stop("Expected four MCMC chains.")
}


#==============================================================================
# 3. CHECK REQUIRED POSTERIOR OBJECTS
#==============================================================================

required_names <- c(
  "beta",
  "mu",
  "phi",
  "sigma2",
  "h",
  "h_iterations",
  "burn_in"
)

for(k in seq_along(chain_results_ppc)){

  missing_objects <-
    setdiff(
      required_names,
      names(chain_results_ppc[[k]])
    )

  if(length(missing_objects) > 0){

    stop(
      paste(
        "Chain", k,
        "is missing:",
        paste(missing_objects, collapse = ", ")
      )
    )

  }

}


#==============================================================================
# 4. ALIGN THINNED h DRAWS WITH PARAMETER DRAWS
#
# Parameter arrays contain every POST-BURN-IN iteration.
#
# h is stored only every thin_h iterations.
#
# If h was stored at original Gibbs iteration j, its position in the
# post-burn-in beta vector is:
#
#        j - burn_in
#
#==============================================================================

aligned_draws <- list()

draw_counter <- 1L


for(k in seq_along(chain_results_ppc)){

  chain_k <- chain_results_ppc[[k]]

  h_mat <- chain_k$h

  h_iters <- chain_k$h_iterations

  burn_k <- chain_k$burn_in


  if(ncol(h_mat) != T_months){

    stop(
      paste(
        "Chain", k,
        "latent-state length does not match y_raw."
      )
    )

  }


  # Check parameter draw lengths

  if(length(chain_k$beta) != length(chain_k$mu) ||
     length(chain_k$beta) != length(chain_k$phi) ||
     length(chain_k$beta) != length(chain_k$sigma2)){

    stop("Parameter draws have inconsistent lengths in chain ", k)

  }


  if(nrow(h_mat) != length(h_iters)){

    stop("Latent-state draws and iteration indices do not match in chain ", k)

  }


  if(anyDuplicated(h_iters)){

    stop("Duplicate latent-state iteration indices in chain ", k)

  }


  if(any(!is.finite(h_iters))){

    stop("Non-finite latent-state iteration indices in chain ", k)

  }


  # Align original Gibbs iterations with post-burn-in parameter positions

  parameter_position <- h_iters - burn_k

  valid <- (
    parameter_position >= 1 &
      parameter_position <= length(chain_k$beta)
  )

  parameter_position <- parameter_position[valid]

  h_mat <- h_mat[valid, , drop = FALSE]

  valid_iterations <- h_iters[valid]


  for(j in seq_len(nrow(h_mat))){

    pos <- parameter_position[j]

    aligned_draws[[draw_counter]] <- list(

      chain = k,

      iteration = valid_iterations[j],

      beta = chain_k$beta[pos],

      mu = chain_k$mu[pos],

      phi = chain_k$phi[pos],

      sigma2 = chain_k$sigma2[pos],

      h = h_mat[j, ]

    )

    draw_counter <- draw_counter + 1L

  }

}


n_available <- length(aligned_draws)

cat("\nAligned posterior draws available:", n_available, "\n")


if(n_available < 50){

  stop("Too few aligned posterior h/parameter draws for PPC.")

}
#==============================================================================
# 5. SELECT POSTERIOR DRAWS FOR PPC
#==============================================================================

set.seed(7364)

# 500 replicated datasets is more than adequate for the first diagnostic.
# If fewer are available, use all available draws.

n_ppc <- min(500, n_available)

selected_draws <-
  sample(
    seq_len(n_available),
    size = n_ppc,
    replace = FALSE
  )


# Storage:
#
# rows    = posterior predictive replications
# columns = months

y_rep <-
  matrix(
    NA_real_,
    nrow = n_ppc,
    ncol = T_months
  )


# Store the implied conditional posterior mean too

conditional_mean_rep <-
  matrix(
    NA_real_,
    nrow = n_ppc,
    ncol = T_months
  )


#==============================================================================
# 6. GENERATE POSTERIOR PREDICTIVE DATA
#==============================================================================

# Count selected posterior draws from each chain

selected_chain_counts <- table(
  factor(
    vapply(
      selected_draws,
      function(i) aligned_draws[[i]]$chain,
      integer(1)
    ),
    levels = seq_along(chain_results_ppc)
  )
)

cat("\nSelected posterior draws by chain:\n")
print(selected_chain_counts)


# Generate replicated datasets

for(m in seq_len(n_ppc)){

  # Retrieve the selected aligned posterior draw

  d <- aligned_draws[[selected_draws[m]]]

  beta_m <- d$beta

  h_m <- d$h


  # Check latent-state dimension

  if(length(h_m) != T_months){

    stop(
      "Latent-state dimension mismatch for predictive draw ",
      m
    )

  }


  # Time-varying volatility scale

  volatility_m <- exp(h_m / 2)


  # Conditional mean

  conditional_mean_rep[m, ] <-
    beta_m * volatility_m


  # Fresh observation shocks

  epsilon_rep <- rnorm(
    T_months,
    mean = 0,
    sd = 1
  )


  # Posterior predictive inflation

  y_rep[m, ] <-
    beta_m * volatility_m +
    volatility_m * epsilon_rep

}


cat(
  "\nPosterior predictive datasets generated:",
  nrow(y_rep),
  "\n"
)

#==============================================================================
# 7. OBSERVED VS REPLICATED SUMMARY STATISTICS
#==============================================================================

stat_function <- function(x){

  c(

    Mean =
      mean(x),

    SD =
      sd(x),

    Min =
      min(x),

    Q05 =
      quantile(x, 0.05, names = FALSE),

    Median =
      median(x),

    Q95 =
      quantile(x, 0.95, names = FALSE),

    Max =
      max(x),

    AbsMax =
      max(abs(x))

  )

}


observed_stats <-
  stat_function(
    y_observed
  )


replicated_stats <-
  t(
    apply(
      y_rep,
      1,
      stat_function
    )
  )


# Posterior predictive intervals for statistics

ppc_stat_summary <-
  data.frame(

    Statistic =
      names(observed_stats),

    Observed =
      as.numeric(observed_stats),

    PPC_Mean =
      apply(
        replicated_stats,
        2,
        mean
      ),

    PPC_Q2.5 =
      apply(
        replicated_stats,
        2,
        quantile,
        probs = 0.025
      ),

    PPC_Q50 =
      apply(
        replicated_stats,
        2,
        median
      ),

    PPC_Q97.5 =
      apply(
        replicated_stats,
        2,
        quantile,
        probs = 0.975
      )

  )


cat("\n")
cat("=====================================================\n")
cat(" OBSERVED VS POSTERIOR PREDICTIVE STATISTICS\n")
cat("=====================================================\n")

print(
  ppc_stat_summary,
  row.names = FALSE,
  digits = 4
)


#==============================================================================
# 8. BAYESIAN POSTERIOR PREDICTIVE p-VALUES
#
# Rough diagnostic:
#
# proportion of replicated statistics >= observed statistic
#
# Values close to 0 or 1 can indicate poor reproduction of that feature.
# Values around the middle are generally reassuring.
#==============================================================================

ppc_p_values <-
  sapply(
    seq_along(observed_stats),
    function(j){

      mean(
        replicated_stats[, j] >=
          observed_stats[j]
      )

    }
  )


ppc_pvalue_table <-
  data.frame(

    Statistic =
      names(observed_stats),

    Observed =
      as.numeric(observed_stats),

    PPC_p_value =
      as.numeric(ppc_p_values)

  )


cat("\n")
cat("=====================================================\n")
cat(" POSTERIOR PREDICTIVE p-VALUES\n")
cat("=====================================================\n")

print(
  ppc_pvalue_table,
  row.names = FALSE,
  digits = 4
)


#==============================================================================
# 9. TIME-BY-TIME PREDICTIVE INTERVALS
#==============================================================================

predictive_mean <-
  colMeans(y_rep)


predictive_lower <-
  apply(
    y_rep,
    2,
    quantile,
    probs = 0.025
  )


predictive_median <-
  apply(
    y_rep,
    2,
    median
  )


predictive_upper <-
  apply(
    y_rep,
    2,
    quantile,
    probs = 0.975
  )


mean_conditional_mean <-
  colMeans(
    conditional_mean_rep
  )


ppc_time_summary <-
  data.frame(

    Month =
      seq_len(T_months),

    Observed =
      y_observed,

    Predictive_Mean =
      predictive_mean,

    Predictive_Median =
      predictive_median,

    Lower_95 =
      predictive_lower,

    Upper_95 =
      predictive_upper,

    Conditional_Mean =
      mean_conditional_mean

  )


# Add date if available

if(exists("cpi") && "Date" %in% names(cpi)){

  if(length(cpi$Date) == T_months){

    ppc_time_summary$Date <-
      cpi$Date

  }

}


#==============================================================================
# 10. COVERAGE RATE
#
# Percentage of observed points lying inside their 95% posterior
# predictive intervals.
#==============================================================================

inside_interval <-
  y_observed >= predictive_lower &
  y_observed <= predictive_upper


coverage_95 <-
  mean(inside_interval)


cat("\n95% posterior predictive coverage:",
    round(100 * coverage_95, 2),
    "%\n")


#==============================================================================
# 11. OBSERVED AUTOCORRELATION
#==============================================================================

acf1_observed <-
  cor(
    y_observed[-1],
    y_observed[-T_months]
  )


acf1_rep <-
  apply(
    y_rep,
    1,
    function(x){

      cor(
        x[-1],
        x[-length(x)]
      )

    }
  )


acf_comparison <-
  data.frame(

    Statistic =
      "Lag-1 autocorrelation",

    Observed =
      acf1_observed,

    PPC_Mean =
      mean(acf1_rep),

    PPC_Q2.5 =
      quantile(
        acf1_rep,
        0.025
      ),

    PPC_Q50 =
      median(
        acf1_rep
      ),

    PPC_Q97.5 =
      quantile(
        acf1_rep,
        0.975
      ),

    PPC_p_value =
      mean(
        acf1_rep >=
          acf1_observed
      )

  )


cat("\n")
cat("=====================================================\n")
cat(" AUTOCORRELATION CHECK\n")
cat("=====================================================\n")

print(
  acf_comparison,
  row.names = FALSE,
  digits = 4
)


#==============================================================================
# 12. VISUAL CHECK 1:
# OBSERVED SERIES + POSTERIOR PREDICTIVE INTERVAL
#==============================================================================

tryCatch({

  par(mfrow = c(1, 1))

  x_axis <- seq_len(T_months)

  plot(
    x_axis,
    y_observed,
    type = "l",
    lwd = 1,
    cex.axis = 0.8,
    cex.lab = 0.85,
    cex.main = 0.9,
    xlab = "Month",
    ylab = "Inflation",
    main = "Posterior Predictive Check: Observed Inflation"
  )

  lines(
    x_axis,
    predictive_median,
    lty = 2,
    lwd = 1
  )

  lines(
    x_axis,
    predictive_lower,
    lty = 3,
    lwd = 0.8
  )

  lines(
    x_axis,
    predictive_upper,
    lty = 3,
    lwd = 0.8
  )

  legend(
    "topright",
    legend = c(
      "Observed",
      "Predictive median",
      "95% predictive limits"
    ),
    lty = c(1, 2, 3),
    lwd = c(1, 1, 0.8),
    cex = 0.7,
    bty = "n"
  )

  ppc_plot_timeseries <- recordPlot()

}, error = function(e){

  message(
    "Time-series PPC plot skipped: ",
    conditionMessage(e)
  )

})
#==============================================================================
# 13. VISUAL CHECK 2:
# DISTRIBUTION OF OBSERVED vs REPLICATED DATA
#==============================================================================
tryCatch({

  par(mfrow = c(1, 1))

  hist(
    y_observed,
    probability = TRUE,
    breaks = 20,
    cex.axis = 0.8,
    cex.lab = 0.85,
    cex.main = 0.9,
    xlab = "Inflation",
    main = "Observed vs Posterior Predictive Distribution"
  )

  # Overlay density of ALL replicated observations

  lines(
    density(
      as.numeric(y_rep)
    ),
    lwd = 1
  )

  legend(
    "topright",
    legend = c(
      "Observed histogram",
      "Posterior predictive density"
    ),
    lty = c(NA, 1),
    pch = c(15, NA),
    lwd = c(NA, 1),
    cex = 0.7,
    bty = "n"
  )

  ppc_plot_distribution <- recordPlot()

}, error = function(e){

  message(
    "Distribution PPC plot skipped: ",
    conditionMessage(e)
  )

})

#==============================================================================
# 14. VISUAL CHECK 3:
# MAXIMUM INFLATION / EXTREME SHOCK CHECK
#==============================================================================

tryCatch({

  par(mfrow = c(1, 1))

  hist(
    replicated_stats[, "Max"],
    breaks = 25,
    cex.axis = 0.8,
    cex.lab = 0.8,
    cex.main = 0.8,
    main = "Posterior Predictive Check: Maximum Inflation",
    xlab = "Maximum replicated inflation"
  )

  abline(
    v = max(y_observed),
    lwd = 1,
    lty = 2
  )

  ppc_plot_extreme <- recordPlot()

}, error = function(e){

  message(
    "Extreme-value PPC plot skipped: ",
    conditionMessage(e)
  )

})
#==============================================================================
# 15. SAVE PPC OUTPUT
#==============================================================================

ppc_directory <-
  here(
    "results",
    "posterior_predictive"
  )


dir.create(
  ppc_directory,
  recursive = TRUE,
  showWarnings = FALSE
)


saveRDS(
  y_rep,
  file.path(
    ppc_directory,
    "y_rep.rds"
  )
)


saveRDS(
  ppc_stat_summary,
  file.path(
    ppc_directory,
    "ppc_stat_summary.rds"
  )
)


saveRDS(
  ppc_pvalue_table,
  file.path(
    ppc_directory,
    "ppc_pvalue_table.rds"
  )
)


saveRDS(
  ppc_time_summary,
  file.path(
    ppc_directory,
    "ppc_time_summary.rds"
  )
)


saveRDS(
  acf_comparison,
  file.path(
    ppc_directory,
    "acf_comparison.rds"
  )
)


write.csv(
  ppc_stat_summary,
  file.path(
    ppc_directory,
    "ppc_stat_summary.csv"
  ),
  row.names = FALSE
)


write.csv(
  ppc_time_summary,
  file.path(
    ppc_directory,
    "ppc_time_summary.csv"
  ),
  row.names = FALSE
)


cat("\n")
cat("=====================================================\n")
cat(" POSTERIOR PREDICTIVE CHECK COMPLETE\n")
cat("=====================================================\n")

cat(
  "Results saved to:",
  ppc_directory,
  "\n"
)
