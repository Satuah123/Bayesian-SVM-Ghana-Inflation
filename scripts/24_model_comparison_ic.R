#==============================================================================
# COMPONENT: scripts/24_model_comparison_ic.R
#
# PURPOSE:
# WAIC / PSIS-LOO comparison between the SV-in-Mean model and the standard
# Bayesian stochastic volatility (SV) benchmark without a mean-equation link.
#
# IMPORTANT CAVEAT - read before interpreting results:
#
# Both models have a latent volatility state h_t that is integrated out
# during estimation via FFBS / the Kalman filter. What is stored on disk,
# however, is a set of *sampled* posterior draws of h_t (thinned every
# thin_h iterations), not the fully marginal likelihood. The pointwise
# log-likelihood used here therefore conditions on the sampled h_t path:
#
#   SV-in-Mean : y_t | beta, h_t ~ N(beta * exp(h_t/2), exp(h_t))
#   Standard SV: y_t | h_t       ~ N(0, exp(h_t))
#
# This is the standard "conditional" WAIC/LOO used for state-space models
# (treating the latent states as if they were parameters), and it differs
# in interpretation from a fully marginal (observation-level) information
# criterion. It is a reasonable and commonly used comparison, but the
# absolute WAIC/LOO values should not be compared to marginal-likelihood
# based measures, and Pareto-k diagnostics can be optimistic when the
# underlying posterior draws are still autocorrelated (thin_h reduces,
# but does not eliminate, this).
#==============================================================================

library(here)
library(loo)

cat("\n")
cat("=====================================================\n")
cat(" WAIC / LOO MODEL COMPARISON: SV-IN-MEAN VS STANDARD SV\n")
cat("=====================================================\n\n")


#==============================================================================
# 1. LOAD DATA + SAVED CHAIN RESULTS
#==============================================================================

source(here("scripts", "03_transform_data.R"))

y_obs <- as.numeric(y_raw)
T_obs <- length(y_obs)

cat("Observations:", T_obs, "\n")

svm_chains <- readRDS(
  here("results", "chain_results.rds")
)

standard_chains <- readRDS(
  here("results", "standard_sv", "standard_sv_results.rds")
)

if (length(svm_chains) < 2) {
  stop("Need at least two SV-in-Mean chains for a reliable log-likelihood matrix.")
}

if (length(standard_chains) < 2) {
  stop("Need at least two standard-SV chains for a reliable log-likelihood matrix.")
}


#==============================================================================
# 2. ALIGN THINNED h DRAWS WITH PARAMETER DRAWS AND BUILD POINTWISE
#    LOG-LIKELIHOOD MATRICES (draws x observations)
#
# Mirrors the alignment logic in scripts/21_posterior_predictive_checks.R:
# h is stored only every thin_h iterations, so its position in the
# post-burn-in parameter vectors is (h_iteration - burn_in).
#==============================================================================


# ==========================================================
# BUILD POINTWISE CONDITIONAL LOG-LIKELIHOOD MATRICES
# ==========================================================

build_loglik <- function(chain_results, y_obs, has_beta) {

  T_obs <- length(y_obs)

  if (T_obs < 1L || any(!is.finite(y_obs))) {
    stop("y_obs must contain finite observations.")
  }

  loglik_list <- vector("list", length(chain_results))
  chain_id_list <- vector("list", length(chain_results))

  for (k in seq_along(chain_results)) {

    chain_k <- chain_results[[k]]

    # --------------------------------------------------------
    # Extract saved latent states and iteration information
    # --------------------------------------------------------

    h_mat <- chain_k$h
    h_iters <- chain_k$h_iterations
    burn_k <- chain_k$burn_in

    if (is.null(dim(h_mat)) || length(dim(h_mat)) != 2L) {
      stop(paste("Chain", k, "has an invalid latent-state matrix."))
    }

    if (ncol(h_mat) != T_obs) {
      stop(paste("Chain", k,
                 "latent-state columns do not match observations."))
    }

    if (nrow(h_mat) != length(h_iters)) {
      stop(paste("Chain", k,
                 "latent-state rows do not match saved iterations."))
    }

    if (any(!is.finite(h_mat)) ||
        any(!is.finite(h_iters)) ||
        anyDuplicated(h_iters)) {
      stop(paste("Chain", k,
                 "contains invalid latent states or iteration indices."))
    }

    # --------------------------------------------------------
    # Map saved MCMC iterations to parameter-draw positions
    # --------------------------------------------------------

    parameter_position <- h_iters - burn_k

    if (any(parameter_position < 1) ||
        any(parameter_position > length(chain_k$phi)) ||
        any(parameter_position != floor(parameter_position))) {

      stop(paste("Chain", k,
                 "has invalid parameter-to-state alignment."))
    }

    if (length(chain_k$phi) != length(chain_k$mu) ||
        length(chain_k$phi) != length(chain_k$sigma2)) {

      stop(paste("Chain", k,
                 "has inconsistent parameter-draw lengths."))
    }

    # --------------------------------------------------------
    # Extract aligned latent states
    # --------------------------------------------------------

    h_sub <- h_mat

    # --------------------------------------------------------
    # Extract aligned beta draws for SV-in-Mean
    # --------------------------------------------------------

    if (has_beta) {

      if (is.null(chain_k$beta) ||
          length(chain_k$beta) != length(chain_k$phi)) {

        stop(paste("Chain", k,
                   "has missing or inconsistent beta draws."))
      }

      beta_vec <- chain_k$beta[parameter_position]

      if (any(!is.finite(beta_vec))) {
        stop(paste("Chain", k,
                   "contains non-finite beta draws."))
      }

    } else {

      beta_vec <- rep(0, length(parameter_position))

    }

    # --------------------------------------------------------
    # Conditional volatility and mean
    # --------------------------------------------------------

    volatility <- exp(h_sub / 2)

    if (any(!is.finite(volatility)) || any(volatility <= 0)) {
      stop(paste("Chain", k,
                 "produces invalid conditional volatility values."))
    }

    conditional_mean <- beta_vec * volatility

    # --------------------------------------------------------
    # Construct observation matrix
    # --------------------------------------------------------

    y_mat <- matrix(
      y_obs,
      nrow = nrow(h_sub),
      ncol = T_obs,
      byrow = TRUE
    )

    # --------------------------------------------------------
    # Pointwise conditional log-likelihood
    # --------------------------------------------------------

    loglik_matrix <- dnorm(
      y_mat,
      mean = conditional_mean,
      sd = volatility,
      log = TRUE
    )

    if (!identical(dim(loglik_matrix), dim(h_sub)) ||
        any(!is.finite(loglik_matrix))) {

      stop(paste("Chain", k,
                 "produced an invalid log-likelihood matrix."))
    }

    loglik_list[[k]] <- loglik_matrix

    chain_id_list[[k]] <- rep(
      k,
      nrow(loglik_matrix)
    )

  }

  # ----------------------------------------------------------
  # Combine chains
  # ----------------------------------------------------------

  list(
    log_lik = do.call(rbind, loglik_list),
    chain_id = unlist(chain_id_list)
  )

}

svm_ll      <- build_loglik(svm_chains, y_obs, has_beta = TRUE)
standard_ll <- build_loglik(standard_chains, y_obs, has_beta = FALSE)

cat("\nSV-in-Mean aligned draws:", nrow(svm_ll$log_lik), "\n")
cat("Standard SV aligned draws:", nrow(standard_ll$log_lik), "\n")



#==============================================================================
# 3. CONDITIONAL WAIC AND PSIS-LOO FOR EACH MODEL
#
# IMPORTANT INTERPRETATION:
# The pointwise likelihoods condition on sampled latent volatility states.
# Therefore, these criteria are conditional model-comparison diagnostics.
# They should not be interpreted as definitive estimates of marginal
# out-of-sample predictive performance.
#
# Relative efficiency accounts for autocorrelation in posterior draws.
#==============================================================================

#------------------------------------------------------------------------------
# 3.1 Relative efficiency
#------------------------------------------------------------------------------

svm_r_eff <- loo::relative_eff(
  exp(svm_ll$log_lik),
  chain_id = svm_ll$chain_id,
  cores = 1
)

standard_r_eff <- loo::relative_eff(
  exp(standard_ll$log_lik),
  chain_id = standard_ll$chain_id,
  cores = 1
)


#------------------------------------------------------------------------------
# 3.2 WAIC
#------------------------------------------------------------------------------

waic_svm <- loo::waic(
  svm_ll$log_lik
)

waic_standard <- loo::waic(
  standard_ll$log_lik
)


#------------------------------------------------------------------------------
# 3.3 PSIS-LOO
#------------------------------------------------------------------------------

loo_svm <- loo::loo(
  svm_ll$log_lik,
  r_eff = svm_r_eff,
  cores = 1
)

loo_standard <- loo::loo(
  standard_ll$log_lik,
  r_eff = standard_r_eff,
  cores = 1
)


#------------------------------------------------------------------------------
# 3.4 Display model-specific results
#------------------------------------------------------------------------------

cat("\n")
cat("=====================================================\n")
cat("SV-IN-MEAN: CONDITIONAL PSIS-LOO\n")
cat("=====================================================\n")

print(loo_svm)


cat("\n")
cat("=====================================================\n")
cat("STANDARD SV: CONDITIONAL PSIS-LOO\n")
cat("=====================================================\n")

print(loo_standard)


#------------------------------------------------------------------------------
# 3.5 Pareto-k diagnostics
#------------------------------------------------------------------------------

cat("\n")
cat("=====================================================\n")
cat("DETAILED PARETO-K DIAGNOSTICS\n")
cat("=====================================================\n")


cat("\nSV-in-Mean:\n")

print(
  loo::pareto_k_table(loo_svm)
)


cat("\nStandard SV:\n")

print(
  loo::pareto_k_table(loo_standard)
)

#------------------------------------------------------------------------------
# 3.6 Identify observations requiring attention
#------------------------------------------------------------------------------

svm_k <- loo_svm$diagnostics$pareto_k

standard_k <- loo_standard$diagnostics$pareto_k

if (length(svm_k) != length(y_obs) ||
    length(standard_k) != length(y_obs)) {

  stop("Pareto-k diagnostic lengths do not match the observations.")
}

pareto_summary <- data.frame(
  Observation = seq_along(y_obs),
  SVM_Pareto_k = svm_k,
  Standard_SV_Pareto_k = standard_k
)

problematic_observations <- pareto_summary[
  svm_k > 0.7 | standard_k > 0.7,
  ,
  drop = FALSE
]


cat("\nObservations with Pareto-k > 0.7:\n")

print(
  problematic_observations,
  row.names = FALSE
)


#------------------------------------------------------------------------------
# 3.7 Maximum Pareto-k and warning messages
#------------------------------------------------------------------------------

cat("\nMaximum Pareto-k values:\n")

cat(
  "SV-in-Mean:",
  max(svm_k),
  "\n"
)

cat(
  "Standard SV:",
  max(standard_k),
  "\n"
)


if (any(svm_k > 0.7)) {

  warning(
    "SV-in-Mean contains observations with Pareto-k > 0.7. ",
    "PSIS-LOO estimates may be unreliable for these observations."
  )

}

if (any(standard_k > 0.7)) {

  warning(
    "Standard SV contains observations with Pareto-k > 0.7. ",
    "PSIS-LOO estimates may be unreliable for these observations."
  )

}


#------------------------------------------------------------------------------
# 3.8 Interpretation reminder
#------------------------------------------------------------------------------

cat("\n")
cat("=====================================================\n")
cat("INTERPRETATION NOTE\n")
cat("=====================================================\n")

cat(
  "WAIC and PSIS-LOO are calculated using likelihoods conditional\n",
  "on sampled latent volatility states. Interpret these results as\n",
  "conditional model-comparison diagnostics, not definitive\n",
  "out-of-sample forecasting performance.\n",
  sep = ""
)

cat(
  "\nObservations with Pareto-k > 0.7 require diagnostic attention.\n"
)

#==============================================================================
# 4. SUMMARY TABLE (WAIC + LOO SIDE BY SIDE)
#==============================================================================

extract_ic_row <- function(model_name, waic_obj, loo_obj) {

  data.frame(
    Model        = model_name,
    ELPD_WAIC    = waic_obj$estimates["elpd_waic", "Estimate"],
    SE_ELPD_WAIC = waic_obj$estimates["elpd_waic", "SE"],
    p_WAIC       = waic_obj$estimates["p_waic", "Estimate"],
    WAIC         = waic_obj$estimates["waic", "Estimate"],
    ELPD_LOO     = loo_obj$estimates["elpd_loo", "Estimate"],
    SE_ELPD_LOO  = loo_obj$estimates["elpd_loo", "SE"],
    p_LOO        = loo_obj$estimates["p_loo", "Estimate"],
    LOOIC        = loo_obj$estimates["looic", "Estimate"]
  )

}

ic_summary_table <- rbind(
  extract_ic_row("SV-in-Mean", waic_svm, loo_svm),
  extract_ic_row("Standard SV", waic_standard, loo_standard)
)

cat("\n")
cat("=====================================================\n")
cat(" WAIC / LOO SUMMARY (lower is better)\n")
cat("=====================================================\n")
print(ic_summary_table, row.names = FALSE, digits = 3)


#==============================================================================
# 5. loo_compare(): DIFFERENCE IN EXPECTED LOG POINTWISE PREDICTIVE DENSITY
#==============================================================================

loo_compare_raw <- loo::loo_compare(
  list(
    "SV-in-Mean"  = loo_svm,
    "Standard SV" = loo_standard
  )
)

loo_compare_table <- data.frame(

  Model = c("SV-in-Mean", "Standard SV"),

  ELPD_diff = loo_compare_raw[, "elpd_diff"],

  SE_diff = loo_compare_raw[, "se_diff"],

  ELPD_LOO = loo_compare_raw[, "elpd_loo"],

  SE_ELPD_LOO = loo_compare_raw[, "se_elpd_loo"],

  p_LOO = c(
    loo_svm$estimates["p_loo", "Estimate"],
    loo_standard$estimates["p_loo", "Estimate"]
  ),

  LOOIC = c(
    loo_svm$estimates["looic", "Estimate"],
    loo_standard$estimates["looic", "Estimate"]
  )
)

cat("\n")
cat("=====================================================\n")
cat(" LOO_COMPARE: MODEL COMPARISON\n")
cat("=====================================================\n")

print(
  loo_compare_table,
  row.names = FALSE,
  digits = 3
)

#==============================================================================
# 6. PARETO-K DIAGNOSTICS
#
# Large proportions of k > 0.7 indicate PSIS-LOO importance sampling is
# unreliable for those observations -- worth flagging given the
# autocorrelated, thinned posterior draws used here.
#==============================================================================

summarize_pareto_k <- function(model_name, loo_obj) {

  k_vals <- loo_obj$diagnostics$pareto_k

  categories <- cut(
    k_vals,
    breaks = c(-Inf, 0.5, 0.7, 1, Inf),
    labels = c("good (<=0.5)", "ok (0.5-0.7)", "bad (0.7-1)", "very bad (>1)")
  )

  counts <- table(categories)

  data.frame(
    Model    = model_name,
    Category = names(counts),
    Count    = as.integer(counts),
    Pct      = round(100 * as.integer(counts) / length(k_vals), 1)
  )

}

pareto_k_summary <- rbind(
  summarize_pareto_k("SV-in-Mean", loo_svm),
  summarize_pareto_k("Standard SV", loo_standard)
)

cat("\n")
cat("=====================================================\n")
cat(" PARETO-K DIAGNOSTIC SUMMARY\n")
cat("=====================================================\n")
print(pareto_k_summary, row.names = FALSE)


#==============================================================================
# 7. SAVE RESULTS
#==============================================================================

ic_directory <- here("results", "model_comparison")

dir.create(ic_directory, recursive = TRUE, showWarnings = FALSE)

saveRDS(ic_summary_table, file.path(ic_directory, "ic_summary_table.rds"))
saveRDS(loo_compare_table, file.path(ic_directory, "loo_compare_table.rds"))
saveRDS(pareto_k_summary, file.path(ic_directory, "pareto_k_summary.rds"))

write.csv(ic_summary_table, file.path(ic_directory, "ic_summary_table.csv"), row.names = FALSE)
write.csv(loo_compare_table, file.path(ic_directory, "loo_compare_table.csv"), row.names = FALSE)

cat("\n")
cat("=====================================================\n")
cat(" MODEL COMPARISON COMPLETE\n")
cat("=====================================================\n")
cat("Results saved to:", ic_directory, "\n")
