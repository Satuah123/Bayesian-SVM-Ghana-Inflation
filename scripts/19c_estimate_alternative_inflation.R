
# ============================================================
# SCRIPT: 19c_estimate_alternative_inflation.R
# PURPOSE: Bayesian SV-in-Mean estimation using
#          ordinary month-on-month percentage inflation.
# ============================================================

library(here)

source(here("scripts", "18_gibbs_sampler.R"))

# ------------------------------------------------------------
# 1. LOAD ALTERNATIVE INFLATION DATA
# ------------------------------------------------------------

alternative_cpi <- readRDS(
  here(
    "output",
    "sample_sensitivity",
    "alternative_inflation_data.rds"
  )
)

alternative_y_raw <- alternative_cpi$Inflation_Ordinary

alternative_y_star <- log(
  alternative_y_raw^2 + 1e-6
)

stopifnot(
  length(alternative_y_raw) == 194,
  length(alternative_y_star) == 194,
  all(is.finite(alternative_y_raw)),
  all(is.finite(alternative_y_star))
)

cat("Ordinary inflation data validated.\n")
cat("Observations:", length(alternative_y_raw), "\n")
cat("First date:", as.character(min(alternative_cpi$Date)), "\n")
cat("Last date:", as.character(max(alternative_cpi$Date)), "\n")

# ------------------------------------------------------------
# 2. MCMC SETTINGS
# ------------------------------------------------------------

n_iter <- 50000
burn_in <- 10000
thin_h <- 100

chain_seeds <- c(
  7364L, 17364L, 27364L, 37364L
)

initial_values <- data.frame(
  beta = c(0.50, 1.50, 0.00, 1.00),
  mu = c(0.00, -1.00, 1.00, 0.50),
  phi = c(0.95, 0.80, 0.98, 0.60),
  sigma = c(0.20, 0.35, 0.10, 0.50)
)

# ------------------------------------------------------------
# 3. ESTIMATE FOUR CHAINS
# ------------------------------------------------------------

alternative_chains <- vector("list", 4)

for (chain in 1:4) {

  cat(
    "\nRunning ordinary inflation chain",
    chain, "of 4\n"
  )

  set.seed(chain_seeds[chain])

  alternative_chains[[chain]] <- run_gibbs_sampler(

    y_raw = alternative_y_raw,
    y_star = alternative_y_star,

    n_iter = n_iter,
    burn_in = burn_in,
    thin_h = thin_h,

    init_beta = initial_values$beta[chain],
    init_mu = initial_values$mu[chain],
    init_phi = initial_values$phi[chain],
    init_sigma = initial_values$sigma[chain],

    beta_proposal_sd = 0.15,
    verbose_every = 500
  )

  cat("Chain", chain, "completed successfully.\n")
}

# ------------------------------------------------------------
# 4. VALIDATE ESTIMATION RESULTS
# ------------------------------------------------------------

stopifnot(
  length(alternative_chains) == 4,
  all(vapply(
    alternative_chains,
    function(chain) {
      all(vapply(
        chain[c("beta", "mu", "phi", "sigma2")],
        function(x) all(is.finite(x)),
        logical(1)
      ))
    },
    logical(1)
  ))
)

cat("\nAll four ordinary inflation chains completed.\n")

cat(
  "Retained parameter draws per chain:",
  length(alternative_chains[[1]]$beta), "\n"
)

cat(
  "Total retained parameter draws:",
  sum(vapply(alternative_chains, function(x) length(x$beta), integer(1))),
  "\n"
)

cat(
  "Latent volatility draws per chain:",
  nrow(alternative_chains[[1]]$h), "\n"
)

# ------------------------------------------------------------
# 5. SAVE ESTIMATION RESULTS
# ------------------------------------------------------------

output_dir <- here(
  "output",
  "sample_sensitivity",
  "alternative_inflation"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  alternative_chains,
  file.path(output_dir, "alternative_inflation_chains.rds")
)

cat("\nAlternative inflation estimation completed successfully.\n")


#------------------------------------------------------------------------------
# 4. VALIDATE ESTIMATION RESULTS
#------------------------------------------------------------------------------

parameters <- c("beta", "mu", "phi", "sigma2")

# Check all four chains
stopifnot(length(alternative_chains) == 4)

for (chain_id in seq_along(alternative_chains)) {

  chain <- alternative_chains[[chain_id]]

  stopifnot(
    all(vapply(
      chain[parameters],
      function(x) all(is.finite(x)),
      logical(1)
    )),
    all(is.finite(chain$h))
  )
}

cat("\nAll four ordinary inflation chains completed.\n")

cat(
  "Retained parameter draws per chain:",
  length(alternative_chains[[1]]$beta), "\n"
)

cat(
  "Total retained parameter draws:",
  sum(vapply(
    alternative_chains,
    function(x) length(x$beta),
    integer(1)
  )), "\n"
)

cat(
  "Latent volatility draws per chain:",
  nrow(alternative_chains[[1]]$h), "\n"
)


#------------------------------------------------------------------------------
# 5. POSTERIOR PARAMETER SUMMARY
#------------------------------------------------------------------------------

posterior_summary <- do.call(
  rbind,
  lapply(parameters, function(parameter) {

    draws <- unlist(
      lapply(alternative_chains, function(chain) {
        chain[[parameter]]
      }),
      use.names = FALSE
    )

    data.frame(
      Parameter = parameter,
      Mean = mean(draws),
      SD = sd(draws),
      Median = median(draws),
      Lower_95 = unname(quantile(draws, 0.025)),
      Upper_95 = unname(quantile(draws, 0.975))
    )
  })
)

cat("\nPOSTERIOR PARAMETER SUMMARY\n")

print(
  posterior_summary,
  row.names = FALSE,
  digits = 5
)


#------------------------------------------------------------------------------
# 6. CONVERGENCE DIAGNOSTICS
#------------------------------------------------------------------------------

library(coda)

diagnostic_results <- do.call(
  rbind,
  lapply(parameters, function(parameter) {

    chains <- do.call(
      coda::mcmc.list,
      lapply(alternative_chains, function(chain) {
        coda::mcmc(chain[[parameter]])
      })
    )

    convergence <- coda::gelman.diag(
      chains,
      autoburnin = FALSE,
      multivariate = FALSE
    )

    data.frame(
      Parameter = parameter,
      Rhat = convergence$psrf[1, "Point est."],
      ESS = as.numeric(coda::effectiveSize(chains))
    )
  })
)

cat("\nCONVERGENCE DIAGNOSTICS\n")

print(
  diagnostic_results,
  row.names = FALSE,
  digits = 5
)


#------------------------------------------------------------------------------
# 7. TRACE PLOTS
#------------------------------------------------------------------------------

par(
  mfrow = c(2, 2),
  mar = c(3.5, 3.5, 2.5, 1.0),
  mgp = c(2, 0.6, 0)
)

chain_colours <- c(
  "grey35",
  "grey50",
  "grey65",
  "grey80"
)

for (parameter in parameters) {

  chains <- do.call(
    coda::mcmc.list,
    lapply(alternative_chains, function(chain) {
      coda::mcmc(chain[[parameter]])
    })
  )

  plot(
    chains,
    main = paste("Trace:", parameter),
    xlab = "Iteration",
    ylab = parameter,
    col = chain_colours,
    cex.main = 0.8,
    cex.lab = 0.75,
    cex.axis = 0.70
  )
}

par(mfrow = c(1, 1))


#------------------------------------------------------------------------------
# 8. SAVE VALIDATION RESULTS
#------------------------------------------------------------------------------

saveRDS(
  posterior_summary,
  file.path(output_dir, "alternative_inflation_posterior_summary.rds")
)

saveRDS(
  diagnostic_results,
  file.path(output_dir, "alternative_inflation_diagnostics.rds")
)

cat("\nEstimation validation completed successfully.\n")
