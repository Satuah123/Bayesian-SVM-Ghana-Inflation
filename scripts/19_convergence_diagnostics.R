#==============================================================================
# COMPONENT: scripts/19_convergence_diagnostics.R
# PURPOSE:
# Run multiple long Gibbs chains (18_gibbs_sampler.R) from dispersed
# starting values and assess convergence via:
#   - Gelman-Rubin potential scale reduction factor (R-hat), across chains
#   - Effective sample size (ESS), per chain
#   - Geweke diagnostic (first 10% vs. last 50% of each chain), per chain
#
# Uses the `coda` package for all three diagnostics.
#==============================================================================

library(here)
library(coda)

# Load run_gibbs_sampler() without triggering 18's own demo run
skip_gibbs_demo <- TRUE
source(here("scripts", "18_gibbs_sampler.R"))

cat("\n--- Loading Component 19: Convergence Diagnostics ---\n")

#==============================================================================
# Chain configuration: dispersed starting values + distinct seeds
#==============================================================================

chain_configs <- list(
  list(seed = 1187, init_beta = 0.1,  init_mu = -1.0, init_phi = 0.80, init_sigma = 0.10),
  list(seed = 4521, init_beta = 1.5,  init_mu =  1.0, init_phi = 0.99, init_sigma = 0.40),
  list(seed = 7734, init_beta = 0.5,  init_mu =  0.0, init_phi = 0.90, init_sigma = 0.20),
  list(seed = 9902, init_beta = -0.5, init_mu =  0.5, init_phi = 0.70, init_sigma = 0.60)
)

n_chains <- length(chain_configs)

n_iter  <- 50000
burn_in <- 10000
thin_h  <- 100

#==============================================================================
# Run the chains
#==============================================================================

cat(sprintf(
  "\nRunning %d chains x %d iterations (burn-in %d)...\n",
  n_chains, n_iter, burn_in
))

chain_results <- vector("list", n_chains)

for(k in seq_len(n_chains)){

  cfg <- chain_configs[[k]]

  cat(sprintf(
    "\nChain %d/%d  (seed=%d, init beta=%.2f, mu=%.2f, phi=%.2f, sigma=%.2f)\n",
    k, n_chains, cfg$seed, cfg$init_beta, cfg$init_mu, cfg$init_phi, cfg$init_sigma
  ))

  set.seed(cfg$seed)

  t_start <- Sys.time()

  chain_results[[k]] <- run_gibbs_sampler(
    y_raw         = y_raw,
    y_star        = y_star,
    n_iter        = n_iter,
    burn_in       = burn_in,
    thin_h        = thin_h,
    init_beta     = cfg$init_beta,
    init_mu       = cfg$init_mu,
    init_phi      = cfg$init_phi,
    init_sigma    = cfg$init_sigma,
    verbose_every = 5000
  )

  cat(sprintf(
    "  Done in %.1f sec | beta acc. = %.2f | FFBS-corr. acc. = %.2f\n",
    as.numeric(difftime(Sys.time(), t_start, units = "secs")),
    chain_results[[k]]$beta_acceptance_rate,
    chain_results[[k]]$correction_acceptance_rate
  ))

}

#==============================================================================
# Build coda mcmc.list objects, one per parameter
#==============================================================================

to_mcmc_list <- function(param_name){
  as.mcmc.list(
    lapply(chain_results, function(res) as.mcmc(res[[param_name]]))
  )
}

mcmc_beta   <- to_mcmc_list("beta")
mcmc_mu     <- to_mcmc_list("mu")
mcmc_phi    <- to_mcmc_list("phi")
mcmc_sigma2 <- to_mcmc_list("sigma2")

param_chains <- list(beta = mcmc_beta, mu = mcmc_mu, phi = mcmc_phi, sigma2 = mcmc_sigma2)

#==============================================================================
# Diagnostics: Gelman-Rubin R-hat, ESS, Geweke
#==============================================================================

cat("\n=====================================================\n")
cat("GELMAN-RUBIN R-HAT (across", n_chains, "chains)\n")
cat("=====================================================\n")

rhat_table <- do.call(rbind, lapply(names(param_chains), function(p){
  gd <- gelman.diag(param_chains[[p]], autoburnin = FALSE)
  data.frame(
    Parameter    = p,
    Point_Rhat   = gd$psrf[1, "Point est."],
    Upper_CI_Rhat = gd$psrf[1, "Upper C.I."]
  )
}))

print(rhat_table, row.names = FALSE)

cat("\n=====================================================\n")
cat("EFFECTIVE SAMPLE SIZE (per chain)\n")
cat("=====================================================\n")

ess_table <- do.call(rbind, lapply(names(param_chains), function(p){
  ess_per_chain <- sapply(param_chains[[p]], effectiveSize)
  data.frame(
    Parameter = p,
    Chain     = seq_len(n_chains),
    ESS       = ess_per_chain,
    ESS_pct   = 100 * ess_per_chain / (n_iter - burn_in)
  )
}))

print(ess_table, row.names = FALSE)

cat("\n=====================================================\n")
cat("GEWEKE DIAGNOSTIC (z-score, first 10% vs. last 50%)\n")
cat("=====================================================\n")

geweke_table <- do.call(rbind, lapply(names(param_chains), function(p){
  z_per_chain <- sapply(
    param_chains[[p]],
    function(ch) geweke.diag(
      ch,
      frac1 = 0.10,
      frac2 = 0.50
    )$z
  )
  data.frame(
    Parameter  = p,
    Chain      = seq_len(n_chains),
    Geweke_z   = z_per_chain,
    Flag = ifelse(abs(z_per_chain) > 1.96, "Review", "No flag")
  )
}))

print(geweke_table, row.names = FALSE)

#==============================================================================
# Pooled posterior summary (all chains, post burn-in)
#==============================================================================

cat("\n=====================================================\n")
cat("POOLED POSTERIOR SUMMARY (all chains combined)\n")
cat("=====================================================\n")

pooled <- lapply(c("beta", "mu", "phi", "sigma2"), function(p){
  unlist(lapply(chain_results, function(res) res[[p]]))
})
names(pooled) <- c("beta", "mu", "phi", "sigma2")

pooled_summary <- data.frame(
  Parameter = names(pooled),
  Mean  = sapply(pooled, mean),
  SD    = sapply(pooled, sd),
  Q2.5  = sapply(pooled, quantile, 0.025),
  Q97.5 = sapply(pooled, quantile, 0.975)
)

print(pooled_summary, row.names = FALSE)

#==============================================================================
# Trace plots: overlay all chains per parameter
#==============================================================================

tryCatch({

  old_par <- par(
    mfrow = c(2, 2),
    mar = c(4, 4, 2, 1),
    cex.main = 1.0,
    cex.lab = 0.80,
    cex.axis = 0.70
  )

  chain_colors <- c("black", "red3", "forestgreen", "blue3")

  for(p in c("beta", "mu", "phi", "sigma2")){

    ylim_range <- range(
      sapply(chain_results, function(res) res[[p]])
    )

    plot(
      chain_results[[1]][[p]],
      type = "l",
      col = chain_colors[1],
      lwd = 0.8,
      main = p,
      xlab = "Retained draws",
      ylab = "",
      ylim = ylim_range,
      col.axis = "grey50",
      col.lab = "grey40"
    )

    for(k in 2:n_chains){
      lines(
        chain_results[[k]][[p]],
        col = chain_colors[k],
        lwd = 0.8
      )
    }

    legend(
      "topright",
      legend = paste("Chain", seq_len(n_chains)),
      col = chain_colors,
      lty = 1,
      lwd = 0.8,
      cex = 0.60,
      text.col = "grey50",
      bty = "n"
    )

  }

  par(old_par)

}, error = function(e){

  message(
    "[19] Skipping overlay trace plots (graphics device issue): ",
    conditionMessage(e)
  )

})

estimation_settings <- list(
  n_chains = n_chains,
  n_iter = n_iter,
  burn_in = burn_in,
  thin_h = thin_h,
  chain_configs = chain_configs
)
dir.create(here("results"), showWarnings = FALSE, recursive = TRUE)
saveRDS(
  estimation_settings,
  here("results", "estimation_settings.rds")
)
#==============================================================================
# PERSIST OUTPUT
#==============================================================================

dir.create(here("results"), showWarnings = FALSE, recursive = TRUE)

saveRDS(chain_results,  here("results", "chain_results.rds"))
saveRDS(param_chains,   here("results", "param_chains.rds"))
saveRDS(rhat_table,     here("results", "rhat_table.rds"))
saveRDS(ess_table,      here("results", "ess_table.rds"))
saveRDS(geweke_table,   here("results", "geweke_table.rds"))
saveRDS(pooled,         here("results", "pooled.rds"))
saveRDS(pooled_summary, here("results", "pooled_summary.rds"))

cat("\nSaved chain_results, param_chains, and diagnostic tables to results/\n")

cat("\nConvergence diagnostics complete.\n")
