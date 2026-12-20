
#==============================================================================
# SCRIPT: 18d_run_post2021_slice_sensitivity.R
#
# PURPOSE:
# Four-chain post-2021 Bayesian SV-in-Mean estimation using the
# experimental phi slice sampler.
#
# The original baseline sampler and its results remain unchanged.
#==============================================================================

library(here)

#------------------------------------------------------------------------------
# 1. Project directory
#------------------------------------------------------------------------------

project_dir <- here::here()

#------------------------------------------------------------------------------
# 2. Load baseline sampler and its dependencies
#------------------------------------------------------------------------------

source(
  file.path(
    project_dir,
    "scripts",
    "18_gibbs_sampler.R"
  )
)

#------------------------------------------------------------------------------
# 3. Load experimental phi slice sampler
#------------------------------------------------------------------------------

source(
  file.path(
    project_dir,
    "scripts",
    "16c_sample_phi_slice.R"
  )
)

#------------------------------------------------------------------------------
# 4. Load experimental Gibbs sampler
#------------------------------------------------------------------------------

source(
  file.path(
    project_dir,
    "scripts",
    "18c_gibbs_sampler_slice.R"
  )
)

#------------------------------------------------------------------------------
# 5. Construct the post-2021 estimation sample
#------------------------------------------------------------------------------

post2021_index <- which(
  cpi$Date >= as.Date("2022-01-01")
)

post2021_y_raw <- cpi$Inflation[post2021_index]

post2021_y_star <- svm_data$y_star[post2021_index]

# Validate sample
stopifnot(
  length(post2021_y_raw) == 51,
  length(post2021_y_star) == 51,
  all(is.finite(post2021_y_raw)),
  all(is.finite(post2021_y_star))
)

cat("\n--- POST-2021 SAMPLE ---\n")

cat("Observations:", length(post2021_y_raw), "\n")

cat(
  "First date:",
  as.character(min(cpi$Date[post2021_index])),
  "\n"
)

cat(
  "Last date:",
  as.character(max(cpi$Date[post2021_index])),
  "\n"
)

#------------------------------------------------------------------------------
# 6. Validate required functions
#------------------------------------------------------------------------------

stopifnot(
  exists("run_gibbs_sampler_slice", mode = "function"),
  exists("run_kalman_filter", mode = "function"),
  exists("sample_latent_states", mode = "function"),
  exists("correct_ffbs_draw", mode = "function"),
  exists("sample_beta", mode = "function"),
  exists("sample_mu", mode = "function"),
  exists("sample_phi_slice", mode = "function"),
  exists("sample_sigma", mode = "function")
)

#------------------------------------------------------------------------------
# 7. Estimation settings
#------------------------------------------------------------------------------

n_chains <- 4L

n_iter <- 50000L

burn_in <- 10000L

thin_h <- 100L

seeds <- c(
  7364L,
  17364L,
  27364L,
  37364L
)

initial_values <- data.frame(
  beta  = c(0.50, 1.50, 0.00, 1.00),
  mu    = c(0.00, -1.00, 1.00, 0.50),
  phi   = c(0.95, 0.80, 0.98, 0.60),
  sigma = c(0.20, 0.35, 0.10, 0.50)
)

#------------------------------------------------------------------------------
# 8. Output directory
#------------------------------------------------------------------------------

output_dir <- file.path(
  project_dir,
  "output",
  "sample_sensitivity",
  "post2021_slice"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

#------------------------------------------------------------------------------
# 9. Run four chains
#------------------------------------------------------------------------------

post2021_slice_chains <- vector(
  "list",
  n_chains
)

for (chain in seq_len(n_chains)) {

  cat("\n---------------------------------------------\n")

  cat(
    "POST-2021 CHAIN",
    chain,
    "OF",
    n_chains,
    "\n"
  )

  cat("---------------------------------------------\n")

  post2021_slice_chains[[chain]] <- run_gibbs_sampler_slice(

    y_raw = post2021_y_raw,

    y_star = post2021_y_star,

    n_iter = n_iter,

    burn_in = burn_in,

    thin_h = thin_h,

    init_beta = initial_values$beta[chain],

    init_mu = initial_values$mu[chain],

    init_phi = initial_values$phi[chain],

    init_sigma = initial_values$sigma[chain],

    beta_proposal_sd = 0.15,

    verbose_every = 5000L,

    seed = seeds[chain],

    mu_prior_mean = 0,

    mu_prior_var = 10,

    phi_prior_mean = 0.95,

    phi_prior_var = 0.05,

    sigma_shape_prior = 2.5,

    sigma_scale_prior = 0.025
  )

  cat("\nChain", chain, "completed.\n")
}

#------------------------------------------------------------------------------
# 10. Validate estimation output
#------------------------------------------------------------------------------

chain_checks <- lapply(
  post2021_slice_chains,
  function(x) {

    c(
      beta_finite = all(is.finite(x$beta)),

      mu_finite = all(is.finite(x$mu)),

      phi_finite = all(is.finite(x$phi)),

      sigma2_finite = all(is.finite(x$sigma2)),

      phi_within_bounds = all(
        x$phi > -1 & x$phi < 1
      )
    )
  }
)

chain_checks <- do.call(
  rbind,
  chain_checks
)

rownames(chain_checks) <- paste(
  "Chain",
  seq_len(n_chains)
)

cat("\n--- CHAIN VALIDATION ---\n")

print(chain_checks)

stopifnot(all(chain_checks))

#------------------------------------------------------------------------------
# 11. Save results
#------------------------------------------------------------------------------

saveRDS(
  post2021_slice_chains,
  file.path(
    output_dir,
    "post2021_slice_chains.rds"
  )
)

cat(
  "\nPost-2021 slice-sampler estimation completed.\n"
)

cat(
  "Results saved in:",
  output_dir,
  "\n"
)
