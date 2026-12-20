#//==============================================================================
# COMPONENT: scripts/18_gibbs_sampler.R
# PURPOSE:
# Outer Gibbs sampler for the Bayesian SV-in-Mean (SVM). Ties together the mixture-linearised FFBS
# draw of h (08 -> 12 -> 13), the Metropolis-Hastings correction for the
# mixture's approximation error (13b), and the exact-likelihood parameter
# updates for beta, mu, phi, sigma (14-17) into a single iterated chain.
#
# One Gibbs sweep, given the current (beta, mu, phi, sigma, h):
#
#   1. Draw mixture indicators s | h, beta        (inside run_kalman_filter, 08)
#   2. Kalman filter forward pass under s          (12)
#   3. FFBS backward sample of a candidate path h* (13)
#   4. MH correction of h* against the true model  (13b)
#   5. beta   | h  (Metropolis-Hastings)            (14)
#   6. mu     | h, phi, sigma2  (conjugate)         (15)
#   7. phi    | h, mu, sigma2   (conjugate, truncated to (-1,1)) (16)
#   8. sigma2 | h, mu, phi      (conjugate)         (17)
#
# Note on the correction step: the mixture indicators, s are drawn from
# calculate_mixture_probabilities(y_star, h, mixture_result) using the
# CURRENT (pre-sweep) h, inside run_kalman_filter(). FFBS then proposes h*
# under that same s. The correction in 13b therefore compares the true vs.
# mixture-implied density of h_old and h* using the SAME mixture parameters
# (kalman_output$mixture_mean / mixture_variance), exactly as in the KSC/
# Omori/Hiraki augmentation scheme.
#==============================================================================

library(here)

#------------------------------------------------------------------------------
# Load all pipeline components. Random-number generation is reset inside each
# production chain, so any demonstration code in an upstream component cannot
# alter the retained posterior draws.
#------------------------------------------------------------------------------
#safe_source(
#  here(
#   "scripts",
#   "16b_sample_phi_sigma_joint.R"
#S)

safe_source <- function(path){
  tryCatch(
    source(path),
    error = function(e){
      if(grepl("figure margins too large|plot.new", conditionMessage(e))){
        message("[18] Ignoring cosmetic plotting error while loading ",
                basename(path), ": ", conditionMessage(e))
      } else {
        stop(e)
      }
    }
  )
}

safe_source(here("scripts", "03_transform_data.R"))
safe_source(here("scripts", "05_mixture_weights.R"))
safe_source(here("scripts", "07_sample_mixture_indicators.R"))
safe_source(here("scripts", "12_kalman_filter.R"))
safe_source(here("scripts", "13_FFBS.R"))
safe_source(here("scripts", "13b_mixture_correction.R"))
safe_source(here("scripts", "14_sample_beta.R"))
safe_source(here("scripts", "15_sample_mu.R"))
safe_source(here("scripts", "16_sample_phi.R"))
safe_source(here("scripts", "17_sample_sigma.R"))

cat("\n--- Loading Component 18: Outer Gibbs Sampler ---\n")

#==============================================================================
# Function: run_gibbs_sampler
#==============================================================================

run_gibbs_sampler <- function(
    y_raw,
    y_star,
    n_iter            = 50000,
    burn_in           = 1000,
    thin_h            = 10,
    init_beta         = 0.5,
    init_mu           = 0,
    init_phi          = 0.95,
    init_sigma        = 0.20,
    beta_proposal_sd  = 0.15,
    verbose_every     = 500,
    seed              = NULL,

    # Prior hyperparameters
    mu_prior_mean     = 0,
    mu_prior_var      = 10,
    phi_prior_mean    = 0.95,
    phi_prior_var     = 0.05,
    sigma_shape_prior = 2.5,
    sigma_scale_prior = 0.025
){

  n_iter        <- as.integer(n_iter)
  burn_in       <- as.integer(burn_in)
  thin_h        <- as.integer(thin_h)
  verbose_every <- as.integer(verbose_every)

  if(is.na(n_iter) || n_iter < 2L){
    stop("n_iter must be an integer greater than one")
  }

  if(is.na(burn_in) || burn_in < 0L || burn_in >= n_iter){
    stop("burn_in must be smaller than n_iter")
  }

  if(is.na(thin_h) || thin_h < 1L){
    stop("thin_h must be a positive integer")
  }

  if(length(y_raw) != length(y_star) || length(y_star) < 2L){
    stop("y_raw and y_star must have the same length and contain at least two observations")
  }

  if(any(!is.finite(y_raw)) || any(!is.finite(y_star))){
    stop("y_raw and y_star must contain only finite values")
  }

  if(!is.finite(init_phi) || abs(init_phi) >= 1){
    stop("init_phi must lie strictly between -1 and 1")
  }

  if(!is.finite(init_sigma) || init_sigma <= 0){
    stop("init_sigma must be positive")
  }

  if(!is.finite(beta_proposal_sd) || beta_proposal_sd <= 0){
    stop("beta_proposal_sd must be positive")
  }

  if(!is.null(seed)){
    if(length(seed) != 1L || is.na(seed)){
      stop("seed must be NULL or one non-missing integer")
    }
    set.seed(as.integer(seed))
  }

  T_months <- length(y_star)

  #----------------------------------------------------------------------
  # Initial values
  #----------------------------------------------------------------------

  current_beta   <- init_beta
  current_mu     <- init_mu
  current_phi    <- init_phi
  current_sigma  <- init_sigma
  current_sigma2 <- init_sigma^2

  # Initial latent path: flat at the unconditional mean (no information yet)
  h_current <- rep(current_mu, T_months)

  #----------------------------------------------------------------------
  # Storage
  #----------------------------------------------------------------------

  beta_chain   <- numeric(n_iter)
  mu_chain     <- numeric(n_iter)
  phi_chain    <- numeric(n_iter)
  sigma2_chain <- numeric(n_iter)

  beta_accept       <- logical(n_iter)
  correction_accept <- logical(n_iter)

  # Store latent paths only after burn-in. Parameter draws are retained at
  # every post-burn-in iteration; thin_h applies only to the high-dimensional
  # latent path.
  h_keep_idx <- seq.int(burn_in + 1L, n_iter, by = thin_h)
  h_chain    <- matrix(NA_real_, nrow = length(h_keep_idx), ncol = T_months)
  h_row      <- 1

  #----------------------------------------------------------------------
  # Gibbs loop
  #----------------------------------------------------------------------

  for(iter in 1:n_iter){

    #-- 1-2. Mixture indicators + Kalman filter, given h_current, beta ----

    initial_variance <- current_sigma2 / (1 - current_phi^2)

    kalman_output <- run_kalman_filter(
      y_star           = y_star,
      h_current        = h_current,
      current_beta     = current_beta,
      current_mu       = current_mu,
      current_phi      = current_phi,
      current_sigma    = current_sigma,
      initial_mean     = current_mu,
      initial_variance = initial_variance
    )

    #-- 3. FFBS: propose a new latent path ---------------------------------

    h_proposed <- sample_latent_states(
      kf_output   = kalman_output,
      current_phi = current_phi
    )

    #-- 4. MH correction for the mixture approximation error ---------------

    correction <- correct_ffbs_draw(
      y_raw            = y_raw,
      y_star           = y_star,
      current_beta     = current_beta,
      h_old            = h_current,
      mixture_mean_old = kalman_output$mixture_mean,
      mixture_var_old  = kalman_output$mixture_variance,
      h_new            = h_proposed,
      mixture_mean_new = kalman_output$mixture_mean,
      mixture_var_new  = kalman_output$mixture_variance
    )

    h_current                <- correction$h
    correction_accept[iter]  <- correction$accepted

    #-- 5. beta | h  (Metropolis-Hastings) ----------------------------------

    beta_draw <- sample_beta(
      current_beta = current_beta,
      y_raw        = y_raw,
      h            = h_current,
      proposal_sd  = beta_proposal_sd
    )

    current_beta      <- beta_draw$beta
    beta_accept[iter] <- beta_draw$accepted

    #-- 6. mu | h, phi, sigma2 -----------------------------------------------

    current_mu <- sample_mu(
      h              = h_current,
      phi            = current_phi,
      sigma2         = current_sigma2,
      mu_prior_mean  = mu_prior_mean,
      mu_prior_var   = mu_prior_var
    )

    #-- 7. phi | h, mu, sigma2 -----------------------------------------------

    current_phi <- sample_phi(
      h               = h_current,
      mu              = current_mu,
      sigma2          = current_sigma2,
      phi_prior_mean  = phi_prior_mean,
      phi_prior_var   = phi_prior_var
    )

    #-- 8. sigma2 | h, mu, phi -----------------------------------------------

    sigma_draw <- sample_sigma(
      h            = h_current,
      mu           = current_mu,
      phi          = current_phi,
      shape_prior  = sigma_shape_prior,
      scale_prior  = sigma_scale_prior
    )

    current_sigma2 <- sigma_draw$sigma2
    current_sigma  <- sigma_draw$sigma

    #-- Store ----------------------------------------------------------------

    beta_chain[iter]   <- current_beta
    mu_chain[iter]     <- current_mu
    phi_chain[iter]    <- current_phi
    sigma2_chain[iter] <- current_sigma2

    if(h_row <= length(h_keep_idx) && iter == h_keep_idx[h_row]){
      h_chain[h_row, ] <- h_current
      h_row <- h_row + 1
    }

    if(verbose_every > 0 && iter %% verbose_every == 0){
      window <- max(1, iter - verbose_every + 1):iter
      cat(sprintf(
        "Iter %5d | beta = %6.3f | mu = %6.3f | phi = %6.3f | sigma = %6.3f | beta acc. = %.2f | FFBS-corr. acc. = %.2f\n",
        iter, current_beta, current_mu, current_phi, current_sigma,
        mean(beta_accept[window]), mean(correction_accept[window])
      ))
    }

  }

  #----------------------------------------------------------------------
  # Post-processing: drop burn-in
  #----------------------------------------------------------------------

  keep          <- (burn_in + 1):n_iter
  list(
    beta   = beta_chain[keep],
    mu     = mu_chain[keep],
    phi    = phi_chain[keep],
    sigma2 = sigma2_chain[keep],

    h            = h_chain,
    h_iterations = h_keep_idx,

    beta_acceptance_rate       = mean(beta_accept[keep]),
    correction_acceptance_rate = mean(correction_accept[keep]),

    n_iter  = n_iter,
    burn_in = burn_in,
    thin_h  = thin_h,
    seed    = if(is.null(seed)) NA_integer_ else as.integer(seed)
  )

}

cat("Component 18 loaded successfully.\n")

#==============================================================================
# Reproducible four-chain production runner
#
# IMPORTANT: the fixed seeds and starting values below define the canonical
# production run. Once the repository is released, do not change them without
# treating the change as a new analysis version.
#==============================================================================

summarize_posterior_draws <- function(posterior_draws){

  parameters <- c("beta", "mu", "phi", "sigma2")
  missing_parameters <- setdiff(parameters, names(posterior_draws))

  if(length(missing_parameters) > 0L){
    stop("Missing posterior draws for: ", paste(missing_parameters, collapse = ", "))
  }

  do.call(
    rbind,
    lapply(parameters, function(parameter){

      x <- posterior_draws[[parameter]]

      data.frame(
        Parameter = parameter,
        Mean       = mean(x),
        SD         = sd(x),
        Median     = median(x),
        Q2.5       = unname(quantile(x, 0.025)),
        Q97.5      = unname(quantile(x, 0.975)),
        row.names  = NULL
      )
    })
  )
}

run_reproducible_svm <- function(
    y_raw,
    y_star,
    n_iter           = 15000L,
    burn_in          = 5000L,
    thin_h           = 10L,
    beta_proposal_sd = 0.15,
    chain_seeds      = c(7364L, 17364L, 27364L, 37364L),
    chain_initial_values = data.frame(
      beta  = c(0.50, 1.50, 0.00, 1.00),
      mu    = c(0.00, -1.00, 1.00, 0.50),
      phi   = c(0.95, 0.80, 0.98, 0.60),
      sigma = c(0.20, 0.35, 0.10, 0.50)
    ),
    verbose_every = 500L,
    # Prior hyperparameters
    mu_prior_mean     = 0,
    mu_prior_var      = 10,
    phi_prior_mean    = 0.95,
    phi_prior_var     = 0.05,
    sigma_shape_prior = 2.5,
    sigma_scale_prior = 0.025,
    output_dir     = here("output", "production"),
    save_outputs   = TRUE
){

  n_chains <- length(chain_seeds)

  if(n_chains < 2L){
    stop("At least two chains are required for multi-chain convergence assessment")
  }

  if(any(is.na(chain_seeds)) || any(!is.finite(chain_seeds))){
    stop("chain_seeds must contain finite, non-missing integers")
  }

  chain_seeds <- as.integer(chain_seeds)

  if(anyDuplicated(chain_seeds)){
    stop("Every MCMC chain must have a distinct seed")
  }

  required_initials <- c("beta", "mu", "phi", "sigma")
  if(!all(required_initials %in% names(chain_initial_values))){
    stop("chain_initial_values must contain beta, mu, phi and sigma columns")
  }

  if(nrow(chain_initial_values) != n_chains){
    stop("chain_initial_values must have one row for each chain seed")
  }

  if(any(!is.finite(as.matrix(chain_initial_values[, required_initials])))){
    stop("All chain initial values must be finite")
  }

  if(any(abs(chain_initial_values$phi) >= 1) || any(chain_initial_values$sigma <= 0)){
    stop("Every initial phi must lie in (-1, 1) and every initial sigma must be positive")
  }

  # L'Ecuyer-CMRG is explicitly selected before the fixed chain seeds are set.
  # Chains run sequentially so their results do not depend on task scheduling.
  RNGkind("L'Ecuyer-CMRG")

  chain_results <- vector("list", n_chains)
  names(chain_results) <- paste0("chain", seq_len(n_chains))

  for(chain_id in seq_len(n_chains)){

    cat(sprintf(
      "\n=====================================================\nRUNNING CHAIN %d OF %d | SEED = %d\n=====================================================\n",
      chain_id, n_chains, chain_seeds[chain_id]
    ))

    init <- chain_initial_values[chain_id, , drop = FALSE]

    chain_results[[chain_id]] <- run_gibbs_sampler(
      y_raw            = y_raw,
      y_star           = y_star,
      n_iter           = n_iter,
      burn_in          = burn_in,
      thin_h           = thin_h,
      init_beta        = init$beta,
      init_mu          = init$mu,
      init_phi         = init$phi,
      init_sigma       = init$sigma,
      beta_proposal_sd = beta_proposal_sd,
      verbose_every    = verbose_every,
      seed             = chain_seeds[chain_id],

      mu_prior_mean     = mu_prior_mean,
      mu_prior_var      = mu_prior_var,
      phi_prior_mean    = phi_prior_mean,
      phi_prior_var     = phi_prior_var,
      sigma_shape_prior = sigma_shape_prior,
      sigma_scale_prior = sigma_scale_prior
    )
  }

  parameters <- c("beta", "mu", "phi", "sigma2")

  posterior_draws <- setNames(
    lapply(parameters, function(parameter){
      unlist(
        lapply(chain_results, function(chain) chain[[parameter]]),
        use.names = FALSE
      )
    }),
    parameters
  )

  retained_per_chain <- vapply(
    chain_results,
    function(chain) length(chain$beta),
    integer(1)
  )

  if(length(unique(retained_per_chain)) != 1L){
    stop("Chains retained different numbers of parameter draws")
  }

  posterior_summary <- summarize_posterior_draws(posterior_draws)

  acceptance_summary <- data.frame(
    Chain = seq_len(n_chains),
    Seed  = as.integer(chain_seeds),
    Beta_acceptance = vapply(
      chain_results,
      function(chain) chain$beta_acceptance_rate,
      numeric(1)
    ),
    FFBS_correction_acceptance = vapply(
      chain_results,
      function(chain) chain$correction_acceptance_rate,
      numeric(1)
    )
  )

  h_all <- do.call(
    rbind,
    lapply(chain_results, function(chain) chain$h)
  )

  latent_summary <- data.frame(
    Time   = seq_len(ncol(h_all)),
    Mean   = colMeans(h_all),
    Median = apply(h_all, 2L, median),
    Q2.5   = apply(h_all, 2L, quantile, probs = 0.025),
    Q97.5  = apply(h_all, 2L, quantile, probs = 0.975)
  )

  run_config <- list(
    rng_kind            = RNGkind(),
    n_chains            = n_chains,
    n_iter              = as.integer(n_iter),
    burn_in             = as.integer(burn_in),
    retained_per_chain  = retained_per_chain,
    total_retained      = sum(retained_per_chain),
    thin_h              = as.integer(thin_h),
    beta_proposal_sd    = beta_proposal_sd,
    chain_seeds         = as.integer(chain_seeds),
    chain_initial_values = chain_initial_values,

    priors = list(
      mu = list(
        mean = mu_prior_mean,
        variance = mu_prior_var
      ),
      phi = list(
        mean = phi_prior_mean,
        variance = phi_prior_var,
        restriction = "(-1, 1)"
      ),
      sigma2 = list(
        shape = sigma_shape_prior,
        scale = sigma_scale_prior
      )
    )
  )

  final_fit <- list(
    chain_results      = chain_results,
    posterior_draws    = posterior_draws,
    posterior_summary  = posterior_summary,
    acceptance_summary = acceptance_summary,
    latent_summary     = latent_summary,
    run_config         = run_config,
    session_info       = sessionInfo()
  )

  cat("\n=====================================================\n")
  cat("POOLED FOUR-CHAIN POSTERIOR SUMMARY\n")
  cat("=====================================================\n")
  cat("Retained draws per chain :", retained_per_chain[1L], "\n")
  cat("Total pooled draws       :", sum(retained_per_chain), "\n\n")
  print(transform(
    posterior_summary,
    Mean   = round(Mean, 4),
    SD     = round(SD, 4),
    Median = round(Median, 4),
    Q2.5   = round(Q2.5, 4),
    Q97.5  = round(Q97.5, 4)
  ), row.names = FALSE)

  if(isTRUE(save_outputs)){

    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

    for(chain_id in seq_len(n_chains)){
      saveRDS(
        chain_results[[chain_id]],
        file.path(output_dir, sprintf("chain_%02d.rds", chain_id))
      )
    }

    saveRDS(final_fit, file.path(output_dir, "final_fit.rds"))
    saveRDS(posterior_summary, file.path(output_dir, "posterior_summary.rds"))

    write.csv(
      posterior_summary,
      file.path(output_dir, "posterior_summary.csv"),
      row.names = FALSE
    )

    write.csv(
      acceptance_summary,
      file.path(output_dir, "acceptance_summary.csv"),
      row.names = FALSE
    )

    write.csv(
      latent_summary,
      file.path(output_dir, "latent_state_summary.csv"),
      row.names = FALSE
    )

    writeLines(
      capture.output(sessionInfo()),
      file.path(output_dir, "sessionInfo.txt")
    )

    cat("\nCanonical results saved to:", normalizePath(output_dir), "\n")
  }

  final_fit
}

#==============================================================================
# Production execution
#
# Set skip_gibbs_demo <- TRUE before sourcing this file when another script
# needs only the function definitions. Otherwise, sourcing this file performs
# the complete deterministic four-chain analysis.
#==============================================================================

if(!exists("skip_gibbs_demo") || isFALSE(skip_gibbs_demo)){

  final_fit <- run_reproducible_svm(
    y_raw  = y_raw,
    y_star = y_star
  )

  chain_results       <- final_fit$chain_results
  posterior_draws     <- final_fit$posterior_draws
  pooled_summary      <- final_fit$posterior_summary
  acceptance_summary  <- final_fit$acceptance_summary
  latent_state_summary <- final_fit$latent_summary
}
