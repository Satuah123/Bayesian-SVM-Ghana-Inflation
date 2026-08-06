#==============================================================================
# COMPONENT: scripts/18_gibbs_sampler.R
# PURPOSE:
# Outer Gibbs sampler for the Bayesian SV-in-Mean (SVM) model of
# Hiraki, Chib and Omori (2024). Ties together the mixture-linearised FFBS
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
# Note on the correction step: the mixture indicators s are drawn from
# calculate_mixture_probabilities(y_star, h, mixture_result) using the
# CURRENT (pre-sweep) h, inside run_kalman_filter(). FFBS then proposes h*
# under that same s. The correction in 13b therefore compares the true vs.
# mixture-implied density of h_old and h* using the SAME mixture parameters
# (kalman_output$mixture_mean / mixture_variance), exactly as in the KSC/
# Omori/Hiraki augmentation scheme.
#==============================================================================

library(here)

#------------------------------------------------------------------------------
# Load all pipeline components. Each script's own demo/test section also
# runs once here (as it does whenever sourced individually) -- this is
# expected and mirrors the rest of the codebase's convention.
#------------------------------------------------------------------------------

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
safe_source(here("scripts", "08_sample_mixture_indicators.R"))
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
    verbose_every     = 500
){

  if(burn_in >= n_iter){
    stop("burn_in must be smaller than n_iter")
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

  h_keep_idx <- seq(1, n_iter, by = thin_h)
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

    #-- 6-8. mu, phi, sigma2 | h  (conjugate) -------------------------------

    current_mu <- sample_mu(
      h      = h_current,
      phi    = current_phi,
      sigma2 = current_sigma2
    )

    current_phi <- sample_phi(
      h      = h_current,
      mu     = current_mu,
      sigma2 = current_sigma2
    )

    sigma_draw <- sample_sigma(
      h   = h_current,
      mu  = current_mu,
      phi = current_phi
    )

    current_sigma2 <- sigma_draw$sigma2
    current_sigma  <- sigma_draw$sigma

    #-- Store ----------------------------------------------------------------

    beta_chain[iter]   <- current_beta
    mu_chain[iter]     <- current_mu
    phi_chain[iter]    <- current_phi
    sigma2_chain[iter] <- current_sigma2

    if(iter %in% h_keep_idx){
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
  h_keep_after  <- h_keep_idx[h_keep_idx > burn_in]

  list(
    beta   = beta_chain[keep],
    mu     = mu_chain[keep],
    phi    = phi_chain[keep],
    sigma2 = sigma2_chain[keep],

    h            = h_chain[h_keep_idx > burn_in, , drop = FALSE],
    h_iterations = h_keep_after,

    beta_acceptance_rate       = mean(beta_accept[keep]),
    correction_acceptance_rate = mean(correction_accept[keep]),

    n_iter  = n_iter,
    burn_in = burn_in,
    thin_h  = thin_h
  )

}

cat("Component 18 loaded successfully.\n")

#==============================================================================
# RUN THE DEMO SAMPLER (skipped if skip_gibbs_demo == TRUE, e.g. when this
# file is sourced purely for run_gibbs_sampler() by another script such as
# 19_convergence_diagnostics.R)
#==============================================================================

if(!exists("skip_gibbs_demo") || isFALSE(skip_gibbs_demo)){

#==============================================================================
  # RUN THE SAMPLER
  #==============================================================================
  
  set.seed(7364)
  
  gibbs_result <- run_gibbs_sampler(
    y_raw   = y_raw,
    y_star  = y_star,
    n_iter  = 5000,
    burn_in = 1000,
    thin_h  = 10
  )
  
  #==============================================================================
  # DIAGNOSTICS
  #==============================================================================
  
  cat("\n=====================================================\n")
  cat("GIBBS SAMPLER SUMMARY\n")
  cat("=====================================================\n")
  
  cat("Iterations retained (post burn-in) :", length(gibbs_result$beta), "\n")
  cat("Beta acceptance rate               :", round(gibbs_result$beta_acceptance_rate, 3), "\n")
  cat("FFBS correction acceptance rate    :", round(gibbs_result$correction_acceptance_rate, 3), "\n\n")
  
  posterior_summary <- data.frame(
    Parameter = c("beta", "mu", "phi", "sigma2"),
    Mean = c(
      mean(gibbs_result$beta), mean(gibbs_result$mu),
      mean(gibbs_result$phi),  mean(gibbs_result$sigma2)
    ),
    SD = c(
      sd(gibbs_result$beta), sd(gibbs_result$mu),
      sd(gibbs_result$phi),  sd(gibbs_result$sigma2)
    ),
    Q2.5 = c(
      quantile(gibbs_result$beta,   0.025), quantile(gibbs_result$mu,     0.025),
      quantile(gibbs_result$phi,    0.025), quantile(gibbs_result$sigma2, 0.025)
    ),
    Q97.5 = c(
      quantile(gibbs_result$beta,   0.975), quantile(gibbs_result$mu,     0.975),
      quantile(gibbs_result$phi,    0.975), quantile(gibbs_result$sigma2, 0.975)
    )
  )
  
  print(posterior_summary)
  
  # Trace plots (wrapped: a too-small graphics device should not abort a
  # script that has already produced valid posterior chains)
  tryCatch({
  
    old_par <- par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
  
    plot(gibbs_result$beta,   type = "l", main = expression(beta),
         xlab = "Iteration (post burn-in)", ylab = "")
    plot(gibbs_result$mu,     type = "l", main = expression(mu),
         xlab = "Iteration (post burn-in)", ylab = "")
    plot(gibbs_result$phi,    type = "l", main = expression(phi),
         xlab = "Iteration (post burn-in)", ylab = "")
    plot(gibbs_result$sigma2, type = "l", main = expression(sigma^2),
         xlab = "Iteration (post burn-in)", ylab = "")
  
    par(old_par)
  
    # Posterior mean latent log-volatility path
    h_post_mean <- colMeans(gibbs_result$h)
  
    plot(
      h_post_mean,
      type = "l",
      main = "Posterior Mean Latent Log-Volatility",
      xlab = "Month",
      ylab = expression(h[t])
    )
  
  }, error = function(e){
    message("[18] Skipping diagnostic plots (graphics device issue): ",
            conditionMessage(e))
  })

}
