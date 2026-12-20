
run_gibbs_sampler_slice <- function(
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

    current_phi <- sample_phi_slice(
      h               = h_current,
      mu              = current_mu,
      sigma2          = current_sigma2,
      current_phi     = current_phi,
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
