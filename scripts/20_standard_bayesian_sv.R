#==============================================================================
# COMPONENT: scripts/20_standard_bayesian_sv.R
#
# PURPOSE:
# Standard Bayesian Stochastic Volatility benchmark model.
#
# This benchmark is kept COMPLETELY SEPARATE from the thesis SV-in-Mean model.
#
# STANDARD SV MODEL:
#
#   r_t = exp(h_t / 2) * epsilon_t
#   epsilon_t ~ N(0,1)
#
#   h_t = mu + phi * (h_{t-1} - mu) + sigma * eta_t
#   eta_t ~ N(0,1)
#
# Therefore:
#
#   log(r_t^2) = h_t + log(epsilon_t^2)
#
# and
#
#   log(epsilon_t^2)
#
# is approximated by the standard 10-component normal mixture.
#
# IMPORTANT:
#
# This is a BENCHMARK MODEL only.
# It does NOT replace scripts 07-19 or the SV-in-Mean thesis model.
#
# Uses:
#   03_transform_data.R
#   04_mixture_setup.R
#   15_sample_mu.R
#   16_sample_phi.R
#   17_sample_sigma.R
#
#==============================================================================


cat("\n")
cat("=====================================================\n")
cat(" STANDARD BAYESIAN SV BENCHMARK\n")
cat("=====================================================\n\n")


#==============================================================================
# 1. PACKAGES
#==============================================================================

library(here)
library(coda)


#==============================================================================
# 2. LOAD DATA AND MIXTURE PARAMETERS
#==============================================================================

source(here("scripts", "03_transform_data.R"))
source(here("scripts", "04_mixture_setup.R"))

# Load the existing parameter samplers.
#
# These use the same prior structure as the current thesis implementation.
# We are doing this deliberately so that the standard SV and SV-in-Mean
# models are initially compared under similar prior assumptions.

source(here("scripts", "15_sample_mu.R"))
source(here("scripts", "16_sample_phi.R"))
source(here("scripts", "17_sample_sigma.R"))


#==============================================================================
# 3. OBSERVED SERIES FOR STANDARD SV
#==============================================================================

# y_raw is created by 03_transform_data.R.
#
# IMPORTANT:
# This script uses whatever scaling is currently defined in that script.
# For the preferred comparison, use the x100 inflation version that produced
# the better-behaved SV-in-Mean chains.

r_sv <- as.numeric(y_raw)

T_months <- length(r_sv)

if(T_months < 2){
  stop("Standard SV benchmark requires at least two observations.")
}

if(any(!is.finite(r_sv))){
  stop("Non-finite observations detected in r_sv.")
}


#------------------------------------------------------------------------------
# Standard SV transformation
#
# r_t = exp(h_t/2) epsilon_t
#
# => log(r_t^2) = h_t + log(epsilon_t^2)
#
# Small constant only protects against log(0) if an observation is exactly zero.
#------------------------------------------------------------------------------

sv_log_square <- log(r_sv^2 + 1e-12)


cat("Number of observations :", T_months, "\n")
cat("First raw observations :\n")
print(head(r_sv))

cat("\nFirst log-squared observations:\n")
print(head(sv_log_square))


#==============================================================================
# 4. STANDARD 10-COMPONENT CENTRAL MIXTURE
#==============================================================================

# These come directly from 04_mixture_setup.R

mix_prob <- hiraki_p
mix_mean <- hiraki_m
mix_var  <- hiraki_v2

K_comps <- length(mix_prob)


# Validation

if(
  length(mix_prob) == 0 ||
  length(mix_mean) != K_comps ||
  length(mix_var) != K_comps
){
  stop("Mixture parameter vectors have incompatible lengths.")
}

if(
  any(!is.finite(mix_prob)) ||
  any(!is.finite(mix_mean)) ||
  any(!is.finite(mix_var))
){
  stop("Non-finite mixture parameters detected.")
}

if(any(mix_prob <= 0)){
  stop("Mixture probabilities must all be positive.")
}

if(any(mix_var <= 0)){
  stop("Mixture variances must all be positive.")
}

if(!is.finite(sum(mix_prob)) || sum(mix_prob) <= 0){
  stop("Mixture probabilities must have a positive finite sum.")
}

mix_prob <- mix_prob / sum(mix_prob)


#==============================================================================
# 5. FUNCTION: STANDARD SV MIXTURE PROBABILITIES
#
# Computes:
#
# P(s_t = k | y*_t, h_t)
#
# proportional to
#
# p_k N(y*_t - h_t ; m_k, v_k)
#
#==============================================================================

calculate_sv_mixture_probabilities <- function(
    y_star_sv,
    h
){

  T_obs <- length(y_star_sv)

  if(length(h) != T_obs){
    stop("y_star_sv and h must have the same length.")
  }


  # Residual from:
  #
  # y*_t = h_t + mixture_error_t

  residual <- y_star_sv - h


  # Storage for log probabilities

  log_weights <- matrix(
    NA_real_,
    nrow = T_obs,
    ncol = K_comps
  )


  for(k in seq_len(K_comps)){

    log_weights[, k] <-

      log(mix_prob[k]) +

      dnorm(
        residual,
        mean = mix_mean[k],
        sd   = sqrt(mix_var[k]),
        log  = TRUE
      )

  }


  #--------------------------------------------------------------------------
  # Log-sum-exp stabilization
  #--------------------------------------------------------------------------

  max_log <- apply(log_weights, 1, max)

  stable_weights <-
    exp(
      log_weights -
        matrix(
          max_log,
          nrow = T_obs,
          ncol = K_comps
        )
    )


  weight_sum <- pmax(
    rowSums(stable_weights),
    1e-300
  )


  component_prob <-
    stable_weights / weight_sum


  return(component_prob)

}


#==============================================================================
# 6. FUNCTION: SAMPLE STANDARD SV MIXTURE INDICATORS
#==============================================================================

sample_sv_indicators <- function(component_prob){

  T_obs <- nrow(component_prob)

  cumulative_prob <-
    t(
      apply(component_prob, 1, cumsum)
    )


  u <- runif(T_obs)


  sampled_states <-
    rowSums(
      cumulative_prob <
        matrix(
          u,
          nrow = T_obs,
          ncol = ncol(component_prob)
        )
    ) + 1L


  # Numerical protection

  sampled_states <-
    pmin(
      sampled_states,
      ncol(component_prob)
    )


  return(as.integer(sampled_states))

}


#==============================================================================
# 7. FUNCTION: STANDARD SV KALMAN FILTER
#
# Conditional on mixture indicators:
#
# y*_t - m_{s_t} = h_t + error_t
#
# error_t ~ N(0, v_{s_t})
#
# State equation:
#
# h_t = mu(1-phi) + phi*h_{t-1} + sigma*eta_t
#
#==============================================================================

run_standard_sv_kalman <- function(
    y_star_sv,
    indicators,
    current_mu,
    current_phi,
    current_sigma2
){

  T_obs <- length(y_star_sv)


  if(length(indicators) != T_obs){
    stop("Indicators and transformed observations must have same length.")
  }


  if(abs(current_phi) >= 1){
    stop("|phi| must be < 1 for stationary standard SV benchmark.")
  }


  if(current_sigma2 <= 0){
    stop("sigma2 must be positive.")
  }


  #--------------------------------------------------------------------------
  # Observation equation parameters
  #--------------------------------------------------------------------------

  selected_mean <-
    mix_mean[indicators]

  selected_var <-
    mix_var[indicators]


  # Gaussian observation:
  #
  # y_adjusted_t = h_t + e_t

  y_adjusted <-
    y_star_sv - selected_mean


  #--------------------------------------------------------------------------
  # Allocate filter arrays
  #--------------------------------------------------------------------------

  a_pred <- numeric(T_obs)
  P_pred <- numeric(T_obs)

  a_filt <- numeric(T_obs)
  P_filt <- numeric(T_obs)

  innovation          <- numeric(T_obs)
  innovation_variance <- numeric(T_obs)
  kalman_gain         <- numeric(T_obs)

  log_likelihood <- 0


  #--------------------------------------------------------------------------
  # Initial stationary distribution:
  #
  # h_1 ~ N(mu, sigma2 / (1 - phi^2))
  #
  # IMPORTANT:
  # At t = 1 we use this distribution DIRECTLY.
  # We do not propagate it one extra period before observing y_1.
  #--------------------------------------------------------------------------

  a_pred[1] <- current_mu

  P_pred[1] <-
    current_sigma2 /
    (1 - current_phi^2)


  innovation[1] <-
    y_adjusted[1] -
    a_pred[1]


  innovation_variance[1] <-
    P_pred[1] +
    selected_var[1]


  kalman_gain[1] <-
    P_pred[1] /
    innovation_variance[1]


  a_filt[1] <-
    a_pred[1] +
    kalman_gain[1] *
    innovation[1]


  P_filt[1] <-
    (1 - kalman_gain[1]) *
    P_pred[1]


  log_likelihood <-
    log_likelihood +
    dnorm(
      innovation[1],
      mean = 0,
      sd   = sqrt(innovation_variance[1]),
      log  = TRUE
    )


  #--------------------------------------------------------------------------
  # Kalman recursion for t = 2,...,T
  #--------------------------------------------------------------------------

  if(T_obs >= 2){

    for(t in 2:T_obs){

      # State prediction

      a_pred[t] <-
        current_mu * (1 - current_phi) +
        current_phi * a_filt[t - 1]


      P_pred[t] <-
        current_phi^2 *
        P_filt[t - 1] +
        current_sigma2


      # Observation innovation

      innovation[t] <-
        y_adjusted[t] -
        a_pred[t]


      innovation_variance[t] <-
        P_pred[t] +
        selected_var[t]


      # Kalman gain

      kalman_gain[t] <-
        P_pred[t] /
        innovation_variance[t]


      # Filter update

      a_filt[t] <-
        a_pred[t] +
        kalman_gain[t] *
        innovation[t]


      P_filt[t] <-
        (1 - kalman_gain[t]) *
        P_pred[t]


      # Likelihood contribution

      log_likelihood <-
        log_likelihood +
        dnorm(
          innovation[t],
          mean = 0,
          sd   = sqrt(innovation_variance[t]),
          log  = TRUE
        )

    }

  }


  return(
    list(

      filtered_mean       = a_filt,
      filtered_variance   = P_filt,

      predicted_mean      = a_pred,
      predicted_variance  = P_pred,

      y_adjusted          = y_adjusted,

      mixture_indicator   = indicators,
      mixture_mean        = selected_mean,
      mixture_variance    = selected_var,

      innovation          = innovation,
      innovation_variance = innovation_variance,
      kalman_gain         = kalman_gain,

      log_likelihood      = log_likelihood
    )
  )

}


#==============================================================================
# 8. FUNCTION: STANDARD SV FFBS
#
# Carter-Kohn backward simulation smoother
#==============================================================================

sample_standard_sv_states <- function(
    kf_output,
    current_phi
){

  a_f <- kf_output$filtered_mean
  P_f <- kf_output$filtered_variance

  a_p <- kf_output$predicted_mean
  P_p <- kf_output$predicted_variance


  T_obs <- length(a_f)

  h_draw <- numeric(T_obs)


  #--------------------------------------------------------------------------
  # Draw terminal state h_T
  #--------------------------------------------------------------------------

  h_draw[T_obs] <-
    rnorm(
      n    = 1,
      mean = a_f[T_obs],
      sd   = sqrt(
        max(P_f[T_obs], 1e-10)
      )
    )


  #--------------------------------------------------------------------------
  # Backward simulation
  #--------------------------------------------------------------------------

  if(T_obs >= 2){

    for(t in (T_obs - 1):1){

      J_t <-
        (P_f[t] * current_phi) /
        max(P_p[t + 1], 1e-12)


      h_mean <-
        a_f[t] +
        J_t *
        (
          h_draw[t + 1] -
            a_p[t + 1]
        )


      h_var <-
        P_f[t] -
        (J_t^2) *
        P_p[t + 1]


      h_var <-
        max(h_var, 1e-10)


      h_draw[t] <-
        rnorm(
          n    = 1,
          mean = h_mean,
          sd   = sqrt(h_var)
        )

    }

  }


  return(h_draw)

}


#==============================================================================
# 9. FUNCTION: RUN ONE STANDARD SV MCMC CHAIN
#==============================================================================

run_standard_sv <- function(
    y_raw_sv,
    n_iter      = 50000,
    burn_in     = 10000,
    thin_h      = 100,
    init_mu     = 0,
    init_phi    = 0.95,
    init_sigma  = 0.30,
    verbose_every = 1000
){

  if(burn_in >= n_iter){
    stop("burn_in must be smaller than n_iter.")
  }


  if(abs(init_phi) >= 1){
    stop("Initial phi must satisfy |phi| < 1.")
  }


  if(init_sigma <= 0){
    stop("Initial sigma must be positive.")
  }


  #--------------------------------------------------------------------------
  # Transform observations
  #--------------------------------------------------------------------------

  y_star_sv <-
    log(
      as.numeric(y_raw_sv)^2 +
        1e-12
    )


  T_obs <- length(y_star_sv)


  #--------------------------------------------------------------------------
  # Initial parameter values
  #--------------------------------------------------------------------------

  current_mu     <- init_mu
  current_phi    <- init_phi
  current_sigma  <- init_sigma
  current_sigma2 <- init_sigma^2


  # Initialize latent volatility at stationary mean

  h_current <-
    rep(
      current_mu,
      T_obs
    )


  #--------------------------------------------------------------------------
  # Parameter storage
  #--------------------------------------------------------------------------

  mu_chain     <- numeric(n_iter)
  phi_chain    <- numeric(n_iter)
  sigma2_chain <- numeric(n_iter)


  #--------------------------------------------------------------------------
  # Store selected latent paths only
  #--------------------------------------------------------------------------

  h_keep_idx <-
    seq(
      from = 1,
      to   = n_iter,
      by   = thin_h
    )


  h_chain <-
    matrix(
      NA_real_,
      nrow = length(h_keep_idx),
      ncol = T_obs
    )


  h_row <- 1L


  #--------------------------------------------------------------------------
  # Gibbs loop
  #--------------------------------------------------------------------------

  for(iter in seq_len(n_iter)){


    #======================================================================
    # STEP 1: Mixture indicators s | y*, h
    #======================================================================

    component_prob <-
      calculate_sv_mixture_probabilities(
        y_star_sv = y_star_sv,
        h         = h_current
      )


    indicators <-
      sample_sv_indicators(
        component_prob
      )


    #======================================================================
    # STEP 2: Kalman filter
    #======================================================================

    kf_output <-
      run_standard_sv_kalman(
        y_star_sv      = y_star_sv,
        indicators     = indicators,
        current_mu     = current_mu,
        current_phi    = current_phi,
        current_sigma2 = current_sigma2
      )


    #======================================================================
    # STEP 3: FFBS latent state draw
    #======================================================================

    h_current <-
      sample_standard_sv_states(
        kf_output   = kf_output,
        current_phi = current_phi
      )


    #======================================================================
    # STEP 4: mu | h, phi, sigma2
    #======================================================================

    current_mu <-
      sample_mu(
        h      = h_current,
        phi    = current_phi,
        sigma2 = current_sigma2
      )


    #======================================================================
    # STEP 5: phi | h, mu, sigma2
    #======================================================================

    current_phi <-
      sample_phi(
        h      = h_current,
        mu     = current_mu,
        sigma2 = current_sigma2
      )


    #======================================================================
    # STEP 6: sigma2 | h, mu, phi
    #======================================================================

    sigma_draw <-
      sample_sigma(
        h   = h_current,
        mu  = current_mu,
        phi = current_phi
      )


    current_sigma2 <-
      sigma_draw$sigma2


    current_sigma <-
      sigma_draw$sigma


    #======================================================================
    # STORE PARAMETER DRAWS
    #======================================================================

    mu_chain[iter]     <- current_mu
    phi_chain[iter]    <- current_phi
    sigma2_chain[iter] <- current_sigma2


    # Store latent path occasionally

    if(iter %in% h_keep_idx){

      h_chain[h_row, ] <-
        h_current

      h_row <- h_row + 1L

    }


    #======================================================================
    # PROGRESS
    #======================================================================

    if(verbose_every > 0 &&
       iter %% verbose_every == 0){

      cat(
        sprintf(
          paste0(
            "Iter %5d | ",
            "mu = %8.3f | ",
            "phi = %.4f | ",
            "sigma = %.4f\n"
          ),
          iter,
          current_mu,
          current_phi,
          current_sigma
        )
      )

    }

  }


  #--------------------------------------------------------------------------
  # Remove burn-in
  #--------------------------------------------------------------------------

  keep <-
    (burn_in + 1):n_iter


  h_keep_after <-
    h_keep_idx[
      h_keep_idx > burn_in
    ]


  h_rows_after <-
    which(
      h_keep_idx > burn_in
    )


  #--------------------------------------------------------------------------
  # Return posterior draws
  #--------------------------------------------------------------------------

  return(
    list(

      mu =
        mu_chain[keep],

      phi =
        phi_chain[keep],

      sigma2 =
        sigma2_chain[keep],

      sigma =
        sqrt(
          sigma2_chain[keep]
        ),

      h =
        h_chain[
          h_rows_after,
          ,
          drop = FALSE
        ],

      h_iterations =
        h_keep_after,

      n_iter =
        n_iter,

      burn_in =
        burn_in,

      thin_h =
        thin_h
    )
  )

}


#==============================================================================
# 10. RUN FOUR CHAINS
#==============================================================================

cat("\n")
cat("=====================================================\n")
cat(" RUNNING STANDARD SV BENCHMARK CHAINS\n")
cat("=====================================================\n")


standard_sv_configs <- list(

  list(
    seed  = 1187,
    mu    = -1.0,
    phi   = 0.80,
    sigma = 0.10
  ),

  list(
    seed  = 4521,
    mu    = 1.0,
    phi   = 0.99,
    sigma = 0.40
  ),

  list(
    seed  = 7734,
    mu    = 0.0,
    phi   = 0.90,
    sigma = 0.20
  ),

  list(
    seed  = 9902,
    mu    = 0.5,
    phi   = 0.70,
    sigma = 0.60
  )

)


n_chains <- length(standard_sv_configs)

n_iter_standard  <- 50000
burn_standard    <- 10000
thin_h_standard  <- 100


standard_sv_results <-
  vector(
    mode   = "list",
    length = n_chains
  )


for(k in seq_len(n_chains)){

  cfg <-
    standard_sv_configs[[k]]


  cat("\n")
  cat(
    sprintf(
      paste0(
        "Standard SV Chain %d/%d ",
        "(seed=%d, mu=%.2f, phi=%.2f, sigma=%.2f)\n"
      ),
      k,
      n_chains,
      cfg$seed,
      cfg$mu,
      cfg$phi,
      cfg$sigma
    )
  )


  set.seed(cfg$seed)


  start_time <-
    proc.time()[3]


  standard_sv_results[[k]] <-
    run_standard_sv(

      y_raw_sv = r_sv,

      n_iter  = n_iter_standard,
      burn_in = burn_standard,
      thin_h  = thin_h_standard,

      init_mu    = cfg$mu,
      init_phi   = cfg$phi,
      init_sigma = cfg$sigma,

      verbose_every = 5000
    )


  elapsed <-
    proc.time()[3] -
    start_time


  cat(
    sprintf(
      "Chain %d completed in %.1f seconds.\n",
      k,
      elapsed
    )
  )

}


#==============================================================================
# 11. BUILD CODA OBJECTS
#==============================================================================

to_standard_mcmc_list <- function(parameter){

  mcmc.list(

    lapply(
      standard_sv_results,
      function(x){

        mcmc(
          x[[parameter]]
        )

      }
    )

  )

}


standard_mcmc_mu <-
  to_standard_mcmc_list("mu")

standard_mcmc_phi <-
  to_standard_mcmc_list("phi")

standard_mcmc_sigma2 <-
  to_standard_mcmc_list("sigma2")

standard_mcmc_sigma <-
  to_standard_mcmc_list("sigma")


standard_param_chains <-
  list(

    mu     = standard_mcmc_mu,
    phi    = standard_mcmc_phi,
    sigma2 = standard_mcmc_sigma2,
    sigma  = standard_mcmc_sigma

  )


#==============================================================================
# 12. GELMAN-RUBIN R-HAT
#==============================================================================

cat("\n")
cat("=====================================================\n")
cat(" STANDARD SV: GELMAN-RUBIN R-HAT\n")
cat("=====================================================\n")


standard_rhat_table <-
  do.call(

    rbind,

    lapply(
      c("mu", "phi", "sigma2"),
      function(p){

        gd <-
          gelman.diag(
            standard_param_chains[[p]],
            autoburnin = FALSE
          )


        data.frame(

          Parameter =
            p,

          Point_Rhat =
            gd$psrf[1, 1],

          Upper_CI_Rhat =
            gd$psrf[1, 2]

        )

      }
    )

  )


print(
  standard_rhat_table,
  row.names = FALSE
)


#==============================================================================
# 13. EFFECTIVE SAMPLE SIZE
#==============================================================================

cat("\n")
cat("=====================================================\n")
cat(" STANDARD SV: EFFECTIVE SAMPLE SIZE\n")
cat("=====================================================\n")


standard_ess_table <-
  do.call(

    rbind,

    lapply(
      c("mu", "phi", "sigma2"),
      function(p){

        ess_per_chain <-
          sapply(
            standard_param_chains[[p]],
            effectiveSize
          )


        draws_per_chain <-
          length(
            standard_param_chains[[p]][[1]]
          )


        data.frame(

          Parameter =
            p,

          Chain =
            seq_along(
              ess_per_chain
            ),

          ESS =
            as.numeric(
              ess_per_chain
            ),

          ESS_pct =
            100 *
            as.numeric(
              ess_per_chain
            ) /
            draws_per_chain

        )

      }
    )

  )


print(
  standard_ess_table,
  row.names = FALSE
)


#==============================================================================
# 14. GEWEKE DIAGNOSTIC
#==============================================================================

cat("\n")
cat("=====================================================\n")
cat(" STANDARD SV: GEWEKE DIAGNOSTIC\n")
cat("=====================================================\n")


standard_geweke_table <-
  do.call(

    rbind,

    lapply(
      c("mu", "phi", "sigma2"),
      function(p){

        z_per_chain <-
          sapply(
            standard_param_chains[[p]],
            function(ch){

              geweke.diag(ch)$z

            }
          )


        data.frame(

          Parameter =
            p,

          Chain =
            seq_along(
              z_per_chain
            ),

          Geweke_z =
            as.numeric(
              z_per_chain
            ),

          Flag =

              ifelse(
                abs(z_per_chain) > 1.96,
                "Review",
                "No flag"

            )

        )

      }
    )

  )


print(
  standard_geweke_table,
  row.names = FALSE
)


#==============================================================================
# 15. POOLED POSTERIOR DISTRIBUTIONS
#==============================================================================

standard_pooled <-
  list(

    mu =
      unlist(
        lapply(
          standard_sv_results,
          function(x) x$mu
        )
      ),

    phi =
      unlist(
        lapply(
          standard_sv_results,
          function(x) x$phi
        )
      ),

    sigma2 =
      unlist(
        lapply(
          standard_sv_results,
          function(x) x$sigma2
        )
      ),

    sigma =
      unlist(
        lapply(
          standard_sv_results,
          function(x) x$sigma
        )
      )

  )


#==============================================================================
# 16. POOLED POSTERIOR SUMMARY
#==============================================================================

standard_pooled_summary <-
  data.frame(

    Parameter =
      names(
        standard_pooled
      ),

    Mean =
      sapply(
        standard_pooled,
        mean
      ),

    SD =
      sapply(
        standard_pooled,
        sd
      ),

    Q2.5 =
      sapply(
        standard_pooled,
        quantile,
        probs = 0.025
      ),

    Q50 =
      sapply(
        standard_pooled,
        median
      ),

    Q97.5 =
      sapply(
        standard_pooled,
        quantile,
        probs = 0.975
      )

  )


cat("\n")
cat("=====================================================\n")
cat(" STANDARD SV POOLED POSTERIOR SUMMARY\n")
cat("=====================================================\n")


print(
  standard_pooled_summary,
  row.names = FALSE
)


#==============================================================================
# 17. PHI-SIGMA2 POSTERIOR DEPENDENCE
#==============================================================================

standard_phi_draws <-
  standard_pooled$phi

standard_sigma2_draws <-
  standard_pooled$sigma2


standard_dependence <-
  data.frame(

    Measure =
      c(
        "Pearson",
        "Spearman"
      ),

    Correlation =
      c(

        cor(
          standard_phi_draws,
          standard_sigma2_draws
        ),

        cor(
          standard_phi_draws,
          standard_sigma2_draws,
          method = "spearman"
        )

      )

  )


cat("\n")
cat("=====================================================\n")
cat(" STANDARD SV: PHI-SIGMA2 DEPENDENCE\n")
cat("=====================================================\n")


print(
  standard_dependence,
  row.names = FALSE
)


#==============================================================================
# 18. POSTERIOR MEAN LATENT VOLATILITY
#==============================================================================

# Combine retained h draws from all four chains

standard_h_all <-
  do.call(
    rbind,
    lapply(
      standard_sv_results,
      function(x) x$h
    )
  )


standard_h_mean <-
  colMeans(
    standard_h_all
  )


# Posterior volatility scale:
#
# sigma_t = exp(h_t / 2)

standard_volatility_mean <-
  colMeans(
    exp(
      standard_h_all / 2
    )
  )


#==============================================================================
# 19. SAVE RESULTS
#==============================================================================

standard_results_dir <-
  here(
    "results",
    "standard_sv"
  )


dir.create(
  standard_results_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


saveRDS(
  standard_sv_results,
  file.path(
    standard_results_dir,
    "standard_sv_results.rds"
  )
)


saveRDS(
  standard_param_chains,
  file.path(
    standard_results_dir,
    "standard_param_chains.rds"
  )
)


saveRDS(
  standard_rhat_table,
  file.path(
    standard_results_dir,
    "standard_rhat_table.rds"
  )
)


saveRDS(
  standard_ess_table,
  file.path(
    standard_results_dir,
    "standard_ess_table.rds"
  )
)


saveRDS(
  standard_geweke_table,
  file.path(
    standard_results_dir,
    "standard_geweke_table.rds"
  )
)


saveRDS(
  standard_pooled,
  file.path(
    standard_results_dir,
    "standard_pooled.rds"
  )
)


saveRDS(
  standard_pooled_summary,
  file.path(
    standard_results_dir,
    "standard_pooled_summary.rds"
  )
)


saveRDS(
  standard_dependence,
  file.path(
    standard_results_dir,
    "standard_phi_sigma_dependence.rds"
  )
)


saveRDS(
  standard_h_mean,
  file.path(
    standard_results_dir,
    "standard_h_mean.rds"
  )
)


saveRDS(
  standard_volatility_mean,
  file.path(
    standard_results_dir,
    "standard_volatility_mean.rds"
  )
)


cat("\n")
cat("Standard SV results saved to:\n")
cat(standard_results_dir, "\n")


#==============================================================================
# 20. TRACE PLOTS
#==============================================================================

tryCatch({

  local({

    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par), add = TRUE)

    par(
      mfrow = c(3, 1),
      mar = c(3, 3, 2, 1),
      mgp = c(1.8, 0.6, 0),
      cex.axis = 0.75,
      cex.lab = 0.8,
      cex.main = 0.9
    )

    plot(
      standard_mcmc_mu,
      main = expression(mu)
    )

    plot(
      standard_mcmc_phi,
      main = expression(phi)
    )

    plot(
      standard_mcmc_sigma2,
      main = expression(sigma^2)
    )

  })

}, error = function(e){

  message(
    "Skipping automatic trace display: ",
    conditionMessage(e)
  )

})

  #--------------------------------------------------------------------------
  # Mu
  #--------------------------------------------------------------------------

  plot(
    standard_mcmc_mu,
    main = expression(mu)
  )


  par(old_par)


 error = function(e){

  message(
    "Skipping automatic trace display: ",
    conditionMessage(e)
  )

}


#==============================================================================
# 21. BASIC VOLATILITY PLOT
#==============================================================================

tryCatch({

  par(
    mfrow = c(1, 1),
    cex.main = 0.9,
    cex.lab = 0.8,
    cex.axis = 0.7
  )

  plot(
    standard_volatility_mean,
    type = "l",
    col = "black",
    lwd = 1,
    xlab = "Month",
    ylab = expression(exp(h[t] / 2)),
    main = "Standard Bayesian SV: Posterior Mean Volatility",
    col.main = "grey35",
    col.lab = "grey40",
    col.axis = "grey55"
  )

}, error = function(e){

  message(
    "Skipping volatility plot: ",
    conditionMessage(e)
  )

})


#==============================================================================
# COMPLETION MESSAGE
#==============================================================================

cat("\n")
cat("=====================================================\n")
cat(" STANDARD BAYESIAN SV BENCHMARK COMPLETE\n")
cat("=====================================================\n")
