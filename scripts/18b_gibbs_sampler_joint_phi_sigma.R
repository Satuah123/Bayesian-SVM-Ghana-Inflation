#==============================================================================
# COMPONENT: scripts/18b_gibbs_sampler_joint_phi_sigma.R
#
# PURPOSE:
# Outer Gibbs sampler for Bayesian SV-in-Mean using a JOINT
# Metropolis-Hastings update for (phi, sigma2).
#
# This is an EXPERIMENTAL computational improvement.
# It does NOT change the SV-in-Mean model.
#
# One Gibbs sweep:
#
# 1. Mixture indicators + Kalman filter
# 2. FFBS proposal for h
# 3. MH mixture correction
# 4. beta | h
# 5. mu | h, phi, sigma2
# 6. JOINT (phi, sigma2) | h, mu
#
#==============================================================================

library(here)


#==============================================================================
# SAFE SOURCE HELPER
#
# IMPORTANT:
# Define this BEFORE using safe_source()
#==============================================================================

safe_source <- function(path){

  tryCatch(

    source(path),

    error = function(e){

      if(
        grepl(
          "figure margins too large|plot.new",
          conditionMessage(e)
        )
      ){

        message(
          "[18b] Ignoring cosmetic plotting error while loading ",
          basename(path),
          ": ",
          conditionMessage(e)
        )

      } else {

        stop(e)

      }

    }

  )

}


#==============================================================================
# LOAD PIPELINE COMPONENTS
#==============================================================================

safe_source(
  here("scripts", "03_transform_data.R")
)

safe_source(
  here("scripts", "05_mixture_weights.R")
)

safe_source(
  here("scripts", "07_sample_mixture_indicators.R")
)

safe_source(
  here("scripts", "12_kalman_filter.R")
)

safe_source(
  here("scripts", "13_FFBS.R")
)

safe_source(
  here("scripts", "13b_mixture_correction.R")
)

safe_source(
  here("scripts", "14_sample_beta.R")
)

safe_source(
  here("scripts", "15_sample_mu.R")
)

# NEW JOINT SAMPLER
safe_source(
  here(
    "scripts",
    "16b_sample_phi_sigma_joint.R"
  )
)


cat(
  "\n--- Loading Component 18b: Joint Phi-Sigma2 Gibbs Sampler ---\n"
)


#==============================================================================
# FUNCTION: run_gibbs_sampler_joint
#==============================================================================

run_gibbs_sampler_joint <- function(

  y_raw,

  y_star,

  n_iter = 5000,

  burn_in = 1000,

  thin_h = 10,

  init_beta = 0.5,

  init_mu = 0,

  init_phi = 0.95,

  init_sigma = 0.20,

  beta_proposal_sd = 0.15,

  # Learned proposal covariance
  joint_proposal_cov = NULL,

  # Extra tuning control
  joint_proposal_scale = 0.25,

  verbose_every = 500,

  # Optional callback(iter, n_iter), invoked at the same cadence as the
  # console progress message. Used by, e.g., a Shiny progress bar.
  # Leaving this NULL preserves existing behavior exactly.
  progress_callback = NULL

){

  #==========================================================================
  # BASIC CHECKS
  #==========================================================================

  if(burn_in >= n_iter){

    stop(
      "burn_in must be smaller than n_iter"
    )

  }


  if(abs(init_phi) >= 1){

    stop(
      "init_phi must satisfy |phi| < 1"
    )

  }


  if(init_sigma <= 0){

    stop(
      "init_sigma must be positive"
    )

  }


  #==========================================================================
  # LOAD JOINT PROPOSAL COVARIANCE
  #
  # If not explicitly supplied, load the matrix generated from the
  # previous 50,000-iteration baseline run.
  #==========================================================================

  if(is.null(joint_proposal_cov)){

    proposal_file <-
      here(
        "results",
        "joint_proposal_cov.rds"
      )


    if(!file.exists(proposal_file)){

      stop(
        paste0(
          "joint_proposal_cov.rds not found.\n",
          "Run the proposal calibration script first."
        )
      )

    }


    joint_proposal_cov <-
      readRDS(
        proposal_file
      )

  }


  if(
    !all(
      dim(joint_proposal_cov) ==
      c(2,2)
    )
  ){

    stop(
      "joint_proposal_cov must be a 2 x 2 matrix"
    )

  }


  if(joint_proposal_scale <= 0){

    stop(
      "joint_proposal_scale must be positive"
    )

  }


  #--------------------------------------------------------------------------
  # Proposal actually used
  #
  # We start conservatively because the covariance estimated from the
  # marginal posterior may be somewhat wider than the conditional
  # (phi, sigma2 | h, mu) posterior used within a Gibbs iteration.
  #--------------------------------------------------------------------------

  proposal_cov_used <-
    joint_proposal_scale *
    joint_proposal_cov


  # Check covariance is positive definite

  tryCatch(

    chol(
      proposal_cov_used
    ),

    error = function(e){

      stop(
        "Joint proposal covariance is not positive definite."
      )

    }

  )


  T_months <-
    length(
      y_star
    )


  #==========================================================================
  # INITIAL VALUES
  #==========================================================================

  current_beta <-
    init_beta

  current_mu <-
    init_mu

  current_phi <-
    init_phi

  current_sigma <-
    init_sigma

  current_sigma2 <-
    init_sigma^2


  # Initial latent state path

  h_current <-
    rep(
      current_mu,
      T_months
    )


  #==========================================================================
  # STORAGE
  #==========================================================================

  beta_chain <-
    numeric(
      n_iter
    )

  mu_chain <-
    numeric(
      n_iter
    )

  phi_chain <-
    numeric(
      n_iter
    )

  sigma2_chain <-
    numeric(
      n_iter
    )


  beta_accept <-
    logical(
      n_iter
    )

  correction_accept <-
    logical(
      n_iter
    )

  # NEW
  joint_accept <-
    logical(
      n_iter
    )


  # Latent states

  h_keep_idx <-
    seq(
      1,
      n_iter,
      by = thin_h
    )


  h_chain <-
    matrix(

      NA_real_,

      nrow =
        length(
          h_keep_idx
        ),

      ncol =
        T_months

    )


  h_row <-
    1L


  #==========================================================================
  # GIBBS LOOP
  #==========================================================================

  for(
    iter in seq_len(n_iter)
  ){


    #======================================================================
    # STEP 1-2:
    # MIXTURE INDICATORS + KALMAN FILTER
    #======================================================================

    initial_variance <-

      current_sigma2 /

      (
        1 -
          current_phi^2
      )


    kalman_output <-
      run_kalman_filter(

        y_star =
          y_star,

        h_current =
          h_current,

        current_beta =
          current_beta,

        current_mu =
          current_mu,

        current_phi =
          current_phi,

        current_sigma =
          current_sigma,

        initial_mean =
          current_mu,

        initial_variance =
          initial_variance

      )


    #======================================================================
    # STEP 3:
    # FFBS LATENT STATE PROPOSAL
    #======================================================================

    h_proposed <-
      sample_latent_states(

        kf_output =
          kalman_output,

        current_phi =
          current_phi

      )


    #======================================================================
    # STEP 4:
    # MIXTURE APPROXIMATION MH CORRECTION
    #======================================================================

    correction <-
      correct_ffbs_draw(

        y_raw =
          y_raw,

        y_star =
          y_star,

        current_beta =
          current_beta,

        h_old =
          h_current,

        mixture_mean_old =
          kalman_output$mixture_mean,

        mixture_var_old =
          kalman_output$mixture_variance,

        h_new =
          h_proposed,

        mixture_mean_new =
          kalman_output$mixture_mean,

        mixture_var_new =
          kalman_output$mixture_variance

      )


    h_current <-
      correction$h


    correction_accept[iter] <-
      correction$accepted


    #======================================================================
    # STEP 5:
    # BETA | H
    #======================================================================

    beta_draw <-
      sample_beta(

        current_beta =
          current_beta,

        y_raw =
          y_raw,

        h =
          h_current,

        proposal_sd =
          beta_proposal_sd

      )


    current_beta <-
      beta_draw$beta


    beta_accept[iter] <-
      beta_draw$accepted


    #======================================================================
    # STEP 6:
    # MU | H, PHI, SIGMA2
    #======================================================================

    current_mu <-
      sample_mu(

        h =
          h_current,

        phi =
          current_phi,

        sigma2 =
          current_sigma2

      )


    #======================================================================
    # STEP 7:
    #
    # JOINT UPDATE:
    #
    # (phi, sigma2) | h, mu
    #
    # Replaces:
    #
    #   sample_phi()
    #
    # followed by:
    #
    #   sample_sigma()
    #
    #======================================================================

    joint_draw <-
      sample_phi_sigma_joint(

        current_phi =
          current_phi,

        current_sigma2 =
          current_sigma2,

        h =
          h_current,

        mu =
          current_mu,

        proposal_cov =
          proposal_cov_used

      )


    current_phi <-
      joint_draw$phi


    current_sigma2 <-
      joint_draw$sigma2


    current_sigma <-
      joint_draw$sigma


    joint_accept[iter] <-
      joint_draw$accepted


    #======================================================================
    # STORE CURRENT ITERATION
    #======================================================================

    beta_chain[iter] <-
      current_beta


    mu_chain[iter] <-
      current_mu


    phi_chain[iter] <-
      current_phi


    sigma2_chain[iter] <-
      current_sigma2


    #----------------------------------------------------------------------
    # Store latent path occasionally
    #----------------------------------------------------------------------

    if(
      iter %in%
      h_keep_idx
    ){

      h_chain[
        h_row,
      ] <-
        h_current


      h_row <-
        h_row +
        1L

    }


    #======================================================================
    # PROGRESS REPORT
    #======================================================================

    if(

      verbose_every > 0 &&

      iter %%
      verbose_every ==
      0

    ){

      window <-
        max(
          1,
          iter -
            verbose_every +
            1
        ):
        iter


      cat(

        sprintf(

          paste0(

            "Iter %5d | ",

            "beta = %6.3f | ",

            "mu = %7.3f | ",

            "phi = %6.3f | ",

            "sigma = %6.3f | ",

            "beta acc. = %.2f | ",

            "FFBS-corr. acc. = %.2f | ",

            "joint acc. = %.2f\n"

          ),

          iter,

          current_beta,

          current_mu,

          current_phi,

          current_sigma,

          mean(
            beta_accept[
              window
            ]
          ),

          mean(
            correction_accept[
              window
            ]
          ),

          mean(
            joint_accept[
              window
            ]
          )

        )

      )

    }


    #======================================================================
    # OPTIONAL PROGRESS CALLBACK (e.g. Shiny progress bar)
    #======================================================================

    if(

      !is.null(progress_callback) &&

      verbose_every > 0 &&

      iter %%
      verbose_every ==
      0

    ){

      progress_callback(
        iter,
        n_iter
      )

    }

  }


  #==========================================================================
  # DROP BURN-IN
  #==========================================================================

  keep <-
    (burn_in + 1):
    n_iter


  h_keep_after <-

    h_keep_idx[
      h_keep_idx >
        burn_in
    ]


  #==========================================================================
  # RETURN RESULTS
  #==========================================================================

  list(

    beta =
      beta_chain[
        keep
      ],

    mu =
      mu_chain[
        keep
      ],

    phi =
      phi_chain[
        keep
      ],

    sigma2 =
      sigma2_chain[
        keep
      ],


    h =
      h_chain[
        h_keep_idx >
          burn_in,
        ,
        drop = FALSE
      ],


    h_iterations =
      h_keep_after,


    beta_acceptance_rate =

      mean(
        beta_accept[
          keep
        ]
      ),


    correction_acceptance_rate =

      mean(
        correction_accept[
          keep
        ]
      ),


    # NEW
    joint_acceptance_rate =

      mean(
        joint_accept[
          keep
        ]
      ),


    proposal_cov_used =
      proposal_cov_used,


    joint_proposal_scale =
      joint_proposal_scale,


    n_iter =
      n_iter,

    burn_in =
      burn_in,

    thin_h =
      thin_h

  )

}


cat(
  "Component 18b loaded successfully.\n"
)


#==============================================================================
# PILOT RUN
#
# IMPORTANT:
# Do a SHORT pilot first.
#
# Do not immediately run 4 x 50,000.
#==============================================================================

if(
  !exists(
    "skip_gibbs_joint_demo"
  ) ||
  isFALSE(
    skip_gibbs_joint_demo
  )
){

  set.seed(
    7364
  )


  joint_cov <-
    readRDS(

      here(
        "results",
        "joint_proposal_cov.rds"
      )

    )


  gibbs_joint_result <-
    run_gibbs_sampler_joint(

      y_raw =
        y_raw,

      y_star =
        y_star,

      n_iter =
        50000,

      burn_in =
        10000,

      thin_h =
        10,

      joint_proposal_cov =
        joint_cov,

      joint_proposal_scale =
        0.10,

      verbose_every =
        500

    )


  #==========================================================================
  # PILOT SUMMARY
  #==========================================================================

  cat("\n")
  cat("=====================================================\n")
  cat(" JOINT PHI-SIGMA2 PILOT SUMMARY\n")
  cat("=====================================================\n")


  cat(

    "Iterations retained             :",

    length(
      gibbs_joint_result$beta
    ),

    "\n"

  )


  cat(

    "Beta acceptance rate            :",

    round(
      gibbs_joint_result$beta_acceptance_rate,
      3
    ),

    "\n"

  )


  cat(

    "FFBS correction acceptance rate :",

    round(
      gibbs_joint_result$correction_acceptance_rate,
      3
    ),

    "\n"

  )


  cat(

    "Joint phi-sigma2 acceptance rate:",

    round(
      gibbs_joint_result$joint_acceptance_rate,
      3
    ),

    "\n\n"

  )


  #==========================================================================
  # POSTERIOR SUMMARY
  #==========================================================================

  posterior_summary_joint <-
    data.frame(

      Parameter =
        c(
          "beta",
          "mu",
          "phi",
          "sigma2"
        ),

      Mean =
        c(

          mean(
            gibbs_joint_result$beta
          ),

          mean(
            gibbs_joint_result$mu
          ),

          mean(
            gibbs_joint_result$phi
          ),

          mean(
            gibbs_joint_result$sigma2
          )

        ),

      SD =
        c(

          sd(
            gibbs_joint_result$beta
          ),

          sd(
            gibbs_joint_result$mu
          ),

          sd(
            gibbs_joint_result$phi
          ),

          sd(
            gibbs_joint_result$sigma2
          )

        ),

      Q2.5 =
        c(

          quantile(
            gibbs_joint_result$beta,
            0.025
          ),

          quantile(
            gibbs_joint_result$mu,
            0.025
          ),

          quantile(
            gibbs_joint_result$phi,
            0.025
          ),

          quantile(
            gibbs_joint_result$sigma2,
            0.025
          )

        ),

      Q97.5 =
        c(

          quantile(
            gibbs_joint_result$beta,
            0.975
          ),

          quantile(
            gibbs_joint_result$mu,
            0.975
          ),

          quantile(
            gibbs_joint_result$phi,
            0.975
          ),

          quantile(
            gibbs_joint_result$sigma2,
            0.975
          )

        )

    )


  print(
    posterior_summary_joint,
    row.names = FALSE
  )


  #==========================================================================
  # SAVE PILOT
  #==========================================================================

  dir.create(

    here(
      "output",
      "joint_sampler"
    ),

    showWarnings =
      FALSE,

    recursive =
      TRUE

  )


  saveRDS(

    gibbs_joint_result,

    here(
      "output",
      "joint_sampler",
      "gibbs_joint_result.rds"
    )

  )


  saveRDS(

    posterior_summary_joint,

    here(
      "output",
      "joint_sampler",
      "posterior_summary_joint.rds"
    )

  )


  cat(
    "\nSaved joint-sampler pilot to output/joint_sampler/\n"
  )

}
