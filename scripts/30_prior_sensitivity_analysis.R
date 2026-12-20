
#==============================================================================
# COMPONENT: scripts/30_prior_sensitivity_analysis.R
# PURPOSE:
# Conduct one-at-a-time Bayesian prior sensitivity analysis for the
# Stochastic Volatility-in-Mean model.
#
# Experiments:
# A: Alternative prior for mu
# B: Alternative prior for phi
# C: Alternative prior for sigma2
#
# Preserves:
# - Original four-chain starting values and seeds
# - Original Gibbs sampler
# - Original baseline priors for unchanged parameters
# - Original MCMC settings in full-analysis mode
#
# Outputs are saved separately for each experiment.
#==============================================================================

library(here)
library(coda)

#==============================================================================
# 1. LOAD THE CURRENT GIBBS SAMPLER
#==============================================================================

# Preserve the existing demonstration-control setting.
previous_skip_gibbs_demo <- if (
  exists("skip_gibbs_demo", envir = .GlobalEnv, inherits = FALSE)
) {
  get("skip_gibbs_demo", envir = .GlobalEnv)
} else {
  NULL
}

# Prevent the production demonstration in Script 18 from running.
skip_gibbs_demo <- TRUE

# Always reload the current Gibbs sampler and its components.
source(here("scripts", "18_gibbs_sampler.R"))

# Restore the previous demonstration-control setting.
if (is.null(previous_skip_gibbs_demo)) {
  rm(skip_gibbs_demo)
} else {
  skip_gibbs_demo <- previous_skip_gibbs_demo
}

# Verify that the sampler accepts the required prior arguments.
required_prior_arguments <- c(
  "mu_prior_mean",
  "mu_prior_var",
  "phi_prior_mean",
  "phi_prior_var",
  "sigma_shape_prior",
  "sigma_scale_prior"
)

available_arguments <- names(formals(run_gibbs_sampler))

missing_arguments <- setdiff(
  required_prior_arguments,
  available_arguments
)

if (length(missing_arguments) > 0L) {
  stop(
    "The Gibbs sampler is missing required prior arguments: ",
    paste(missing_arguments, collapse = ", ")
  )
}

stopifnot(
  exists("run_gibbs_sampler", mode = "function"),
  exists("y_raw"),
  exists("y_star")
)

cat("\nCurrent Gibbs sampler loaded successfully.\n")
cat("All six prior arguments are available.\n")

#==============================================================================
# 2. ANALYSIS MODE
#==============================================================================

# Begin with smoke testing.
# Change to "full" only after verifying the smoke-test outputs.


analysis_mode <- "full"

if (analysis_mode == "smoke") {

  n_iter  <- 100
  burn_in <- 40
  thin_h  <- 10

  output_root <- here("output", "sensitivity_analysis_smoke")

} else if (analysis_mode == "full") {

  n_iter  <- 50000
  burn_in <- 10000
  thin_h  <- 100

  output_root <- here("output", "sensitivity_analysis")

} else {
  stop("Unknown analysis mode.")
}

n_chains <- 4
verbose_every <- if (analysis_mode == "full") 5000 else 50

#==============================================================================
# 3. ORIGINAL FOUR-CHAIN CONFIGURATION
#==============================================================================

chain_configs <- list(

  list(seed = 1187, init_beta = 0.1,
       init_mu = -1.0, init_phi = 0.80, init_sigma = 0.10),

  list(seed = 4521, init_beta = 1.5,
       init_mu = 1.0, init_phi = 0.99, init_sigma = 0.40),

  list(seed = 7734, init_beta = 0.5,
       init_mu = 0.0, init_phi = 0.90, init_sigma = 0.20),

  list(seed = 9902, init_beta = -0.5,
       init_mu = 0.5, init_phi = 0.70, init_sigma = 0.60)

)

#==============================================================================
# 4. DEFINE BASELINE AND ALTERNATIVE PRIORS
#==============================================================================

baseline_priors <- list(

  mu_prior_mean = 0,
  mu_prior_var = 10,

  phi_prior_mean = 0.95,
  phi_prior_var = 0.05,

  sigma_shape_prior = 2.5,
  sigma_scale_prior = 0.025

)

experiments <- list(

  experiment_A_mu = list(
    mu_prior_var = 25
  ),

  experiment_B_phi = list(
    phi_prior_mean = 0.90
  ),

  experiment_C_sigma = list(
    sigma_shape_prior = 4,
    sigma_scale_prior = 0.05
  )

)

#==============================================================================
# 5. REUSABLE EXPERIMENT FUNCTION
#==============================================================================

run_sensitivity_experiment <- function(
    experiment_name,
    prior_changes
) {

  cat("\n=====================================================\n")
  cat("STARTING:", experiment_name, "\n")
  cat("=====================================================\n")

  experiment_dir <- file.path(output_root, experiment_name)

  dir.create(
    experiment_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  # Start with baseline priors and replace only the selected prior.
  experiment_priors <- baseline_priors

  experiment_priors[names(prior_changes)] <- prior_changes

  chain_results <- vector("list", n_chains)

  #---------------------------------------------------------------------------
  # Run four chains
  #---------------------------------------------------------------------------

  for (k in seq_len(n_chains)) {

    cfg <- chain_configs[[k]]

    cat("\n---------------------------------------------\n")
    cat("Chain", k, "of", n_chains,
        "| Seed:", cfg$seed, "\n")
    cat("---------------------------------------------\n")

    set.seed(cfg$seed)

    chain_results[[k]] <- run_gibbs_sampler(

      y_raw = y_raw,
      y_star = y_star,

      n_iter = n_iter,
      burn_in = burn_in,
      thin_h = thin_h,

      init_beta = cfg$init_beta,
      init_mu = cfg$init_mu,
      init_phi = cfg$init_phi,
      init_sigma = cfg$init_sigma,

      verbose_every = verbose_every,

      # Explicitly pass all priors
      mu_prior_mean = experiment_priors$mu_prior_mean,
      mu_prior_var = experiment_priors$mu_prior_var,

      phi_prior_mean = experiment_priors$phi_prior_mean,
      phi_prior_var = experiment_priors$phi_prior_var,

      sigma_shape_prior = experiment_priors$sigma_shape_prior,
      sigma_scale_prior = experiment_priors$sigma_scale_prior
    )

    # Save immediately after each completed chain.
    saveRDS(
      chain_results,
      file.path(experiment_dir, "chain_results_partial.rds")
    )

    cat(
      "\nChain completed.",
      "\nBeta acceptance:",
      chain_results[[k]]$beta_acceptance_rate,
      "\nFFBS correction acceptance:",
      chain_results[[k]]$correction_acceptance_rate,
      "\n"
    )
  }

  #---------------------------------------------------------------------------
  # Convert posterior draws to coda objects
  #---------------------------------------------------------------------------

  to_mcmc_list <- function(parameter_name) {

    coda::as.mcmc.list(
      lapply(
        chain_results,
        function(res) coda::as.mcmc(res[[parameter_name]])
      )
    )
  }

  param_chains <- list(
    beta = to_mcmc_list("beta"),
    mu = to_mcmc_list("mu"),
    phi = to_mcmc_list("phi"),
    sigma2 = to_mcmc_list("sigma2")
  )

  #---------------------------------------------------------------------------
  # Gelman-Rubin R-hat
  #---------------------------------------------------------------------------

  rhat_table <- do.call(
    rbind,
    lapply(names(param_chains), function(p) {

      gd <- tryCatch(
        coda::gelman.diag(
          param_chains[[p]],
          autoburnin = FALSE
        ),
        error = function(e) NULL
      )

      if (is.null(gd)) {
        return(data.frame(
          Parameter = p,
          Point_Rhat = NA_real_,
          Upper_CI_Rhat = NA_real_
        ))
      }

      data.frame(
        Parameter = p,
        Point_Rhat = gd$psrf[1, "Point est."],
        Upper_CI_Rhat = gd$psrf[1, "Upper C.I."]
      )
    })
  )

  #---------------------------------------------------------------------------
  # Effective sample size
  #---------------------------------------------------------------------------

  ess_table <- do.call(
    rbind,
    lapply(names(param_chains), function(p) {

      ess <- sapply(
        param_chains[[p]],
        function(ch) as.numeric(coda::effectiveSize(ch))
      )

      data.frame(
        Parameter = p,
        Chain = seq_len(n_chains),
        ESS = as.numeric(ess),
        ESS_pct = 100 * as.numeric(ess) / (n_iter - burn_in)
      )
    })
  )

  #---------------------------------------------------------------------------
  # Geweke diagnostic
  #---------------------------------------------------------------------------

  geweke_table <- do.call(
    rbind,
    lapply(names(param_chains), function(p) {

      z <- sapply(
        param_chains[[p]],
        function(ch) {
          tryCatch(
            coda::geweke.diag(ch)$z,
            error = function(e) NA_real_
          )
        }
      )

      data.frame(
        Parameter = p,
        Chain = seq_len(n_chains),
        Geweke_z = as.numeric(z),
        Flag = ifelse(
          abs(z) > 1.96,
          "Check convergence",
          ""
        )
      )
    })
  )

  #---------------------------------------------------------------------------
  # Pooled posterior summaries
  #---------------------------------------------------------------------------

  pooled <- lapply(
    c("beta", "mu", "phi", "sigma2"),
    function(p) {
      unlist(
        lapply(chain_results, function(res) res[[p]])
      )
    }
  )

  names(pooled) <- c("beta", "mu", "phi", "sigma2")

  posterior_summary <- data.frame(
    Parameter = names(pooled),
    Mean = sapply(pooled, mean),
    SD = sapply(pooled, sd),
    Median = sapply(pooled, median),
    Q2.5 = sapply(pooled, quantile, probs = 0.025),
    Q97.5 = sapply(pooled, quantile, probs = 0.975)
  )

  #---------------------------------------------------------------------------
  # Acceptance rates
  #---------------------------------------------------------------------------

  acceptance_summary <- data.frame(
    Chain = seq_len(n_chains),

    Beta_acceptance = sapply(
      chain_results,
      function(x) x$beta_acceptance_rate
    ),

    FFBS_correction_acceptance = sapply(
      chain_results,
      function(x) x$correction_acceptance_rate
    )
  )

  #---------------------------------------------------------------------------
  # Save experiment outputs
  #---------------------------------------------------------------------------

  saveRDS(
    chain_results,
    file.path(experiment_dir, "chain_results.rds")
  )

  saveRDS(
    param_chains,
    file.path(experiment_dir, "param_chains.rds")
  )

  saveRDS(
    rhat_table,
    file.path(experiment_dir, "rhat_table.rds")
  )

  saveRDS(
    ess_table,
    file.path(experiment_dir, "ess_table.rds")
  )

  saveRDS(
    geweke_table,
    file.path(experiment_dir, "geweke_table.rds")
  )

  saveRDS(
    posterior_summary,
    file.path(experiment_dir, "posterior_summary.rds")
  )

  saveRDS(
    acceptance_summary,
    file.path(experiment_dir, "acceptance_summary.rds")
  )

  run_config <- list(
    experiment = experiment_name,
    mode = analysis_mode,
    n_chains = n_chains,
    n_iter = n_iter,
    burn_in = burn_in,
    thin_h = thin_h,
    chain_configs = chain_configs,
    priors = experiment_priors,
    beta_prior = list(mean = 0, sd = 10)
  )

  saveRDS(
    run_config,
    file.path(experiment_dir, "run_config.rds")
  )

  #---------------------------------------------------------------------------
  # Display summaries
  #---------------------------------------------------------------------------

  cat("\nPOSTERIOR SUMMARY\n")
  print(posterior_summary, row.names = FALSE)

  cat("\nR-HAT\n")
  print(rhat_table, row.names = FALSE)

  cat("\nESS\n")
  print(ess_table, row.names = FALSE)

  cat("\nGEWEKE\n")
  print(geweke_table, row.names = FALSE)

  cat("\nACCEPTANCE RATES\n")
  print(acceptance_summary, row.names = FALSE)

  cat("\nSaved experiment to:", experiment_dir, "\n")

  invisible(list(
    chain_results = chain_results,
    posterior_summary = posterior_summary,
    rhat_table = rhat_table,
    ess_table = ess_table,
    geweke_table = geweke_table,
    acceptance_summary = acceptance_summary,
    run_config = run_config
  ))
}

#==============================================================================
# 6. RUN THE THREE EXPERIMENTS
#==============================================================================

sensitivity_results <- list()

for (experiment_name in names(experiments)) {

  sensitivity_results[[experiment_name]] <-
    run_sensitivity_experiment(
      experiment_name = experiment_name,
      prior_changes = experiments[[experiment_name]]
    )
}

saveRDS(
  sensitivity_results,
  file.path(output_root, "all_sensitivity_results.rds")
)

cat("\n=====================================================\n")
cat("PRIOR SENSITIVITY ANALYSIS COMPLETED\n")
cat("=====================================================\n")

#==============================================================================
# SECTION 7: PRIOR SENSITIVITY DIAGNOSTIC PLOTS
#
# PURPOSE:
# 1. Examine trace behaviour across the baseline and alternative priors.
# 2. Compare posterior distributions across prior specifications.
# 3. Compare posterior means and 95% credible intervals.
#
# DESIGN:
# Main plotted content receives visual priority.
# Titles, axis labels, legends and subtitles remain restrained.
#
# NOTE:
# Existing posterior draws are used. MCMC simulations are not rerun.
#==============================================================================

#------------------------------------------------------------------------------
# 7.1 LOAD REQUIRED PACKAGE AND RESULTS
#------------------------------------------------------------------------------

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Please install ggplot2 before running this section.")
}

library(ggplot2)

# Locate the baseline posterior results.
# Search the project directory recursively.

project_root <- "C:/Bayesian_SVM_Project"

baseline_candidates <- list.files(
  path = project_root,
  pattern = "^chain_results\\.rds$",
  recursive = TRUE,
  full.names = TRUE
)

# Exclude sensitivity-analysis experiment results.
baseline_candidates <- baseline_candidates[
  !grepl(
    "sensitivity_analysis",
    baseline_candidates,
    ignore.case = TRUE
  )
]

if (length(baseline_candidates) == 0) {

  stop(
    "Baseline chain_results.rds was not found in the project directory. ",
    "Check where the original baseline posterior results were saved."
  )

}

cat("\nBaseline results file found:\n")
cat(baseline_candidates[1], "\n")

baseline_results <- readRDS(
  baseline_candidates[1]
)

# Load sensitivity results if not already available.
if (!exists("sensitivity_results")) {

  sensitivity_results <- readRDS(
    file.path(
      project_root,
      "output",
      "sensitivity_analysis",
      "all_sensitivity_results.rds"
    )
  )

}

# Confirm required experiments.
required_experiments <- c(
  "experiment_A_mu",
  "experiment_B_phi",
  "experiment_C_sigma"
)

if (!all(required_experiments %in% names(sensitivity_results))) {
  stop("One or more sensitivity experiments are missing.")
}

#------------------------------------------------------------------------------
# 7.2 ORGANISE MODEL RESULTS
#------------------------------------------------------------------------------

model_results <- list(

  "Baseline" = baseline_results,

  "Experiment A" =
    sensitivity_results$experiment_A_mu$chain_results,

  "Experiment B" =
    sensitivity_results$experiment_B_phi$chain_results,

  "Experiment C" =
    sensitivity_results$experiment_C_sigma$chain_results

)

parameters <- c(
  "beta",
  "mu",
  "phi",
  "sigma2"
)

#------------------------------------------------------------------------------
# 7.3 EXTRACT POSTERIOR DRAWS
#------------------------------------------------------------------------------

draw_data <- list()

counter <- 1

for (model_name in names(model_results)) {

  current_chains <- model_results[[model_name]]

  for (chain_id in seq_along(current_chains)) {

    for (parameter in parameters) {

      draws <- current_chains[[chain_id]][[parameter]]

      if (is.null(draws) || length(draws) == 0) {

        stop(
          paste(
            "Missing draws for",
            parameter,
            "in",
            model_name,
            "chain",
            chain_id
          )
        )

      }

      draw_data[[counter]] <- data.frame(

        Model = model_name,

        Chain = paste("Chain", chain_id),

        Parameter = parameter,

        Iteration = seq_along(draws),

        Value = as.numeric(draws)

      )

      counter <- counter + 1

    }

  }

}

draw_data <- do.call(rbind, draw_data)

draw_data$Model <- factor(
  draw_data$Model,
  levels = names(model_results)
)

draw_data$Parameter <- factor(
  draw_data$Parameter,
  levels = parameters
)

#------------------------------------------------------------------------------
# 7.4 COMMON PLOT THEME
#------------------------------------------------------------------------------

sensitivity_theme <- theme_bw(base_size = 10) +

  theme(

    # Restrained title and subtitle.
    plot.title = element_text(
      size = 10,
      face = "plain",
      colour = "black"
    ),

    plot.subtitle = element_text(
      size = 8,
      colour = "grey40"
    ),

    # Secondary labels remain visually subordinate.
    axis.title = element_text(
      size = 8,
      face = "plain"
    ),

    axis.text = element_text(
      size = 8,
      colour = "grey25"
    ),

    strip.text = element_text(
      size = 8,
      face = "plain"
    ),

    legend.title = element_text(
      size = 8,
      face = "plain"
    ),

    legend.text = element_text(
      size = 7
    ),

    legend.position = "bottom",

    panel.grid.minor = element_blank(),

    panel.grid.major = element_line(
      linewidth = 0.2,
      colour = "grey90"
    ),

    plot.margin = margin(
      8, 8, 8, 8
    )

  )

#------------------------------------------------------------------------------
# 7.5 TRACE PLOTS
#
# Every tenth retained draw is displayed for readability.
#------------------------------------------------------------------------------

trace_data <- draw_data[
  draw_data$Iteration %% 10 == 0,
]

chain_colours <- c(
  "Chain 1" = "black",
  "Chain 2" = "#0072B2",
  "Chain 3" = "#D55E00",
  "Chain 4" = "#009E73"
)

for (model_name in names(model_results)) {

  p_trace <- ggplot(

    subset(
      trace_data,
      Model == model_name
    ),

    aes(
      x = Iteration,
      y = Value,
      colour = Chain
    )

  ) +

    geom_line(
      linewidth = 0.25,
      alpha = 0.85
    ) +

    scale_colour_manual(
      values = chain_colours
    ) +

    facet_wrap(
      ~ Parameter,
      scales = "free_y",
      ncol = 2,
      labeller = labeller(
        Parameter = c(
          beta = "Beta",
          mu = "Mu",
          phi = "Phi",
          sigma2 = "Sigma-squared"
        )
      )
    ) +

    labs(

      title = paste(
        "Trace Plots:",
        model_name
      ),

      subtitle = "Four chains; every tenth retained draw displayed",

      x = "Retained iteration",

      y = "Parameter value",

      colour = "Chain"

    ) +

    sensitivity_theme

  print(p_trace)

}

#------------------------------------------------------------------------------
# 7.6 POSTERIOR DENSITY COMPARISON
#------------------------------------------------------------------------------

for (parameter in parameters) {

  p_density <- ggplot(

    subset(
      draw_data,
      Parameter == parameter
    ),

    aes(
      x = Value,
      colour = Model,
      linetype = Model
    )

  ) +

    geom_density(
      linewidth = 0.8,
      adjust = 1
    ) +

    labs(

      title = paste(
        "Posterior Density:",
        parameter
      ),

      x = "Posterior value",

      y = "Density",

      colour = "Prior specification",

      linetype = "Prior specification"

    ) +

    sensitivity_theme

  print(p_density)

}

#------------------------------------------------------------------------------
# 7.7 POSTERIOR MEANS AND 95% CREDIBLE INTERVALS
#------------------------------------------------------------------------------

summary_list <- list()

counter <- 1

for (model_name in names(model_results)) {

  for (parameter in parameters) {

    values <- draw_data$Value[
      draw_data$Model == model_name &
        draw_data$Parameter == parameter
    ]

    summary_list[[counter]] <- data.frame(

      Model = model_name,

      Parameter = parameter,

      Posterior_Mean = mean(values),

      Lower_95 = unname(
        quantile(values, 0.025)
      ),

      Upper_95 = unname(
        quantile(values, 0.975)
      )

    )

    counter <- counter + 1

  }

}

posterior_comparison <- do.call(
  rbind,
  summary_list
)

posterior_comparison$Model <- factor(
  posterior_comparison$Model,
  levels = names(model_results)
)

posterior_comparison$Parameter <- factor(
  posterior_comparison$Parameter,
  levels = parameters
)

# Print numerical results in the console.
cat("\n")
cat("============================================================\n")
cat("POSTERIOR COMPARISON ACROSS PRIOR SPECIFICATIONS\n")
cat("============================================================\n")

print(
  posterior_comparison,
  row.names = FALSE
)

#------------------------------------------------------------------------------
# 7.8 POSTERIOR MEAN AND CREDIBLE INTERVAL PLOTS
#------------------------------------------------------------------------------

for (parameter in parameters) {

  p_comparison <- ggplot(

    subset(
      posterior_comparison,
      Parameter == parameter
    ),

    aes(
      x = Model,
      y = Posterior_Mean
    )

  ) +

    geom_errorbar(

      aes(
        ymin = Lower_95,
        ymax = Upper_95
      ),

      width = 0.12,

      linewidth = 0.55

    ) +

    geom_point(
      size = 2.2
    ) +

    labs(

      title = paste(
        "Posterior Estimate:",
        parameter
      ),

      x = "Prior specification",

      y = "Posterior mean with 95% credible interval"

    ) +

    sensitivity_theme +

    theme(

      axis.text.x = element_text(
        angle = 15,
        hjust = 1,
        size = 7
      )

    )

  print(p_comparison)

}

#------------------------------------------------------------------------------
# END OF SECTION 7
#------------------------------------------------------------------------------

cat("\n")
cat("Prior sensitivity diagnostic plots completed.\n")
cat("Existing posterior draws were used; no MCMC reruns were performed.\n")
