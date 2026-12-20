# Bayesian Stochastic Volatility-in-Mean Modelling of Ghanaian Inflation

## Overview

This repository contains the R implementation and supporting computational results for a Bayesian Stochastic Volatility-in-Mean (SVM) model applied to monthly inflation in Ghana.

The study examines the evolution of inflation uncertainty and its conditional association with mean inflation using 194 monthly observations from February 2010 to March 2026. Unlike a conventional stochastic volatility model, the SVM specification allows the latent volatility process to enter both the conditional mean and conditional variance of inflation. This provides a framework for examining whether periods of greater inflation uncertainty are associated with higher or lower conditional mean inflation.

The analysis builds on established Bayesian methods for stochastic volatility modelling, particularly the mixture-based approaches developed by Kim, Shephard and Chib (1998), Omori et al. (2007), and the generalized mixture sampler for stochastic volatility-in-mean models developed by Hiraki, Chib and Omori (2026). It also contributes to the growing literature on inflation volatility in Ghana, including the work of Korkpoe, Ahiakpor and Amarteifio (2024).

The repository provides the R scripts, estimation procedures, diagnostic tools, robustness analyses, and supporting results used in the study.

## Ghanaian Monthly Inflation

![Monthly inflation in Ghana, February 2010–March 2026](figures/monthly_inflation_series.png)

Figure 1. Monthly inflation in Ghana, February 2010–March 2026.

## Research motivation and contribution

Inflation uncertainty is an important feature of macroeconomic dynamics because fluctuations in the price level can affect economic decisions, planning, and policy formulation. Understanding not only the level of inflation but also the uncertainty surrounding it is therefore relevant to the analysis of inflation dynamics.

This study applies a Bayesian stochastic volatility-in-mean framework to Ghanaian monthly inflation data. Its main focus is to:

- Estimate the time-varying conditional uncertainty of inflation.
- Examine the conditional association between inflation uncertainty and mean inflation.
- Assess the persistence of the latent volatility process.
- Evaluate the adequacy of the proposed model using posterior predictive checks and model comparison.
- Investigate the robustness of the results under alternative specifications and prior assumptions.

The analysis is intended to complement existing research on Ghanaian inflation volatility by examining the relationship between conditional mean inflation and latent inflation uncertainty within an SVM framework.

## Model specification

The model is specified as

\[
y_t = \beta \exp(h_t/2) + \exp(h_t/2)\varepsilon_t,
\]

where

\[
\varepsilon_t \sim N(0,1),
\]

and the latent log-volatility process follows

\[
h_{t+1} = \mu + \phi(h_t-\mu)+\eta_t,
\]

with

\[
\eta_t \sim N(0,\sigma^2).
\]

The initial state follows the stationary distribution

\[
h_1 \sim N\left(\mu,\frac{\sigma^2}{1-\phi^2}\right),
\qquad |\phi|<1.
\]

The model parameters are:

- \(\beta\): Measures the conditional association between inflation uncertainty and mean inflation.
- \(\mu\): Represents the long-run level of the latent log-volatility process.
- \(\phi\): Measures the persistence of the latent volatility process.
- \(\sigma^2\): Represents the innovation variance of the latent volatility process.

The quantity \(\exp(h_t/2)\) is the latent conditional standard deviation of inflation and serves as the model-based measure of inflation uncertainty. The coefficient \(\beta\) captures a conditional association, not a causal effect.

## Data

The analysis uses monthly Ghanaian inflation data covering February 2010 to March 2026, giving a total of 194 observations.

The data comprise Ghana's monthly inflation series derived from the Consumer Price Index (CPI). The underlying inflation data are publicly available Ghanaian macroeconomic data.

We gratefully acknowledge the Bank of Ghana and Carl Hope Korkpoe and his co-authors for facilitating access to the dataset and granting permission for its inclusion in this repository. Their assistance has made it possible to provide the data alongside the computational implementation, supporting transparency and reproducibility.

The data are provided for research and academic use. Users should retain the appropriate acknowledgement when using or redistributing the dataset.

## Estimation methodology

The model is estimated using Bayesian Markov chain Monte Carlo methods. The computational implementation draws on the mixture-based stochastic volatility framework of Kim, Shephard and Chib (1998), the mixture approximation developed by Omori et al. (2007), and the generalized 30-component normal-mixture approximation proposed by Hiraki, Chib and Omori (2026).

The estimation procedure incorporates:

1. Construction of the normal-mixture approximation.
2. Sampling of mixture indicators.
3. State-space representation of the latent volatility process.
4. Kalman filtering.
5. Forward Filtering Backward Sampling (FFBS) for latent volatility states.
6. Parameter-specific Metropolis-Hastings and other sampling updates.
7. Metropolis-Hastings correction for approximation error.
8. Posterior convergence and sampling-efficiency assessment.

The main estimation uses four MCMC chains, each with 50,000 iterations and 10,000 burn-in iterations. The implementation also includes alternative sampling procedures and sensitivity analyses.

## Main findings

The main estimation results provide evidence of a positive conditional association between inflation uncertainty and mean inflation. The posterior mean of the SVM coefficient is approximately 1.0104, with a 95% credible interval of [0.8282, 1.1949].

The latent volatility process is highly persistent, with a posterior mean persistence parameter of approximately 0.9273. This corresponds to an estimated volatility half-life of about 9.2 months, indicating that deviations in latent volatility tend to dissipate gradually rather than immediately.

The estimated conditional standard deviation varies considerably over the sample. The posterior mean volatility reaches its highest estimated level in November 2022, at approximately 2.725, highlighting a period of elevated inflation uncertainty around the 2022 inflation episode.

Model comparison using WAIC and LOO information criteria favours the SVM specification over the standard stochastic volatility benchmark in this application. Posterior predictive checks and additional sensitivity analyses provide further assessments of model adequacy and robustness.

These findings should be interpreted within the conditional structure of the model. In particular, the positive estimate of \(\beta\) indicates an association between inflation uncertainty and conditional mean inflation; it does not establish a causal relationship.

## Robustness and additional analyses

Several additional analyses are implemented to examine the reliability of the main findings:

- Standard stochastic volatility benchmark: Estimates a conventional Bayesian SV model for comparison with the SVM specification.
- Alternative inflation specification: Examines the sensitivity of the results to an alternative transformation of the inflation series.
- Prior sensitivity analysis: Assesses the influence of alternative prior specifications on posterior estimates.
- Post-2021 subsample estimation: Re-estimates the model using the post-2021 observations as a separate sensitivity exercise.
- Alternative sampling procedures: Implements joint and slice-sampling approaches for selected model parameters.
- Posterior predictive checks: Evaluates the model's ability to reproduce selected characteristics of the observed inflation series.
- Information criteria: Compares the SVM and standard SV models using WAIC and LOO.
- Period descriptive comparison: Compares inflation and estimated conditional volatility between pre-2022 and post-2021 periods using full-sample posterior volatility estimates.

The period descriptive comparison is not a separate model estimation. The post-2021 subsample estimation is conducted independently as a sensitivity analysis.

## Repository structure

The repository is organised around the computational stages of the analysis:

```text
Bayesian_SVM_Project/
│
├── data/
│   └── Ghana_CPI.csv
│
├── scripts/
│   ├── 01_load_data.R
│   ├── 02_EDA.R
│   ├── 03_transform_data.R
│   ├── 04_mixture_setup.R
│   ├── 05_mixture_weights.R
│   ├── 06_Beta_simulation_mixture.R
│   ├── 07_sample_mixture_indicators.R
│   ├── 08_prepare_state_space.R
│   ├── 09_state_space_setup.R
│   ├── 10_simulate_states.R
│   ├── 11_state_space_simulation.R
│   ├── 12_kalman_filter.R
│   ├── 13_FFBS.R
│   ├── 13b_mixture_correction.R
│   ├── 14_sample_beta.R
│   ├── 15_sample_mu.R
│   ├── 16_sample_phi.R
│   ├── 16b_sample_phi_sigma_joint.R
│   ├── 16c_sample_phi_slice.R
│   ├── 17_sample_sigma.R
│   ├── 18_gibbs_sampler.R
│   ├── 18b_gibbs_sampler_joint_phi_sigma.R
│   ├── 18c_gibbs_sampler_slice.R
│   ├── 18d_run_post2021_slice_sensitivity.R
│   ├── 19_convergence_diagnostics.R
│   ├── 19b_construct_alternative_inflation.R
│   ├── 19c_estimate_alternative_inflation.R
│   ├── 20_standard_bayesian_sv.R
│   ├── 21_posterior_predictive_checks.R
│   ├── 22_publication_plots.R
│   ├── 23_validate_mixture_approximation.R
│   ├── 24_model_comparison_ic.R
│   ├── 25_mcmc_trace_plots.R
│   ├── 26_density_plots.R
│   ├── 27_autocorrelation_ess.R
│   ├── 28_MCSE.R
│   ├── 29_acceptance_rate.R
│   ├── 30_prior_sensitivity_analysis.R
│   └── 31_period_descriptive_comparison.R
│
├── output/
├── results/
├── renv/
├── .Rprofile
├── renv.lock
└── README.md
```

The `scripts/` directory contains the numbered implementation, estimation, diagnostic, and supplementary analysis scripts. The `output/` and `results/` directories contain generated figures, posterior summaries, diagnostic results, and other supporting computational outputs.

## Reproducibility and software requirements

The analysis is implemented in R. Package dependencies are managed using `renv`.

To restore the package environment, open the project in R or RStudio and run:

```r
renv::restore()
```

The `renv.lock` file records the package versions used in the project.

The scripts are numbered according to the computational workflow. Some scripts depend on objects or intermediate results generated by earlier scripts, so the analysis should be executed in the intended sequence.

The main MCMC estimation is computationally intensive and may require substantial execution time.

## References

The implementation and methodological framework draw on the following studies:

1. Kim, S., Shephard, N., & Chib, S. (1998). Stochastic volatility: Likelihood inference and comparison with ARCH models. The Review of Economic Studies, 65 (3), 361–393. https://doi.org/10.1111/1467-937X.00050

2. Omori, Y., Chib, S., Shephard, N., & Nakajima, J. (2007). Stochastic volatility with leverage: Fast and efficient likelihood inference. Journal of Econometrics, 140(2), 425–449. https://doi.org/10.1016/j.jeconom.2006.07.008

3. Hiraki, D., Chib, S., & Omori, Y. (2026). Stochastic volatility in mean: Efficient analysis by a generalized mixture sampler. Journal of Econometrics, 256, Article 105949. https://doi.org/10.1016/j.jeconom.2025.105949

4. Korkpoe, C. H., Ahiakpor, F., & Amarteifio, E. N. A. (2024). Bayesian inference for inflation volatility modeling in Ghana. African Journal of Economic and Management Studies, 16 (1), 34–46. https://doi.org/10.1108/AJEMS-04-2023-0132

## Further reading

This repository provides the computational implementation and supporting results of the study. The README is intended as an introduction to the research, data, methodology, and findings rather than a substitute for the full academic discussion.

Readers interested in the complete model derivations, estimation details, diagnostic assessments, robustness analyses, and broader interpretation of the results are encouraged to consult the accompanying research thesis or paper.

For a more comprehensive understanding of the study, its methodological contributions, and the implications of the findings, please refer to the full research paper.
