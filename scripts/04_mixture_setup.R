#==============================================================================
# COMPONENT: scripts/04_mixture_setup.R
# PURPOSE: EXACT 10-Component Normal Mixture Parameters (Omori et al., 2007 Table 1)
#==============================================================================

# Authentic Table 1 vectors from Omori et al. (2007)
hiraki_p  <- c(0.00609, 0.04775, 0.13057, 0.20674, 0.22715, 0.18842, 0.12047, 0.05591, 0.01575, 0.00115)
hiraki_m  <- c(1.92677, 1.34744, 0.73504, 0.02266, -0.85173, -1.97278, -3.46788, -5.55246, -8.68384, -14.65000)
hiraki_v2 <- c(0.11265, 0.17788, 0.26768, 0.40611, 0.62699, 0.98583, 1.57469, 2.54498, 4.16591, 7.33342)

# Leverage correlation mapping weights
hiraki_a  <- c(1.01418, 1.02248, 1.03403, 1.05207, 1.08153, 1.13114, 1.21754, 1.37454, 1.68327, 2.50097)
hiraki_b  <- c(0.50710, 0.51124, 0.51701, 0.52604, 0.54076, 0.56557, 0.60877, 0.68728, 0.84163, 1.25049)

# Expanded layout tracker mapping for the 30-component framework
mix_lookup <- expand.grid(j = 0:2, i = 1:10)

cat("[SETUP] Exact Journal Table 1 parameters successfully registered.\n")

