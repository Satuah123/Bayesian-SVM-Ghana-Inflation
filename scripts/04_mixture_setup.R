#==============================================================================
# COMPONENT: scripts/04_mixture_setup.R
# PURPOSE: EXACT 10-Component Normal Mixture Parameters (Omori et al., 2007 Table 1)
#==============================================================================

# Table 1 vectors from Omori et al. (2007)
hiraki_p  <- c(0.00609, 0.04775, 0.13057, 0.20674, 0.22715, 0.18842, 0.12047, 0.05591, 0.01575, 0.00115)
hiraki_m  <- c(1.92677, 1.34744, 0.73504, 0.02266, -0.85173, -1.97278, -3.46788, -5.55246, -8.68384, -14.65000)
hiraki_v2 <- c(0.11265, 0.17788, 0.26768, 0.40611, 0.62699, 0.98583, 1.57469, 2.54498, 4.16591, 7.33342)

# Expanded layout tracker mapping for the 30-component framework
mix_lookup <- expand.grid(j = 0:2, i = 1:10)

cat("[SETUP] Journal Table 1 parameters successfully registered.\n")

# Apply hiraki weights to mix_lookup
mix_lookup$weight <- hiraki_a[mix_lookup$i] * hiraki_b[mix_lookup$i]
