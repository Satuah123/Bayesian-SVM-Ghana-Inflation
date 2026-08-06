# ==========================================================
# 03_transform_data.R
# Log-squared transformation for Bayesian SVM
# ==========================================================


# Load previous script
  source(here("scripts", "01_load_data.R"))



# Original inflation series
y_raw <- cpi$Inflation



# Protect against zero inflation
epsilon <- 1e-6



# Log squared transformation
y_star <- log(
  y_raw^2 + epsilon
)



# Store transformed data
svm_data <- data.frame(
  Date = cpi$Date,
  Inflation = y_raw,
  y_star = y_star
)


print(head(svm_data))


cat("Transformation completed\n")