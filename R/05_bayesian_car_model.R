
# ============================================================
# Bayesian Spatial Modelling of Lung Cancer Mortality Risk
# in Thailand
#
# Supplementary Materials
# Author: Kamol Sanittham et al.
#
# Script: 05_bayesian_car_model.R
# Purpose: Fit the Bayesian Leroux CAR model
# ============================================================


# 1. Load required packages -----------------------------------

library(CARBayes)
library(coda)

dir.create("output", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)


# 2. Load spatial objects -------------------------------------

spatial_objects <- readRDS("data/spatial_objects.rds")

sp.dat <- spatial_objects$sp.dat
W.mat  <- spatial_objects$W.mat
W.list <- spatial_objects$W.list

stopifnot(
  nrow(sp.dat) == 77,
  all(sp.dat$E > 0),
  identical(dim(W.mat), c(77L, 77L)),
  isSymmetric(W.mat),
  all(diag(W.mat) == 0),
  all(W.mat %in% c(0, 1)),
  all(rowSums(W.mat) > 0),
  identical(sp.dat$Code, rownames(W.mat)),
  identical(sp.dat$Code, colnames(W.mat))
)


# 3. Check the CARBayes version -------------------------------

carbayes_version <- as.character(
  packageVersion("CARBayes")
)

cat(
  "CARBayes version:",
  carbayes_version, "\n"
)

if (carbayes_version != "6.1.1") {
  
  warning(
    "The CARBayes version differs from the original analysis."
  )
  
}

# Inspect the default model arguments

print(formals(CARBayes::S.CARleroux))

capture.output(
  formals(CARBayes::S.CARleroux),
  file = "output/CARBayes_default_arguments.txt"
)


# 4. Specify the model formula -------------------------------

model_formula <- Y ~ Alcohol + Smoke + Poverty +
  PM25 + offset(log(E))


# 5. Specify MCMC settings ------------------------------------

n.sample <- 300000
burnin   <- 100000
thin     <- 20

n.retained <- (n.sample - burnin) / thin

cat(
  "Total iterations:", n.sample, "\n",
  "Burn-in:", burnin, "\n",
  "Thinning:", thin, "\n",
  "Retained posterior samples:", n.retained, "\n"
)


# 6. Specify the prior distribution ---------------------------

# Inverse-Gamma prior for tau2

prior_tau2 <- c(1, 0.01)

# Default regression coefficient priors are retained
# to reproduce the original model specification.


# 7. Set the random seed --------------------------------------

# A fixed seed is used for reproducible supplementary
# analyses. This may differ from the original analysis.

seed <- 1

set.seed(seed)


# 8. Fit the Bayesian Leroux CAR model ------------------------

start_time <- Sys.time()

model <- S.CARleroux(
  formula = model_formula,
  data = sp.dat,
  family = "poisson",
  prior.tau2 = prior_tau2,
  W = W.mat,
  burnin = burnin,
  n.sample = n.sample,
  thin = thin
)

end_time <- Sys.time()

elapsed_time <- difftime(
  end_time,
  start_time,
  units = "mins"
)

print(elapsed_time)


# 9. Save the fitted model immediately ------------------------

# Save the complete model object before further analysis
# to avoid unnecessary MCMC reruns.

saveRDS(
  model,
  "output/Leroux_CAR_model.rds"
)


# 10. Summarise the fitted model ------------------------------

print(model)

posterior_summary <- model$summary.results

print(posterior_summary)

write.csv(
  posterior_summary,
  "output/Table2_posterior_summary.csv",
  row.names = TRUE
)

capture.output(
  print(model),
  file = "output/Leroux_CAR_model_summary.txt"
)


# 11. Extract posterior samples ------------------------------

beta_post <- as.matrix(model$samples$beta)

phi_post <- as.matrix(model$samples$phi)

rho_post <- as.matrix(model$samples$rho)

tau2_post <- as.matrix(model$samples$tau2)

mu_post <- as.matrix(model$samples$fitted)


# 12. Validate posterior sample dimensions --------------------

print(dim(beta_post))
print(dim(phi_post))
print(dim(rho_post))
print(dim(tau2_post))
print(dim(mu_post))

stopifnot(
  nrow(beta_post) == n.retained,
  ncol(beta_post) == 5,
  nrow(phi_post) == n.retained,
  ncol(phi_post) == 77,
  nrow(rho_post) == n.retained,
  nrow(tau2_post) == n.retained,
  nrow(mu_post) == n.retained,
  ncol(mu_post) == 77
)

stopifnot(
  all(is.finite(beta_post)),
  all(is.finite(phi_post)),
  all(is.finite(rho_post)),
  all(is.finite(tau2_post)),
  all(is.finite(mu_post)),
  all(mu_post > 0),
  all(tau2_post > 0),
  all(rho_post >= 0),
  all(rho_post <= 1)
)


# 13. Assign parameter and provincial identifiers -------------

colnames(beta_post) <- c(
  "(Intercept)",
  "Alcohol",
  "Smoke",
  "Poverty",
  "PM25"
)

colnames(phi_post) <- sp.dat$Code
colnames(mu_post)  <- sp.dat$Code

colnames(rho_post)  <- "rho"
colnames(tau2_post) <- "tau2"


# 14. Verify the fitted values -------------------------------

# Reconstruct the conditional Poisson means from
# posterior regression coefficients and spatial effects.

X <- model.matrix(
  ~ Alcohol + Smoke + Poverty + PM25,
  data = sp.dat
)

eta_post <- beta_post %*% t(X) + phi_post

mu_check <- exp(
  sweep(
    eta_post,
    MARGIN = 2,
    STATS = log(sp.dat$E),
    FUN = "+"
  )
)

fitted_values_check <- all.equal(
  as.numeric(mu_post),
  as.numeric(mu_check),
  tolerance = 1e-6
)

print(fitted_values_check)

stopifnot(isTRUE(fitted_values_check))

rm(eta_post, mu_check)


# 15. Extract model fit statistics ----------------------------

model_fit <- model$modelfit

print(model_fit)

model_fit_results <- data.frame(
  Statistic = names(model_fit),
  Value = as.numeric(model_fit)
)

write.csv(
  model_fit_results,
  "output/Leroux_CAR_model_fit.csv",
  row.names = FALSE
)


# 16. Save posterior samples ---------------------------------

saveRDS(
  list(
    beta = beta_post,
    phi = phi_post,
    rho = rho_post,
    tau2 = tau2_post,
    fitted = mu_post,
    Code = sp.dat$Code,
    Province = sp.dat$Province
  ),
  "output/Leroux_CAR_posterior_samples.rds"
)


# 17. Save model configuration --------------------------------

model_settings <- list(
  Formula = model_formula,
  Family = "poisson",
  Link = "log",
  Prior_tau2 = prior_tau2,
  Burnin = burnin,
  N_sample = n.sample,
  Thin = thin,
  N_retained = n.retained,
  Seed = seed,
  CARBayes_version = carbayes_version,
  Elapsed_minutes = as.numeric(elapsed_time)
)

saveRDS(
  model_settings,
  "output/Leroux_CAR_model_settings.rds"
)

capture.output(
  print(model_settings),
  file = "output/Leroux_CAR_model_settings.txt"
)


# 18. Record session information -----------------------------

capture.output(
  sessionInfo(),
  file = "sessionInfo.txt"
)


# 19. Completion message -------------------------------------

cat(
  "\nBayesian Leroux CAR model fitting",
  "completed successfully.\n"
)

# End of script
