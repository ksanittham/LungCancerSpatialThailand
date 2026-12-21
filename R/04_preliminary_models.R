
# ============================================================
# Bayesian Spatial Modelling of Lung Cancer Mortality Risk
# in Thailand
#
# Supplementary Materials
# Author: Kamol Sanittham et al.
#
# Script: 04_preliminary_models.R
# Purpose: Fit preliminary non-spatial regression models
# ============================================================


# 1. Load required packages -----------------------------------

library(spdep)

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
  identical(sp.dat$Code, rownames(W.mat)),
  identical(
    sp.dat$Code,
    attr(W.list$neighbours, "region.id")
  )
)


# 3. Specify the regression formula ---------------------------

model_formula <- Y ~ Alcohol + Smoke + Poverty +
  PM25 + offset(log(E))


# 4. Fit the Poisson regression model -------------------------

model_poisson <- glm(
  formula = model_formula,
  family = poisson(link = "log"),
  data = sp.dat
)

summary(model_poisson)

stopifnot(model_poisson$converged)


# 5. Assess overdispersion ------------------------------------

# Pearson residuals

res_poisson <- residuals(
  model_poisson,
  type = "pearson"
)

# Pearson chi-square statistic

pearson_chisq <- sum(res_poisson^2)

# Residual degrees of freedom

residual_df <- df.residual(model_poisson)

# Pearson dispersion statistic

dispersion_pearson <- pearson_chisq / residual_df

# Deviance-based dispersion statistic

dispersion_deviance <- deviance(model_poisson) /
  residual_df

# Approximate goodness-of-fit test

overdispersion_p <- pchisq(
  pearson_chisq,
  df = residual_df,
  lower.tail = FALSE
)

overdispersion_results <- data.frame(
  Pearson_Chi_square = pearson_chisq,
  Residual_df = residual_df,
  Pearson_dispersion = dispersion_pearson,
  Deviance_dispersion = dispersion_deviance,
  P_value = overdispersion_p
)

print(overdispersion_results)

write.csv(
  overdispersion_results,
  "output/Overdispersion_results.csv",
  row.names = FALSE
)


# 6. Fit the Quasi-Poisson regression model -------------------

model_quasi <- glm(
  formula = model_formula,
  family = quasipoisson(link = "log"),
  data = sp.dat
)

summary(model_quasi)

stopifnot(model_quasi$converged)

dispersion_quasi <- summary(model_quasi)$dispersion

cat(
  "Quasi-Poisson dispersion:",
  dispersion_quasi, "\n"
)


# 7. Export regression coefficients ---------------------------

poisson_coef <- as.data.frame(
  summary(model_poisson)$coefficients
)

quasi_coef <- as.data.frame(
  summary(model_quasi)$coefficients
)

write.csv(
  poisson_coef,
  "output/Poisson_coefficients.csv"
)

write.csv(
  quasi_coef,
  "output/QuasiPoisson_coefficients.csv"
)


# 8. Estimate relative risks ---------------------------------

# A 10-percentage-point increase for Alcohol, Smoke
# and Poverty, and a 10 microgram/m3 increase for PM2.5.

covariates <- c(
  "Alcohol", "Smoke", "Poverty", "PM25"
)

increment <- 10

beta <- coef(model_quasi)[covariates]

se <- sqrt(
  diag(vcov(model_quasi))
)[covariates]

# Normal-based Wald confidence intervals

z_critical <- qt(
  0.975,
  df = df.residual(model_quasi)
)

RR_results <- data.frame(
  Variable = covariates,
  Increment = increment,
  Beta = as.numeric(beta),
  SE = as.numeric(se),
  RR = as.numeric(exp(increment * beta)),
  Lower95 = as.numeric(
    exp(increment * (beta - z_critical * se))
  ),
  Upper95 = as.numeric(
    exp(increment * (beta + z_critical * se))
  ),
  P_value = as.numeric(
    summary(model_quasi)$coefficients[
      covariates, 4
    ]
  )
)

print(RR_results)

write.csv(
  RR_results,
  "output/QuasiPoisson_relative_risks.csv",
  row.names = FALSE
)


# 9. Assess residual spatial autocorrelation -----------------

# Pearson residuals from the Quasi-Poisson model

res_quasi <- residuals(
  model_quasi,
  type = "pearson"
)

# Scale residuals using the estimated dispersion

res_quasi_scaled <- res_quasi /
  sqrt(dispersion_quasi)

# Moran's I for Poisson residuals

moran_poisson <- moran.test(
  res_poisson,
  W.list,
  randomisation = TRUE,
  alternative = "two.sided"
)

print(moran_poisson)

# Moran's I for Quasi-Poisson residuals

moran_quasi <- moran.test(
  res_quasi_scaled,
  W.list,
  randomisation = TRUE,
  alternative = "two.sided"
)

print(moran_quasi)


# 10. Summarise residual Moran's I ----------------------------

extract_moran <- function(test, model_name) {
  
  data.frame(
    Model = model_name,
    Moran_I = unname(test$estimate[1]),
    Expected_I = unname(test$estimate[2]),
    Variance = unname(test$estimate[3]),
    Z_score = unname(test$statistic),
    P_value = test$p.value
  )
  
}

residual_moran_results <- rbind(
  extract_moran(moran_poisson, "Poisson"),
  extract_moran(moran_quasi, "Quasi-Poisson")
)

print(residual_moran_results)

write.csv(
  residual_moran_results,
  "output/Residual_Moran_I_preliminary.csv",
  row.names = FALSE
)


# 11. Moran scatterplot of Quasi-Poisson residuals ------------

png(
  filename = "figures/Moran_scatterplot_QuasiPoisson.png",
  width = 6,
  height = 6,
  units = "in",
  res = 300
)

moran.plot(
  res_quasi_scaled,
  W.list,
  labels = sp.dat$Province,
  xlab = "Scaled Pearson residuals",
  ylab = "Spatially lagged residuals",
  main = "Moran scatterplot: Quasi-Poisson residuals",
  pch = 19,
  col = "steelblue"
)

dev.off()


# 12. Save provincial residuals -------------------------------

residual_results <- data.frame(
  Code = sp.dat$Code,
  Province = sp.dat$Province,
  Observed = sp.dat$Y,
  Expected = sp.dat$E,
  Fitted_Poisson = fitted(model_poisson),
  Fitted_QuasiPoisson = fitted(model_quasi),
  Pearson_Poisson = res_poisson,
  Pearson_QuasiPoisson = res_quasi,
  Scaled_Pearson_QuasiPoisson = res_quasi_scaled
)

write.csv(
  residual_results,
  "output/Preliminary_model_residuals.csv",
  row.names = FALSE
)


# 13. Save model objects and results --------------------------

saveRDS(
  list(
    model_poisson = model_poisson,
    model_quasi = model_quasi,
    dispersion_quasi = dispersion_quasi,
    overdispersion_results = overdispersion_results,
    RR_results = RR_results,
    residual_moran_results = residual_moran_results,
    residual_results = residual_results
  ),
  "output/Preliminary_models.rds"
)


# 14. Completion message -------------------------------------

cat(
  "\nPreliminary regression analysis completed successfully.\n"
)

# End of script
