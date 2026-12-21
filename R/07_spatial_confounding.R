
# ============================================================
# Bayesian Spatial Modelling of Lung Cancer Mortality Risk
# in Thailand
#
# Supplementary Materials
# Author: Kamol Sanittham et al.
#
# Script: 07_spatial_confounding.R
# Purpose: Assess potential spatial confounding between
#          covariates and spatial random effects
# ============================================================


# 1. Load required packages -----------------------------------

library(CARBayes)
library(coda)

dir.create("output", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)


# 2. Load spatial data and posterior samples ------------------

spatial_objects <- readRDS(
  "data/spatial_objects.rds"
)

model <- readRDS(
  "output/Leroux_CAR_model.rds"
)

posterior_samples <- readRDS(
  "output/Leroux_CAR_posterior_samples.rds"
)

model_settings <- readRDS(
  "output/Leroux_CAR_model_settings.rds"
)

sp.dat <- spatial_objects$sp.dat

beta_post <- as.matrix(posterior_samples$beta)

phi_post <- as.matrix(posterior_samples$phi)

n <- nrow(sp.dat)

S <- nrow(phi_post)

cat("Number of provinces:", n, "\n")
cat("Number of posterior draws:", S, "\n")
cat("MCMC seed:", model_settings$Seed, "\n")


# 3. Validate data and posterior samples ----------------------

stopifnot(
  n == 77,
  S == 10000,
  ncol(phi_post) == n,
  nrow(beta_post) == S,
  ncol(beta_post) == 5,
  identical(
    sp.dat$Code,
    posterior_samples$Code
  ),
  identical(
    sp.dat$Code,
    colnames(phi_post)
  ),
  all(is.finite(phi_post)),
  all(is.finite(beta_post)),
  model_settings$Seed == 1
)

# Verify consistency between the saved model
# and extracted posterior samples.

for (nm in c("beta", "phi", "rho", "tau2", "fitted")) {
  
  stopifnot(
    identical(
      dim(as.matrix(posterior_samples[[nm]])),
      dim(as.matrix(model$samples[[nm]]))
    ),
    isTRUE(
      all.equal(
        as.numeric(posterior_samples[[nm]]),
        as.numeric(model$samples[[nm]]),
        tolerance = 0
      )
    )
  )
  
}

colnames(beta_post) <- c(
  "(Intercept)",
  "Alcohol",
  "Smoke",
  "Poverty",
  "PM25"
)


# 4. Define explanatory variables -----------------------------

covariates <- c(
  "Alcohol",
  "Smoke",
  "Poverty",
  "PM25"
)

X_cov <- as.matrix(
  sp.dat[, covariates]
)

stopifnot(
  all(is.finite(X_cov)),
  all(apply(X_cov, 2, sd) > 0),
  all(apply(phi_post, 1, sd) > 0)
)


# ============================================================
# PART A: POSTERIOR MEAN SPATIAL RANDOM EFFECTS
# ============================================================


# 5. Calculate posterior mean spatial random effects ---------

phi_mean <- colMeans(phi_post)

phi_median <- apply(
  phi_post,
  2,
  median
)

phi_lower <- apply(
  phi_post,
  2,
  quantile,
  probs = 0.025
)

phi_upper <- apply(
  phi_post,
  2,
  quantile,
  probs = 0.975
)

phi_sd <- apply(
  phi_post,
  2,
  sd
)

summary(phi_mean)


# 6. Save province-level spatial random effects ---------------

phi_results <- data.frame(
  Code = sp.dat$Code,
  Province = sp.dat$Province,
  Mean_phi = phi_mean,
  Median_phi = phi_median,
  SD_phi = phi_sd,
  Lower95 = phi_lower,
  Upper95 = phi_upper
)

write.csv(
  phi_results,
  "output/Spatial_random_effects.csv",
  row.names = FALSE
)


# ============================================================
# PART B: PEARSON AND SPEARMAN CORRELATIONS
# ============================================================


# 7. Pearson correlations -------------------------------------

pearson_cor <- sapply(
  covariates,
  function(v) {
    
    cor(
      sp.dat[[v]],
      phi_mean,
      method = "pearson"
    )
    
  }
)

print(pearson_cor)


# 8. Spearman correlations ------------------------------------

spearman_cor <- sapply(
  covariates,
  function(v) {
    
    cor(
      sp.dat[[v]],
      phi_mean,
      method = "spearman"
    )
    
  }
)

print(spearman_cor)


# 9. Summarise correlation results ----------------------------

correlation_results <- data.frame(
  Variable = covariates,
  Pearson = as.numeric(pearson_cor),
  Spearman = as.numeric(spearman_cor)
)

print(correlation_results)

write.csv(
  correlation_results,
  "output/Spatial_confounding_correlations.csv",
  row.names = FALSE
)


# 10. Scatterplots of covariates and spatial effects -----------

axis_labels <- c(
  Alcohol = "Alcohol consumption (%)",
  Smoke = "Smoking prevalence (%)",
  Poverty = "Poverty proportion (%)",
  PM25 = expression(
    PM[2.5] ~ (mu*g/m^3)
  )
)

png(
  filename = "figures/Spatial_confounding_scatterplots.png",
  width = 10,
  height = 8,
  units = "in",
  res = 300
)

par(
  mfrow = c(2, 2),
  mar = c(4.5, 4.5, 3, 1)
)

for (v in covariates) {
  
  x <- sp.dat[[v]]
  
  plot(
    x,
    phi_mean,
    pch = 19,
    cex = 0.9,
    col = adjustcolor(
      "steelblue",
      alpha.f = 0.7
    ),
    main = paste(v, "and spatial effects"),
    xlab = axis_labels[[v]],
    ylab = "Posterior mean spatial effect"
  )
  
  abline(
    lm(phi_mean ~ x),
    col = "firebrick",
    lwd = 2
  )
  
  abline(
    h = 0,
    col = "grey50",
    lty = 2
  )
  
  legend(
    "topright",
    legend = c(
      paste0(
        "Pearson r = ",
        round(pearson_cor[v], 3)
      ),
      paste0(
        "Spearman r = ",
        round(spearman_cor[v], 3)
      )
    ),
    bty = "n",
    cex = 0.85
  )
  
}

dev.off()


# ============================================================
# PART C: POSTERIOR CORRELATION ANALYSIS
# ============================================================


# 11. Calculate correlations for each posterior draw -----------

# Each row of phi_post represents one posterior draw.
# Each column represents one province.

posterior_cor <- sapply(
  covariates,
  function(v) {
    
    x <- sp.dat[[v]]
    
    apply(
      phi_post,
      1,
      function(phi_s) {
        
        cor(
          x,
          phi_s,
          method = "pearson"
        )
        
      }
    )
    
  }
)

colnames(posterior_cor) <- covariates

stopifnot(
  nrow(posterior_cor) == S,
  ncol(posterior_cor) == length(covariates),
  all(is.finite(posterior_cor)),
  all(abs(posterior_cor) <= 1 + 1e-12)
)


# 12. Summarise posterior correlation distributions -----------

posterior_cor_results <- data.frame(
  Variable = covariates,
  
  Mean = colMeans(posterior_cor),
  
  Median = apply(
    posterior_cor,
    2,
    median
  ),
  
  SD = apply(
    posterior_cor,
    2,
    sd
  ),
  
  Lower95 = apply(
    posterior_cor,
    2,
    quantile,
    probs = 0.025
  ),
  
  Upper95 = apply(
    posterior_cor,
    2,
    quantile,
    probs = 0.975
  ),
  
  Prob_positive = colMeans(
    posterior_cor > 0
  ),
  
  Prob_negative = colMeans(
    posterior_cor < 0
  )
)

posterior_cor_results$Includes_zero <-
  posterior_cor_results$Lower95 <= 0 &
  posterior_cor_results$Upper95 >= 0

print(posterior_cor_results)

write.csv(
  posterior_cor_results,
  "output/Spatial_confounding_posterior_correlations.csv",
  row.names = FALSE
)


# 13. Save posterior correlation draws ------------------------

posterior_cor_draws <- data.frame(
  Draw = seq_len(S),
  posterior_cor
)

write.csv(
  posterior_cor_draws,
  "output/Spatial_confounding_posterior_draws.csv",
  row.names = FALSE
)


# 14. Posterior density plots ---------------------------------

png(
  filename = "figures/Spatial_confounding_posterior_density.png",
  width = 10,
  height = 8,
  units = "in",
  res = 300
)

par(
  mfrow = c(2, 2),
  mar = c(4.5, 4.5, 3, 1)
)

for (j in seq_along(covariates)) {
  
  v <- covariates[j]
  
  x <- posterior_cor[, j]
  
  d <- density(x)
  
  plot(
    d,
    main = paste("Posterior correlation:", v),
    xlab = "Pearson correlation coefficient",
    ylab = "Posterior density",
    xlim = c(-1, 1),
    lwd = 2,
    col = "steelblue"
  )
  
  polygon(
    c(d$x, rev(d$x)),
    c(d$y, rep(0, length(d$x))),
    col = adjustcolor(
      "steelblue",
      alpha.f = 0.2
    ),
    border = NA
  )
  
  lines(
    d,
    col = "steelblue",
    lwd = 2
  )
  
  # Reference line at zero
  
  abline(
    v = 0,
    col = "grey40",
    lty = 2,
    lwd = 2
  )
  
  # Posterior mean
  
  abline(
    v = posterior_cor_results$Mean[j],
    col = "firebrick",
    lwd = 2
  )
  
  # Equal-tailed 95% credible interval
  
  abline(
    v = c(
      posterior_cor_results$Lower95[j],
      posterior_cor_results$Upper95[j]
    ),
    col = "steelblue4",
    lty = 3,
    lwd = 2
  )
  
  legend(
    "topright",
    legend = c(
      paste0(
        "Mean = ",
        round(
          posterior_cor_results$Mean[j],
          3
        )
      ),
      paste0(
        "95% CrI: (",
        round(
          posterior_cor_results$Lower95[j],
          3
        ),
        ", ",
        round(
          posterior_cor_results$Upper95[j],
          3
        ),
        ")"
      )
    ),
    bty = "n",
    cex = 0.8
  )
  
}

dev.off()


# 15. Forest plot of posterior correlations --------------------

plot_order <- rev(
  seq_along(covariates)
)

plot_data <- posterior_cor_results[
  plot_order,
]

png(
  filename = "figures/Spatial_confounding_forestplot.png",
  width = 8,
  height = 4.5,
  units = "in",
  res = 300
)

par(
  mar = c(5, 7, 3, 2)
)

plot(
  plot_data$Mean,
  seq_len(nrow(plot_data)),
  xlim = c(-1, 1),
  ylim = c(0.5, 4.5),
  pch = 19,
  cex = 1.4,
  col = "steelblue4",
  yaxt = "n",
  ylab = "",
  xlab = "Posterior correlation coefficient",
  main = "Covariates and spatial random effects"
)

axis(
  side = 2,
  at = seq_len(nrow(plot_data)),
  labels = plot_data$Variable,
  las = 1
)

abline(
  v = 0,
  col = "grey50",
  lty = 2,
  lwd = 2
)

segments(
  x0 = plot_data$Lower95,
  y0 = seq_len(nrow(plot_data)),
  x1 = plot_data$Upper95,
  y1 = seq_len(nrow(plot_data)),
  col = "steelblue4",
  lwd = 2
)

points(
  plot_data$Mean,
  seq_len(nrow(plot_data)),
  pch = 19,
  cex = 1.4,
  col = "steelblue4"
)

dev.off()


# ============================================================
# PART D: REGRESSION COEFFICIENT COMPARISON
# ============================================================


# 16. Load the preliminary regression model -------------------

preliminary_models <- readRDS(
  "output/Preliminary_models.rds"
)

model_quasi <- preliminary_models$model_quasi

stopifnot(
  all(covariates %in% names(coef(model_quasi)))
)


# 17. Extract quasi-Poisson regression coefficients -----------

quasi_summary <- summary(
  model_quasi
)$coefficients

quasi_beta <- quasi_summary[
  covariates,
  "Estimate"
]

quasi_se <- quasi_summary[
  covariates,
  "Std. Error"
]

# Use the t distribution for quasi-Poisson confidence
# intervals because the dispersion parameter is estimated.

t_critical <- qt(
  0.975,
  df = df.residual(model_quasi)
)

quasi_lower <- quasi_beta -
  t_critical * quasi_se

quasi_upper <- quasi_beta +
  t_critical * quasi_se


# 18. Extract Bayesian CAR regression coefficients ------------

car_beta <- colMeans(
  beta_post[, covariates, drop = FALSE]
)

car_lower <- apply(
  beta_post[, covariates, drop = FALSE],
  2,
  quantile,
  probs = 0.025
)

car_upper <- apply(
  beta_post[, covariates, drop = FALSE],
  2,
  quantile,
  probs = 0.975
)


# 19. Compare regression coefficients -------------------------

coefficient_comparison <- data.frame(
  Variable = covariates,
  
  QuasiPoisson_beta = as.numeric(
    quasi_beta
  ),
  
  QuasiPoisson_Lower95 = as.numeric(
    quasi_lower
  ),
  
  QuasiPoisson_Upper95 = as.numeric(
    quasi_upper
  ),
  
  CAR_beta = as.numeric(
    car_beta
  ),
  
  CAR_Lower95 = as.numeric(
    car_lower
  ),
  
  CAR_Upper95 = as.numeric(
    car_upper
  ),
  
  Difference = as.numeric(
    car_beta - quasi_beta
  )
)

print(coefficient_comparison)

write.csv(
  coefficient_comparison,
  "output/Spatial_confounding_coefficient_comparison.csv",
  row.names = FALSE
)


# 20. Calculate PM2.5 coefficient attenuation ------------------

# Percentage reduction in the PM2.5 coefficient magnitude.
# Both estimates are positive in the current analysis.

PM25_attenuation <- 100 * (
  1 - abs(car_beta["PM25"]) /
    abs(quasi_beta["PM25"])
)

cat(
  "PM2.5 coefficient attenuation:",
  round(PM25_attenuation, 2),
  "%\n"
)

attenuation_results <- data.frame(
  Variable = "PM25",
  QuasiPoisson_beta = unname(
    quasi_beta["PM25"]
  ),
  CAR_beta = unname(
    car_beta["PM25"]
  ),
  Attenuation_percent = unname(
    PM25_attenuation
  )
)

write.csv(
  attenuation_results,
  "output/PM25_coefficient_attenuation.csv",
  row.names = FALSE
)


# 21. Forest plot of regression coefficients -------------------

# Coefficients are multiplied by 10 to represent
# a 10-unit increase in each covariate.

comparison_plot <- coefficient_comparison[
  rev(seq_len(nrow(coefficient_comparison))),
]

y <- seq_len(nrow(comparison_plot))

x_limits <- 10 * range(
  comparison_plot$QuasiPoisson_Lower95,
  comparison_plot$QuasiPoisson_Upper95,
  comparison_plot$CAR_Lower95,
  comparison_plot$CAR_Upper95,
  0
)

png(
  filename = "figures/Spatial_confounding_beta_comparison.png",
  width = 9,
  height = 5.5,
  units = "in",
  res = 300
)

par(
  mar = c(5, 7, 3, 2)
)

plot(
  NA,
  xlim = x_limits,
  ylim = c(0.5, 4.8),
  yaxt = "n",
  ylab = "",
  xlab = "Log relative risk per 10-unit increase",
  main = "Regression coefficient comparison"
)

axis(
  side = 2,
  at = y,
  labels = comparison_plot$Variable,
  las = 1
)

abline(
  v = 0,
  col = "grey50",
  lty = 2
)

# Quasi-Poisson estimates and 95% confidence intervals

segments(
  10 * comparison_plot$QuasiPoisson_Lower95,
  y + 0.12,
  10 * comparison_plot$QuasiPoisson_Upper95,
  y + 0.12,
  col = "firebrick",
  lwd = 2
)

points(
  10 * comparison_plot$QuasiPoisson_beta,
  y + 0.12,
  pch = 17,
  col = "firebrick",
  cex = 1.2
)

# Bayesian CAR estimates and 95% credible intervals

segments(
  10 * comparison_plot$CAR_Lower95,
  y - 0.12,
  10 * comparison_plot$CAR_Upper95,
  y - 0.12,
  col = "steelblue4",
  lwd = 2
)

points(
  10 * comparison_plot$CAR_beta,
  y - 0.12,
  pch = 19,
  col = "steelblue4",
  cex = 1.2
)

legend(
  "topright",
  legend = c(
    "Quasi-Poisson (95% CI)",
    "Leroux CAR (95% CrI)"
  ),
  col = c("firebrick", "steelblue4"),
  pch = c(17, 19),
  bty = "n",
  cex = 0.85
)

dev.off()


# ============================================================
# PART E: SUMMARY AND EXPORT
# ============================================================


# 22. Combine spatial confounding results ---------------------

spatial_confounding_summary <- data.frame(
  Variable = covariates,
  
  Pearson = as.numeric(pearson_cor),
  
  Spearman = as.numeric(spearman_cor),
  
  Posterior_mean_correlation =
    posterior_cor_results$Mean,
  
  Posterior_median_correlation =
    posterior_cor_results$Median,
  
  Lower95 =
    posterior_cor_results$Lower95,
  
  Upper95 =
    posterior_cor_results$Upper95,
  
  Prob_positive =
    posterior_cor_results$Prob_positive,
  
  Prob_negative =
    posterior_cor_results$Prob_negative,
  
  Includes_zero =
    posterior_cor_results$Includes_zero
)

print(spatial_confounding_summary)

write.csv(
  spatial_confounding_summary,
  "output/Spatial_confounding_summary.csv",
  row.names = FALSE
)


# 23. Save all spatial confounding results ---------------------

saveRDS(
  list(
    phi_results = phi_results,
    correlation_results = correlation_results,
    posterior_cor = posterior_cor,
    posterior_cor_results = posterior_cor_results,
    coefficient_comparison = coefficient_comparison,
    attenuation_results = attenuation_results,
    spatial_confounding_summary =
      spatial_confounding_summary,
    MCMC_seed = model_settings$Seed
  ),
  "output/Spatial_confounding_results.rds"
)


# 24. Completion message -------------------------------------

cat(
  "\nSpatial confounding analysis",
  "completed successfully.\n"
)

# End of script
