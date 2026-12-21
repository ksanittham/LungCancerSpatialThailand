
# ============================================================
# Bayesian Spatial Modelling of Lung Cancer Mortality Risk
# in Thailand
#
# Supplementary Materials
# Author: Kamol Sanittham et al.
#
# Script: 06_model_diagnostics.R
# Purpose: Assess MCMC convergence and model adequacy
# ============================================================


# 1. Load required packages -----------------------------------

library(CARBayes)
library(coda)
library(spdep)

dir.create("output", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)


# 2. Load spatial objects and fitted model --------------------

spatial_objects <- readRDS(
  "data/spatial_objects.rds"
)

model <- readRDS(
  "output/Leroux_CAR_model.rds"
)

posterior_samples <- readRDS(
  "output/Leroux_CAR_posterior_samples.rds"
)

sp.dat <- spatial_objects$sp.dat
W.mat  <- spatial_objects$W.mat
W.list <- spatial_objects$W.list

Y <- sp.dat$Y
E <- sp.dat$E

n <- nrow(sp.dat)


# 3. Extract posterior samples -------------------------------

beta_post <- posterior_samples$beta
phi_post  <- posterior_samples$phi
rho_post  <- posterior_samples$rho
tau2_post <- posterior_samples$tau2
mu_post   <- posterior_samples$fitted

S <- nrow(beta_post)

stopifnot(
  n == 77,
  S == 10000,
  ncol(beta_post) == 5,
  ncol(phi_post) == n,
  ncol(mu_post) == n,
  nrow(phi_post) == S,
  nrow(mu_post) == S,
  nrow(rho_post) == S,
  nrow(tau2_post) == S,
  identical(sp.dat$Code, posterior_samples$Code),
  identical(sp.dat$Code, colnames(mu_post)),
  identical(sp.dat$Code, colnames(phi_post)),
  identical(sp.dat$Code, rownames(W.mat)),
  identical(sp.dat$Code, colnames(W.mat)),
  identical(
    sp.dat$Code,
    attr(W.list$neighbours, "region.id")
  ),
  all(is.finite(mu_post)),
  all(mu_post > 0)
)

cat("Number of provinces:", n, "\n")
cat("Number of posterior draws:", S, "\n")


# ============================================================
# PART A: MCMC DIAGNOSTICS
# ============================================================


# 4. Combine main model parameters ----------------------------

main_post <- cbind(
  beta_post,
  rho_post,
  tau2_post
)

colnames(main_post) <- c(
  "(Intercept)",
  "Alcohol",
  "Smoke",
  "Poverty",
  "PM25",
  "rho",
  "tau2"
)

main_mcmc <- as.mcmc(main_post)

phi_mcmc <- as.mcmc(phi_post)


# 5. Effective sample size ------------------------------------

ess_main <- effectiveSize(main_mcmc)

ess_phi <- effectiveSize(phi_mcmc)

print(ess_main)

print(summary(ess_phi))


# 6. Geweke convergence diagnostics --------------------------

geweke_main <- geweke.diag(
  main_mcmc,
  frac1 = 0.1,
  frac2 = 0.5
)$z

geweke_phi <- geweke.diag(
  phi_mcmc,
  frac1 = 0.1,
  frac2 = 0.5
)$z

print(geweke_main)

print(summary(geweke_phi))


# 7. Monte Carlo standard errors -----------------------------

posterior_mean <- colMeans(main_post)

posterior_sd <- apply(main_post, 2, sd)

mcse_main <- posterior_sd / sqrt(ess_main)

relative_mcse <- mcse_main / posterior_sd


# 8. Summarise main parameter diagnostics --------------------

main_diagnostics <- data.frame(
  Parameter = colnames(main_post),
  Posterior_mean = as.numeric(posterior_mean),
  Posterior_SD = as.numeric(posterior_sd),
  ESS = as.numeric(ess_main),
  ESS_percent = as.numeric(100 * ess_main / S),
  Geweke_Z = as.numeric(geweke_main),
  Geweke_flag = abs(as.numeric(geweke_main)) > 1.96,
  MCSE = as.numeric(mcse_main),
  Relative_MCSE = as.numeric(relative_mcse)
)

print(main_diagnostics)

write.csv(
  main_diagnostics,
  "output/MCMC_main_parameter_diagnostics.csv",
  row.names = FALSE
)


# 9. Summarise spatial random effect diagnostics --------------

phi_sd <- apply(phi_post, 2, sd)

phi_mcse <- phi_sd / sqrt(ess_phi)

phi_diagnostics <- data.frame(
  Code = sp.dat$Code,
  Province = sp.dat$Province,
  Posterior_mean = colMeans(phi_post),
  Posterior_SD = phi_sd,
  ESS = as.numeric(ess_phi),
  Geweke_Z = as.numeric(geweke_phi),
  Geweke_flag = abs(as.numeric(geweke_phi)) > 1.96,
  MCSE = as.numeric(phi_mcse)
)

write.csv(
  phi_diagnostics,
  "output/MCMC_spatial_effect_diagnostics.csv",
  row.names = FALSE
)

cat(
  "Number of main parameters flagged by Geweke:",
  sum(main_diagnostics$Geweke_flag),
  "out of", ncol(main_post), "\n"
)

cat(
  "Number of spatial effects flagged by Geweke:",
  sum(phi_diagnostics$Geweke_flag),
  "out of", n, "\n"
)

print(
  phi_diagnostics[
    phi_diagnostics$Geweke_flag,
    c("Province", "ESS", "Geweke_Z")
  ]
)


# 10. Compare posterior means across chain segments -----------

chain_segments <- split(
  seq_len(S),
  cut(
    seq_len(S),
    breaks = 4,
    labels = FALSE
  )
)

segment_means <- sapply(
  chain_segments,
  function(index) {
    colMeans(main_post[index, , drop = FALSE])
  }
)

colnames(segment_means) <- paste0(
  "Segment_", 1:4
)

segment_range <- apply(
  segment_means,
  1,
  function(x) diff(range(x))
)

segment_results <- data.frame(
  Parameter = rownames(segment_means),
  segment_means,
  Posterior_SD = as.numeric(posterior_sd),
  Segment_range = as.numeric(segment_range),
  Standardised_range = as.numeric(
    segment_range / posterior_sd
  )
)

print(segment_results)

write.csv(
  segment_results,
  "output/MCMC_segment_means.csv",
  row.names = FALSE
)


# 11. Trace and posterior density plots -----------------------

# Include seven main parameters and one representative
# spatial random effect.

plot_post <- cbind(
  main_post,
  phi_post[, 1]
)

colnames(plot_post)[8] <- paste0(
  "phi: ", sp.dat$Province[1]
)

png(
  filename = "figures/MCMC_trace_density.png",
  width = 10,
  height = 18,
  units = "in",
  res = 300
)

par(
  mfrow = c(8, 2),
  mar = c(3.5, 4, 2.5, 1)
)

for (j in seq_len(ncol(plot_post))) {
  
  x <- plot_post[, j]
  parameter <- colnames(plot_post)[j]
  
  # Trace plot
  
  plot(
    x,
    type = "l",
    col = "steelblue",
    main = paste("Trace:", parameter),
    xlab = "Retained iteration",
    ylab = "Parameter value"
  )
  
  abline(
    h = mean(x),
    col = "red",
    lty = 2
  )
  
  # Posterior density plot
  
  plot(
    density(x),
    col = "steelblue",
    lwd = 2,
    main = paste("Density:", parameter),
    xlab = "Parameter value"
  )
  
}

dev.off()


# 12. Autocorrelation plots -----------------------------------

png(
  filename = "figures/MCMC_autocorrelation.png",
  width = 12,
  height = 8,
  units = "in",
  res = 300
)

par(
  mfrow = c(3, 3),
  mar = c(4, 4, 3, 1)
)

for (j in seq_len(ncol(plot_post))) {
  
  acf(
    plot_post[, j],
    lag.max = 50,
    main = paste(
      "ACF:", colnames(plot_post)[j]
    )
  )
  
}

plot.new()

dev.off()


# 13. Additional plots for flagged spatial effects ------------

flagged_indices <- which(
  phi_diagnostics$Geweke_flag
)

if (length(flagged_indices) > 0) {
  
  pdf(
    file = "figures/MCMC_flagged_spatial_effects.pdf",
    width = 12,
    height = 4
  )
  
  par(
    mfrow = c(1, 3),
    mar = c(4, 4, 3, 1)
  )
  
  for (j in flagged_indices) {
    
    x <- phi_post[, j]
    province <- sp.dat$Province[j]
    
    plot(
      x,
      type = "l",
      col = "steelblue",
      main = paste("Trace:", province),
      xlab = "Retained iteration",
      ylab = "Spatial random effect"
    )
    
    plot(
      density(x),
      col = "steelblue",
      lwd = 2,
      main = paste("Density:", province),
      xlab = "Spatial random effect"
    )
    
    acf(
      x,
      lag.max = 50,
      main = paste("ACF:", province)
    )
    
  }
  
  dev.off()
  
}


# ============================================================
# PART B: RESIDUAL SPATIAL AUTOCORRELATION
# ============================================================


# 14. Calculate posterior mean fitted values ------------------

mu_hat <- colMeans(mu_post)

stopifnot(all(mu_hat > 0))


# 15. Calculate Pearson residuals -----------------------------

res_car <- (Y - mu_hat) / sqrt(mu_hat)

names(res_car) <- sp.dat$Code

summary(res_car)


# 16. Global Moran's I for CAR residuals -----------------------

# Row-standardised spatial weights are used for consistency
# with the exploratory and preliminary model analyses.

moran_car <- moran.test(
  res_car,
  W.list,
  randomisation = TRUE,
  alternative = "two.sided"
)

print(moran_car)

residual_moran_car <- data.frame(
  Model = "Leroux CAR",
  Moran_I = unname(moran_car$estimate[1]),
  Expected_I = unname(moran_car$estimate[2]),
  Variance = unname(moran_car$estimate[3]),
  Z_score = unname(moran_car$statistic),
  P_value = moran_car$p.value
)

print(residual_moran_car)

write.csv(
  residual_moran_car,
  "output/Residual_Moran_I_Leroux_CAR.csv",
  row.names = FALSE
)


# 17. Sensitivity to spatial weight standardisation -----------

W.list.B <- nb2listw(
  spatial_objects$W.nn,
  style = "B"
)

moran_car_binary <- moran.test(
  res_car,
  W.list.B,
  randomisation = TRUE,
  alternative = "two.sided"
)

residual_weight_comparison <- data.frame(
  Weight_style = c("W", "B"),
  Moran_I = c(
    unname(moran_car$estimate[1]),
    unname(moran_car_binary$estimate[1])
  ),
  Z_score = c(
    unname(moran_car$statistic),
    unname(moran_car_binary$statistic)
  ),
  P_value = c(
    moran_car$p.value,
    moran_car_binary$p.value
  )
)

print(residual_weight_comparison)

write.csv(
  residual_weight_comparison,
  "output/Residual_Moran_weight_comparison.csv",
  row.names = FALSE
)


# 18. Compare residual Moran's I across models ----------------

preliminary_results <- read.csv(
  "output/Residual_Moran_I_preliminary.csv"
)

residual_moran_comparison <- rbind(
  preliminary_results,
  residual_moran_car
)

print(residual_moran_comparison)

write.csv(
  residual_moran_comparison,
  "output/Residual_Moran_I_model_comparison.csv",
  row.names = FALSE
)


# 19. Moran scatterplot of CAR residuals ----------------------

png(
  filename = "figures/Moran_scatterplot_Leroux_CAR.png",
  width = 6,
  height = 6,
  units = "in",
  res = 300
)

moran.plot(
  res_car,
  W.list,
  labels = sp.dat$Province,
  xlab = "Pearson residuals",
  ylab = "Spatially lagged residuals",
  main = "Moran scatterplot: Leroux CAR residuals",
  pch = 19,
  col = "steelblue"
)

dev.off()


# 20. Save provincial residuals -------------------------------

car_residual_results <- data.frame(
  Code = sp.dat$Code,
  Province = sp.dat$Province,
  Observed = Y,
  Expected = E,
  Posterior_mean_fitted = mu_hat,
  Pearson_residual = res_car
)

write.csv(
  car_residual_results,
  "output/Leroux_CAR_residuals.csv",
  row.names = FALSE
)


# ============================================================
# PART C: POSTERIOR PREDICTIVE CHECKS
# ============================================================


# 21. Generate replicated observations ------------------------

# Use a fixed seed for reproducible posterior predictive
# simulations. This seed is independent of the MCMC seed.

ppc_seed <- 1

set.seed(ppc_seed)

# Observed counts repeated for each posterior draw

Y_obs <- matrix(
  rep(Y, each = S),
  nrow = S,
  ncol = n
)

# Replicated counts conditional on posterior fitted means

Y_rep <- matrix(
  rpois(
    S * n,
    lambda = as.vector(mu_post)
  ),
  nrow = S,
  ncol = n
)

stopifnot(
  identical(dim(Y_obs), dim(mu_post)),
  identical(dim(Y_rep), dim(mu_post))
)


# 22. Calculate posterior Pearson residuals -------------------

res_obs_post <- (Y_obs - mu_post) / sqrt(mu_post)

res_rep_post <- (Y_rep - mu_post) / sqrt(mu_post)


# 23. PPC: Pearson discrepancy statistic ---------------------

T_obs <- rowSums(res_obs_post^2)

T_rep <- rowSums(res_rep_post^2)

p_B_overdispersion <- mean(T_rep >= T_obs)

ppc_overdispersion <- data.frame(
  Mean_T_obs = mean(T_obs),
  Mean_T_rep = mean(T_rep),
  Median_T_obs = median(T_obs),
  Median_T_rep = median(T_rep),
  Bayesian_p_value = p_B_overdispersion
)

print(ppc_overdispersion)

write.csv(
  ppc_overdispersion,
  "output/PPC_overdispersion_results.csv",
  row.names = FALSE
)


# 24. Plot posterior predictive Pearson discrepancies --------

png(
  filename = "figures/PPC_overdispersion.png",
  width = 10,
  height = 5,
  units = "in",
  res = 300
)

par(
  mfrow = c(1, 2),
  mar = c(4.5, 4.5, 3, 1)
)

# Observed and replicated discrepancy distributions

density_obs <- density(T_obs)
density_rep <- density(T_rep)

plot(
  density_obs,
  col = "steelblue",
  lwd = 2,
  xlim = range(density_obs$x, density_rep$x),
  ylim = c(
    0,
    max(density_obs$y, density_rep$y)
  ),
  main = "Posterior predictive distributions",
  xlab = "Pearson discrepancy statistic",
  ylab = "Density"
)

lines(
  density_rep,
  col = "firebrick",
  lwd = 2,
  lty = 2
)

legend(
  "topright",
  legend = c("Observed", "Replicated"),
  col = c("steelblue", "firebrick"),
  lty = c(1, 2),
  lwd = 2,
  bty = "n"
)

# Paired discrepancy comparison

plot(
  T_obs,
  T_rep,
  pch = 16,
  cex = 0.5,
  col = adjustcolor("steelblue", alpha.f = 0.3),
  xlim = range(T_obs, T_rep),
  ylim = range(T_obs, T_rep),
  main = paste0(
    "Bayesian p-value = ",
    round(p_B_overdispersion, 4)
  ),
  xlab = "Observed discrepancy",
  ylab = "Replicated discrepancy",
  asp = 1
)

abline(
  a = 0,
  b = 1,
  col = "red",
  lwd = 2,
  lty = 2
)

dev.off()


# 25. Define Global Moran's I function ------------------------

# Binary symmetric spatial weights are retained for
# consistency with the original spatial PPC analysis.

moran_I <- function(r, W) {
  
  z <- r - mean(r)
  
  denominator <- sum(z^2)
  
  if (denominator == 0) {
    return(NA_real_)
  }
  
  numerator <- sum(
    z * as.numeric(W %*% z)
  )
  
  length(z) / sum(W) *
    numerator / denominator
  
}


# 26. PPC: Spatial autocorrelation ----------------------------

I_obs <- apply(
  res_obs_post,
  1,
  moran_I,
  W = W.mat
)

I_rep <- apply(
  res_rep_post,
  1,
  moran_I,
  W = W.mat
)

stopifnot(
  all(is.finite(I_obs)),
  all(is.finite(I_rep))
)


# 27. Calculate posterior predictive tail probabilities -------

p_B_spatial_upper <- mean(
  I_rep >= I_obs
)

p_B_spatial_lower <- mean(
  I_rep <= I_obs
)

p_B_spatial_two_sided <- min(
  1,
  2 * min(
    p_B_spatial_upper,
    p_B_spatial_lower
  )
)

ppc_spatial <- data.frame(
  Mean_I_obs = mean(I_obs),
  Mean_I_rep = mean(I_rep),
  Median_I_obs = median(I_obs),
  Median_I_rep = median(I_rep),
  P_upper = p_B_spatial_upper,
  P_lower = p_B_spatial_lower,
  P_two_sided = p_B_spatial_two_sided
)

print(ppc_spatial)

write.csv(
  ppc_spatial,
  "output/PPC_spatial_results.csv",
  row.names = FALSE
)


# 28. Plot posterior predictive Moran's I ---------------------

png(
  filename = "figures/PPC_spatial_autocorrelation.png",
  width = 10,
  height = 5,
  units = "in",
  res = 300
)

par(
  mfrow = c(1, 2),
  mar = c(4.5, 4.5, 3, 1)
)

density_I_obs <- density(I_obs)
density_I_rep <- density(I_rep)

plot(
  density_I_obs,
  col = "steelblue",
  lwd = 2,
  xlim = range(
    density_I_obs$x,
    density_I_rep$x
  ),
  ylim = c(
    0,
    max(
      density_I_obs$y,
      density_I_rep$y
    )
  ),
  main = "Posterior predictive distributions",
  xlab = "Global Moran's I",
  ylab = "Density"
)

lines(
  density_I_rep,
  col = "firebrick",
  lwd = 2,
  lty = 2
)

legend(
  "topright",
  legend = c("Observed", "Replicated"),
  col = c("steelblue", "firebrick"),
  lty = c(1, 2),
  lwd = 2,
  bty = "n"
)

plot(
  I_obs,
  I_rep,
  pch = 16,
  cex = 0.5,
  col = adjustcolor("steelblue", alpha.f = 0.3),
  xlim = range(I_obs, I_rep),
  ylim = range(I_obs, I_rep),
  main = paste0(
    "Two-sided PPC p-value = ",
    round(p_B_spatial_two_sided, 4)
  ),
  xlab = "Observed Moran's I",
  ylab = "Replicated Moran's I",
  asp = 1
)

abline(
  a = 0,
  b = 1,
  col = "red",
  lwd = 2,
  lty = 2
)

dev.off()


# 29. Save posterior predictive discrepancies -----------------

ppc_draws <- data.frame(
  Draw = seq_len(S),
  T_obs = T_obs,
  T_rep = T_rep,
  I_obs = I_obs,
  I_rep = I_rep
)

write.csv(
  ppc_draws,
  "output/PPC_discrepancy_draws.csv",
  row.names = FALSE
)


# 30. Save all diagnostic results -----------------------------

saveRDS(
  list(
    main_diagnostics = main_diagnostics,
    phi_diagnostics = phi_diagnostics,
    segment_results = segment_results,
    residual_moran_car = residual_moran_car,
    residual_weight_comparison =
      residual_weight_comparison,
    residual_moran_comparison =
      residual_moran_comparison,
    car_residual_results = car_residual_results,
    ppc_overdispersion = ppc_overdispersion,
    ppc_spatial = ppc_spatial,
    ppc_draws = ppc_draws,
    ppc_seed = ppc_seed
  ),
  "output/Leroux_CAR_diagnostics.rds"
)


# 31. Completion message -------------------------------------

cat(
  "\nLeroux CAR model diagnostics",
  "completed successfully.\n"
)

# End of script

