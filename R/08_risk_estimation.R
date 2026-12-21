
# ============================================================
# Bayesian Spatial Modelling of Lung Cancer Mortality Risk
# in Thailand
#
# Supplementary Materials
# Author: Kamol Sanittham et al.
#
# Script: 08_risk_estimation.R
# Purpose: Estimate covariate-specific and province-specific
#          relative risks, exceedance probabilities,
#          and spatial risk classifications
# ============================================================


# 1. Load required packages -----------------------------------

library(CARBayes)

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

beta_post <- as.matrix(
  posterior_samples$beta
)

phi_post <- as.matrix(
  posterior_samples$phi
)

mu_post <- as.matrix(
  posterior_samples$fitted
)

Y <- sp.dat$Y

E <- sp.dat$E

n <- nrow(sp.dat)

S <- nrow(beta_post)

cat("Number of provinces:", n, "\n")
cat("Number of posterior draws:", S, "\n")
cat("MCMC seed:", model_settings$Seed, "\n")


# 3. Validate data and posterior samples ----------------------

stopifnot(
  n == 77,
  S == 10000,
  ncol(beta_post) == 5,
  nrow(phi_post) == S,
  ncol(phi_post) == n,
  nrow(mu_post) == S,
  ncol(mu_post) == n,
  identical(
    sp.dat$Code,
    posterior_samples$Code
  ),
  identical(
    sp.dat$Code,
    colnames(phi_post)
  ),
  identical(
    sp.dat$Code,
    colnames(mu_post)
  ),
  all(is.finite(beta_post)),
  all(is.finite(phi_post)),
  all(is.finite(mu_post)),
  all(is.finite(E)),
  all(E > 0),
  all(mu_post > 0),
  !anyDuplicated(sp.dat$Code),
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


# ============================================================
# PART A: COVARIATE-SPECIFIC RELATIVE RISKS
# ============================================================


# 4. Define covariates and meaningful increments --------------

covariates <- c(
  "Alcohol",
  "Smoke",
  "Poverty",
  "PM25"
)

increments <- c(
  Alcohol = 10,
  Smoke = 10,
  Poverty = 10,
  PM25 = 10
)

increment_units <- c(
  "Percentage points",
  "Percentage points",
  "Percentage points",
  "Micrograms per cubic metre"
)


# 5. Calculate posterior relative risk draws ------------------

beta_cov <- beta_post[
  ,
  covariates,
  drop = FALSE
]

RR_cov <- exp(
  sweep(
    beta_cov,
    MARGIN = 2,
    STATS = increments[covariates],
    FUN = "*"
  )
)

colnames(RR_cov) <- covariates

stopifnot(
  nrow(RR_cov) == S,
  ncol(RR_cov) == length(covariates),
  all(is.finite(RR_cov)),
  all(RR_cov > 0)
)


# 6. Summarise covariate-specific relative risks ---------------

covariate_RR_results <- data.frame(
  
  Variable = covariates,
  
  Increment = as.numeric(
    increments[covariates]
  ),
  
  Unit = increment_units,
  
  Mean_RR = colMeans(RR_cov),
  
  Median_RR = apply(
    RR_cov,
    2,
    median
  ),
  
  SD_RR = apply(
    RR_cov,
    2,
    sd
  ),
  
  Lower95 = apply(
    RR_cov,
    2,
    quantile,
    probs = 0.025
  ),
  
  Upper95 = apply(
    RR_cov,
    2,
    quantile,
    probs = 0.975
  ),
  
  Prob_RR_gt_1 = colMeans(
    RR_cov > 1
  ),
  
  Prob_RR_lt_1 = colMeans(
    RR_cov < 1
  )
  
)

covariate_RR_results$Includes_one <-
  covariate_RR_results$Lower95 <= 1 &
  covariate_RR_results$Upper95 >= 1

rownames(covariate_RR_results) <- NULL

print(covariate_RR_results)

write.csv(
  covariate_RR_results,
  "output/Covariate_relative_risks.csv",
  row.names = FALSE
)


# 7. Calculate percentage differences in relative risk --------

covariate_RR_results$Mean_percent_change <-
  100 * (
    covariate_RR_results$Mean_RR - 1
  )

covariate_RR_results$Lower95_percent_change <-
  100 * (
    covariate_RR_results$Lower95 - 1
  )

covariate_RR_results$Upper95_percent_change <-
  100 * (
    covariate_RR_results$Upper95 - 1
  )

write.csv(
  covariate_RR_results,
  "output/Covariate_relative_risks.csv",
  row.names = FALSE
)


# 8. Forest plot of covariate-specific relative risks ----------

plot_data <- covariate_RR_results[
  rev(seq_len(nrow(covariate_RR_results))),
]

y <- seq_len(nrow(plot_data))

x_limits <- range(
  plot_data$Lower95,
  plot_data$Upper95,
  1
)

png(
  filename = "figures/Covariate_relative_risk_forestplot.png",
  width = 8,
  height = 4.5,
  units = "in",
  res = 300
)

par(
  mar = c(5, 7, 3, 2)
)

plot(
  plot_data$Mean_RR,
  y,
  xlim = x_limits,
  ylim = c(0.5, 4.5),
  yaxt = "n",
  ylab = "",
  xlab = "Relative risk per 10-unit increase",
  main = "Covariate-specific relative risks",
  pch = 19,
  cex = 1.4,
  col = "steelblue4"
)

axis(
  side = 2,
  at = y,
  labels = plot_data$Variable,
  las = 1
)

abline(
  v = 1,
  col = "grey50",
  lty = 2,
  lwd = 2
)

segments(
  x0 = plot_data$Lower95,
  y0 = y,
  x1 = plot_data$Upper95,
  y1 = y,
  col = "steelblue4",
  lwd = 2
)

points(
  plot_data$Mean_RR,
  y,
  pch = 19,
  cex = 1.4,
  col = "steelblue4"
)

dev.off()


# 9. Posterior density plots of relative risks -----------------

png(
  filename = "figures/Covariate_relative_risk_density.png",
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
  
  d <- density(
    RR_cov[, j]
  )
  
  plot(
    d,
    main = paste("Posterior RR:", v),
    xlab = "Relative risk",
    ylab = "Posterior density",
    xlim = range(d$x, 1),
    col = "steelblue4",
    lwd = 2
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
    col = "steelblue4",
    lwd = 2
  )
  
  abline(
    v = 1,
    col = "grey40",
    lty = 2,
    lwd = 2
  )
  
  abline(
    v = covariate_RR_results$Mean_RR[j],
    col = "firebrick",
    lwd = 2
  )
  
  abline(
    v = c(
      covariate_RR_results$Lower95[j],
      covariate_RR_results$Upper95[j]
    ),
    col = "steelblue4",
    lty = 3,
    lwd = 2
  )
  
}

dev.off()


# ============================================================
# PART B: PROVINCE-SPECIFIC RELATIVE RISKS
# ============================================================


# 10. Calculate observed standardised mortality ratios --------

SMR <- Y / E

stopifnot(
  isTRUE(
    all.equal(
      as.numeric(SMR),
      as.numeric(sp.dat$SMR),
      tolerance = 1e-6
    )
  )
)

summary(SMR)


# 11. Calculate posterior province-specific relative risks ----

# Each row represents one posterior draw.
# Each column represents one province.

RR_province <- sweep(
  mu_post,
  MARGIN = 2,
  STATS = E,
  FUN = "/"
)

colnames(RR_province) <- sp.dat$Code

stopifnot(
  nrow(RR_province) == S,
  ncol(RR_province) == n,
  all(is.finite(RR_province)),
  all(RR_province > 0)
)


# 12. Independently reconstruct relative risks ----------------

# Verify that fitted means divided by expected deaths
# equal the exponentiated linear predictor.

X <- model.matrix(
  ~ Alcohol + Smoke + Poverty + PM25,
  data = sp.dat
)

stopifnot(
  identical(
    colnames(X),
    colnames(beta_post)
  )
)

eta_post <- beta_post %*% t(X) +
  phi_post

RR_check <- exp(eta_post)

RR_consistency <- all.equal(
  as.numeric(RR_province),
  as.numeric(RR_check),
  tolerance = 1e-6
)

print(RR_consistency)

stopifnot(
  isTRUE(RR_consistency)
)

rm(eta_post, RR_check)


# 13. Calculate posterior summary statistics -------------------

RR_mean <- colMeans(
  RR_province
)

RR_median <- apply(
  RR_province,
  2,
  median
)

RR_sd <- apply(
  RR_province,
  2,
  sd
)

RR_lower <- apply(
  RR_province,
  2,
  quantile,
  probs = 0.025
)

RR_upper <- apply(
  RR_province,
  2,
  quantile,
  probs = 0.975
)


# 14. Summarise province-specific relative risks ---------------

province_results <- data.frame(
  
  Code = sp.dat$Code,
  
  Province = sp.dat$Province,
  
  Y = Y,
  
  E = E,
  
  SMR = SMR,
  
  Mean_RR = RR_mean,
  
  Median_RR = RR_median,
  
  SD_RR = RR_sd,
  
  Lower95 = RR_lower,
  
  Upper95 = RR_upper
  
)

rownames(province_results) <- NULL

head(province_results)

summary(province_results$Mean_RR)


# ============================================================
# PART C: EXCEEDANCE PROBABILITIES
# ============================================================


# 15. Calculate exceedance probabilities -----------------------

province_results$Exceedance <- colMeans(
  RR_province > 1
)

province_results$Prob_RR_lt_1 <- colMeans(
  RR_province < 1
)

stopifnot(
  all(province_results$Exceedance >= 0),
  all(province_results$Exceedance <= 1)
)

summary(province_results$Exceedance)


# ============================================================
# PART D: SPATIAL RISK CLASSIFICATION
# ============================================================


# 16. Define exceedance probability thresholds ----------------

lower_threshold <- 0.05

upper_threshold <- 0.95


# 17. Classify provinces into risk categories ------------------

province_results$Risk_class <- ifelse(
  
  province_results$Exceedance > upper_threshold,
  
  "High risk",
  
  ifelse(
    
    province_results$Exceedance < lower_threshold,
    
    "Low risk",
    
    "Uncertain"
    
  )
  
)

province_results$Risk_class <- factor(
  
  province_results$Risk_class,
  
  levels = c(
    "Low risk",
    "Uncertain",
    "High risk"
  )
  
)

print(
  table(province_results$Risk_class)
)


# 18. Summarise risk classification ----------------------------

risk_counts <- table(
  province_results$Risk_class
)

risk_classification_summary <- data.frame(
  
  Risk_class = names(risk_counts),
  
  Number_of_provinces = as.integer(
    risk_counts
  ),
  
  Percentage = 100 *
    as.numeric(risk_counts) / n
  
)

stopifnot(
  sum(
    risk_classification_summary$Number_of_provinces
  ) == n
)

print(risk_classification_summary)

write.csv(
  risk_classification_summary,
  "output/Risk_classification_summary.csv",
  row.names = FALSE
)


# 19. Count provinces with posterior mean RR greater than 1 ---

n_RR_above_one <- sum(
  province_results$Mean_RR > 1
)

n_RR_below_one <- sum(
  province_results$Mean_RR < 1
)

n_RR_equal_one <- sum(
  province_results$Mean_RR == 1
)

RR_above_one_summary <- data.frame(
  
  Category = c(
    "Mean RR > 1",
    "Mean RR < 1",
    "Mean RR = 1"
  ),
  
  Number_of_provinces = c(
    n_RR_above_one,
    n_RR_below_one,
    n_RR_equal_one
  )
  
)

RR_above_one_summary$Percentage <-
  100 *
  RR_above_one_summary$Number_of_provinces / n

print(RR_above_one_summary)

write.csv(
  RR_above_one_summary,
  "output/Posterior_mean_RR_above_one.csv",
  row.names = FALSE
)


# 20. Descriptive summary of SMR and posterior RR -------------

risk_descriptive_summary <- data.frame(
  
  Measure = c(
    "SMR",
    "Posterior mean RR"
  ),
  
  Minimum = c(
    min(province_results$SMR),
    min(province_results$Mean_RR)
  ),
  
  Q1 = c(
    quantile(province_results$SMR, 0.25),
    quantile(province_results$Mean_RR, 0.25)
  ),
  
  Median = c(
    median(province_results$SMR),
    median(province_results$Mean_RR)
  ),
  
  Mean = c(
    mean(province_results$SMR),
    mean(province_results$Mean_RR)
  ),
  
  Q3 = c(
    quantile(province_results$SMR, 0.75),
    quantile(province_results$Mean_RR, 0.75)
  ),
  
  Maximum = c(
    max(province_results$SMR),
    max(province_results$Mean_RR)
  ),
  
  SD = c(
    sd(province_results$SMR),
    sd(province_results$Mean_RR)
  )
  
)

print(risk_descriptive_summary)

write.csv(
  risk_descriptive_summary,
  "output/SMR_RR_descriptive_summary.csv",
  row.names = FALSE
)


# ============================================================
# PART E: PROVINCE RISK RANKING
# ============================================================


# 21. Rank provinces by posterior mean relative risk ----------

province_results$Risk_rank <- rank(
  -province_results$Mean_RR,
  ties.method = "min"
)

province_ranking <- province_results[
  order(
    province_results$Mean_RR,
    decreasing = TRUE
  ),
]

rownames(province_ranking) <- NULL

print(
  head(province_ranking, 10)
)

write.csv(
  province_ranking,
  "output/Province_relative_risk_ranking.csv",
  row.names = FALSE
)


# 22. Identify high-risk provinces -----------------------------

high_risk_provinces <- subset(
  province_ranking,
  Risk_class == "High risk"
)

print(
  high_risk_provinces[
    ,
    c(
      "Province",
      "SMR",
      "Mean_RR",
      "Lower95",
      "Upper95",
      "Exceedance"
    )
  ]
)

write.csv(
  high_risk_provinces,
  "output/High_risk_provinces.csv",
  row.names = FALSE
)


# 23. Identify low-risk provinces ------------------------------

low_risk_provinces <- subset(
  province_ranking,
  Risk_class == "Low risk"
)

print(
  low_risk_provinces[
    ,
    c(
      "Province",
      "SMR",
      "Mean_RR",
      "Lower95",
      "Upper95",
      "Exceedance"
    )
  ]
)

write.csv(
  low_risk_provinces,
  "output/Low_risk_provinces.csv",
  row.names = FALSE
)


# 24. Identify provinces with uncertain risk -------------------

uncertain_provinces <- subset(
  province_ranking,
  Risk_class == "Uncertain"
)

write.csv(
  uncertain_provinces,
  "output/Uncertain_risk_provinces.csv",
  row.names = FALSE
)


# ============================================================
# PART F: RISK VISUALISATION
# ============================================================


# 25. Compare SMR and posterior mean relative risk -------------

risk_colours <- c(
  "Low risk" = "#4292C6",
  "Uncertain" = "#BDBDBD",
  "High risk" = "#DE2D26"
)

point_colours <- unname(
  risk_colours[
    as.character(province_results$Risk_class)
  ]
)

common_limits <- range(
  province_results$SMR,
  province_results$Mean_RR,
  1
)

png(
  filename = "figures/SMR_vs_posterior_RR.png",
  width = 6.5,
  height = 6.5,
  units = "in",
  res = 300
)

par(
  mar = c(5, 5, 3, 1)
)

plot(
  province_results$SMR,
  province_results$Mean_RR,
  pch = 19,
  cex = 1.1,
  col = point_colours,
  xlim = common_limits,
  ylim = common_limits,
  asp = 1,
  xlab = "Standardised mortality ratio",
  ylab = "Posterior mean relative risk",
  main = "Observed and smoothed mortality risks"
)

abline(
  a = 0,
  b = 1,
  col = "grey40",
  lty = 2,
  lwd = 2
)

abline(
  h = 1,
  v = 1,
  col = "grey60",
  lty = 3
)

legend(
  "topleft",
  legend = names(risk_colours),
  col = risk_colours,
  pch = 19,
  bty = "n"
)

dev.off()


# 26. Compare distributions of SMR and posterior RR ------------

png(
  filename = "figures/SMR_RR_boxplot.png",
  width = 6,
  height = 5.5,
  units = "in",
  res = 300
)

boxplot(
  province_results$SMR,
  province_results$Mean_RR,
  names = c(
    "SMR",
    "Posterior RR"
  ),
  col = c(
    "#BDD7E7",
    "#4292C6"
  ),
  ylab = "Relative mortality risk",
  main = "Distribution of mortality risks"
)

abline(
  h = 1,
  col = "firebrick",
  lty = 2,
  lwd = 2
)

dev.off()


# 27. Caterpillar plot of province-specific relative risks -----

plot_province <- province_results[
  order(province_results$Mean_RR),
]

y_province <- seq_len(n)

province_colours <- unname(
  risk_colours[
    as.character(plot_province$Risk_class)
  ]
)

png(
  filename = "figures/Province_relative_risk_caterpillar.png",
  width = 9,
  height = 15,
  units = "in",
  res = 300
)

par(
  mar = c(5, 11, 3, 2)
)

plot(
  plot_province$Mean_RR,
  y_province,
  xlim = range(
    plot_province$Lower95,
    plot_province$Upper95,
    1
  ),
  ylim = c(0.5, n + 0.5),
  yaxt = "n",
  ylab = "",
  xlab = "Posterior relative risk",
  main = "Province-specific mortality risks",
  pch = 19,
  cex = 0.8,
  col = province_colours
)

axis(
  side = 2,
  at = y_province,
  labels = plot_province$Province,
  las = 1,
  cex.axis = 0.7
)

abline(
  v = 1,
  col = "grey40",
  lty = 2,
  lwd = 2
)

segments(
  x0 = plot_province$Lower95,
  y0 = y_province,
  x1 = plot_province$Upper95,
  y1 = y_province,
  col = province_colours,
  lwd = 1.5
)

points(
  plot_province$Mean_RR,
  y_province,
  pch = 19,
  cex = 0.8,
  col = province_colours
)

dev.off()


# 28. Plot exceedance probabilities ----------------------------

png(
  filename = "figures/Province_exceedance_probabilities.png",
  width = 9,
  height = 15,
  units = "in",
  res = 300
)

par(
  mar = c(5, 11, 3, 2)
)

plot(
  plot_province$Exceedance,
  y_province,
  xlim = c(0, 1),
  ylim = c(0.5, n + 0.5),
  yaxt = "n",
  ylab = "",
  xlab = "Exceedance probability",
  main = "Posterior exceedance probabilities",
  pch = 19,
  col = province_colours
)

axis(
  side = 2,
  at = y_province,
  labels = plot_province$Province,
  las = 1,
  cex.axis = 0.7
)

abline(
  v = c(
    lower_threshold,
    upper_threshold
  ),
  col = "grey40",
  lty = 2,
  lwd = 2
)

dev.off()


# 29. Plot risk classification counts -------------------------

png(
  filename = "figures/Risk_classification_summary.png",
  width = 7,
  height = 5,
  units = "in",
  res = 300
)

par(
  mar = c(5, 5, 3, 1)
)

bar_positions <- barplot(
  risk_classification_summary$Number_of_provinces,
  names.arg = risk_classification_summary$Risk_class,
  col = unname(
    risk_colours[
      risk_classification_summary$Risk_class
    ]
  ),
  ylim = c(
    0,
    max(
      risk_classification_summary$Number_of_provinces
    ) * 1.2
  ),
  ylab = "Number of provinces",
  main = "Spatial risk classification",
  border = NA
)

text(
  x = bar_positions,
  y = risk_classification_summary$Number_of_provinces,
  labels = paste0(
    risk_classification_summary$Number_of_provinces,
    " (",
    round(
      risk_classification_summary$Percentage,
      2
    ),
    "%)"
  ),
  pos = 3,
  cex = 0.9
)

dev.off()


# ============================================================
# PART G: EXPORT RESULTS FOR DISEASE MAPPING
# ============================================================


# 30. Validate final province-level results --------------------

stopifnot(
  nrow(province_results) == n,
  !anyDuplicated(province_results$Code),
  identical(
    province_results$Code,
    sp.dat$Code
  ),
  all(is.finite(province_results$Mean_RR)),
  all(province_results$Lower95 > 0),
  all(
    province_results$Lower95 <=
      province_results$Median_RR
  ),
  all(
    province_results$Median_RR <=
      province_results$Upper95
  ),
  !anyNA(province_results$Risk_class)
)


# 31. Export final province-level results ----------------------

# Preserve the original spatial order for disease mapping.

write.csv(
  province_results,
  "output/Province_relative_risks.csv",
  row.names = FALSE
)

saveRDS(
  province_results,
  "output/Province_relative_risks.rds"
)


# 32. Prepare mapping dataset ---------------------------------

mapping_results <- province_results[
  ,
  c(
    "Code",
    "Province",
    "Y",
    "E",
    "SMR",
    "Mean_RR",
    "Median_RR",
    "SD_RR",
    "Lower95",
    "Upper95",
    "Exceedance",
    "Risk_class",
    "Risk_rank"
  )
]

write.csv(
  mapping_results,
  "output/Disease_mapping_data.csv",
  row.names = FALSE
)

saveRDS(
  mapping_results,
  "output/Disease_mapping_data.rds"
)


# 33. Save posterior relative risk draws -----------------------

saveRDS(
  list(
    RR_cov = RR_cov,
    RR_province = RR_province,
    Covariates = covariates,
    Increment = increments,
    Code = sp.dat$Code,
    Province = sp.dat$Province
  ),
  "output/Posterior_relative_risk_samples.rds"
)


# 34. Save all risk estimation results -------------------------

saveRDS(
  list(
    covariate_RR_results = covariate_RR_results,
    province_results = province_results,
    province_ranking = province_ranking,
    risk_classification_summary =
      risk_classification_summary,
    RR_above_one_summary = RR_above_one_summary,
    risk_descriptive_summary =
      risk_descriptive_summary,
    high_risk_provinces = high_risk_provinces,
    low_risk_provinces = low_risk_provinces,
    uncertain_provinces = uncertain_provinces,
    lower_threshold = lower_threshold,
    upper_threshold = upper_threshold,
    MCMC_seed = model_settings$Seed
  ),
  "output/Relative_risk_analysis_results.rds"
)


# 35. Completion message -------------------------------------

cat(
  "\nRelative risk estimation and",
  "risk classification completed successfully.\n"
)

# End of script
