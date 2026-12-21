
# ============================================================
# Bayesian Spatial Modelling of Lung Cancer Mortality Risk
# in Thailand
#
# Supplementary Materials
# Author: Kamol Sanittham et al.
#
# Script: 03_exploratory_analysis.R
# Purpose: Exploratory spatial data analysis
# ============================================================


# 1. Load required packages -----------------------------------

library(spdep)
library(car)

dir.create("output", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)


# 2. Load spatial objects -------------------------------------

spatial_objects <- readRDS("data/spatial_objects.rds")

sp.dat <- spatial_objects$sp.dat
W.mat  <- spatial_objects$W.mat
W.list <- spatial_objects$W.list

stopifnot(
  nrow(sp.dat) == 77,
  identical(sp.dat$Code, rownames(W.mat)),
  identical(sp.dat$Code, attr(W.list$neighbours, "region.id"))
)


# 3. Descriptive statistics -----------------------------------

analysis_vars <- c(
  "Y", "E", "Alcohol", "Smoke",
  "Poverty", "PM25", "SMR"
)

descriptive_stats <- t(
  sapply(
    sp.dat[, analysis_vars],
    function(x) {
      c(
        Median = median(x),
        Mean   = mean(x),
        SD     = sd(x),
        Min    = min(x),
        Max    = max(x)
      )
    }
  )
)

print(round(descriptive_stats, 2))

write.csv(
  descriptive_stats,
  "output/Table1_descriptive_statistics.csv"
)


# 4. Pearson's correlation matrix ----------------------------

cor_vars <- c(
  "SMR", "Alcohol", "Smoke", "Poverty", "PM25"
)

cor_pearson <- cor(
  sp.dat[, cor_vars],
  method = "pearson"
)

print(round(cor_pearson, 4))

write.csv(
  cor_pearson,
  "output/Pearson_correlation_matrix.csv"
)


# 5. Spearman's correlation matrix ---------------------------

cor_spearman <- cor(
  sp.dat[, cor_vars],
  method = "spearman"
)

print(round(cor_spearman, 4))

write.csv(
  cor_spearman,
  "output/Spearman_correlation_matrix.csv"
)


# 6. Assess multicollinearity ---------------------------------

covariates <- c(
  "Alcohol", "Smoke", "Poverty", "PM25"
)

cor_covariates <- cor(
  sp.dat[, covariates]
)

# Calculate VIF from the inverse correlation matrix

vif_values <- diag(solve(cor_covariates))

vif_results <- data.frame(
  Variable = names(vif_values),
  VIF = as.numeric(vif_values)
)

print(vif_results)

write.csv(
  vif_results,
  "output/VIF_results.csv",
  row.names = FALSE
)


# 7. Global Moran's I ----------------------------------------

# Row-standardised spatial weights are used.

moran_vars <- c(
  "SMR", "Alcohol", "Smoke", "Poverty", "PM25"
)

moran_results <- do.call(
  rbind,
  lapply(
    moran_vars,
    function(v) {
      
      test <- moran.test(
        sp.dat[[v]],
        W.list,
        randomisation = TRUE,
        alternative = "two.sided"
      )
      
      data.frame(
        Variable = v,
        Moran_I = unname(test$estimate[1]),
        Expected_I = unname(test$estimate[2]),
        Variance = unname(test$estimate[3]),
        Z_score = unname(test$statistic),
        P_value = test$p.value
      )
    }
  )
)

print(moran_results)

write.csv(
  moran_results,
  "output/Global_Moran_I.csv",
  row.names = FALSE
)


# 8. Moran scatterplot for SMR --------------------------------

png(
  filename = "figures/Moran_scatterplot_SMR.png",
  width = 6,
  height = 6,
  units = "in",
  res = 300
)

moran.plot(
  sp.dat$SMR,
  W.list,
  labels = sp.dat$Province,
  xlab = "Standardised mortality ratio (SMR)",
  ylab = "Spatially lagged SMR",
  main = "Moran scatterplot for SMR",
  pch = 19,
  col = "steelblue"
)

dev.off()


# 9. Save exploratory analysis results ------------------------

saveRDS(
  list(
    descriptive_stats = descriptive_stats,
    cor_pearson = cor_pearson,
    cor_spearman = cor_spearman,
    vif_results = vif_results,
    moran_results = moran_results
  ),
  "output/ESDA_results.rds"
)


# 10. Completion message --------------------------------------

cat(
  "\nExploratory spatial data analysis completed successfully.\n"
)

# End of script
