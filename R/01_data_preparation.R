
# ============================================================
# Bayesian Spatial Modelling of Lung Cancer Mortality Risk
# in Thailand
#
# Supplementary Materials
# Author: Kamol Sanittham et al.
#
# Script: 01_data_preparation.R
# Purpose: Import and validate provincial-level data
# ============================================================


# 1. Import the dataset ---------------------------------------

data_raw <- read.csv(
  "data/LungData.csv",
  header = TRUE,
  stringsAsFactors = FALSE
)

dim(data_raw)
names(data_raw)
head(data_raw)


# 2. Select the variables used in the analysis -----------------

required_vars <- c(
  "Code", "Province", "Y", "E", "SMR",
  "Alcohol", "Smoke", "PM25", "Poverty"
)

stopifnot(
  all(required_vars %in% names(data_raw))
)

data <- data_raw[, required_vars]

# Convert provincial identifiers to character format

data$Code <- as.character(data$Code)
data$Province <- trimws(data$Province)

str(data)
summary(data)


# 3. Validate the dataset -------------------------------------

# Check the number of provinces

stopifnot(nrow(data) == 77)

# Check unique provincial identifiers

stopifnot(anyDuplicated(data$Code) == 0)
stopifnot(anyDuplicated(data$Province) == 0)

# Check missing values

print(colSums(is.na(data)))

stopifnot(!anyNA(data))

# Check numeric variables

numeric_vars <- c(
  "Y", "E", "SMR", "Alcohol",
  "Smoke", "PM25", "Poverty"
)

stopifnot(
  all(sapply(data[, numeric_vars], is.numeric))
)

stopifnot(
  all(is.finite(as.matrix(data[, numeric_vars])))
)

# Observed deaths must be non-negative integers

stopifnot(
  all(data$Y >= 0),
  all(data$Y == floor(data$Y))
)

# Expected deaths must be strictly positive

stopifnot(all(data$E > 0))

# Validate percentage variables

percentage_vars <- c("Alcohol", "Smoke", "Poverty")

stopifnot(
  all(as.matrix(data[, percentage_vars]) >= 0),
  all(as.matrix(data[, percentage_vars]) <= 100)
)

# PM2.5 concentrations must be non-negative

stopifnot(all(data$PM25 >= 0))


# 4. Validate observed and expected deaths --------------------

total_Y <- sum(data$Y)
total_E <- sum(data$E)

cat("Total observed deaths:", total_Y, "\n")
cat("Total expected deaths:", total_E, "\n")

stopifnot(total_Y == 14669)

stopifnot(
  abs(total_Y - total_E) < 1e-5
)


# 5. Validate standardised mortality ratios --------------------

SMR_calculated <- data$Y / data$E

SMR_difference <- abs(
  data$SMR - SMR_calculated
)

cat(
  "Maximum absolute SMR difference:",
  max(SMR_difference),
  "\n"
)

stopifnot(max(SMR_difference) < 1e-6)

# Retain the original SMR values to preserve reproducibility

summary(data$SMR)


# 6. Preliminary descriptive statistics -----------------------

analysis_vars <- c(
  "Y", "E", "Alcohol", "Smoke", "Poverty", "PM25", "SMR"
)

descriptive_stats <- t(
  sapply(
    data[, analysis_vars],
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


# 7. Export the validated dataset ------------------------------

write.csv(
  data,
  "data/LungData_clean.csv",
  row.names = FALSE
)

saveRDS(
  data,
  "data/LungData_clean.rds"
)

write.csv(
  descriptive_stats,
  "output/Table1_descriptive_statistics.csv",
  row.names = TRUE
)


# 8. Completion message ---------------------------------------

cat(
  "\nData preparation and validation completed successfully.\n"
)

# End of script
