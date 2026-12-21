# Run supplementary analyses from the repository root.
scripts <- file.path("R", c(
  "00_setup.R", "01_data_preparation.R", "02_spatial_weights.R",
  "03_exploratory_analysis.R", "04_preliminary_models.R",
  "05_bayesian_car_model.R", "06_model_diagnostics.R",
  "07_spatial_confounding.R", "08_risk_estimation.R",
  "09_disease_mapping.R"
))
stopifnot(all(file.exists(scripts)))
required <- c("data/LungData.csv", "shapefile/Thailand.shp",
              "shapefile/Thailand.dbf", "shapefile/Thailand.prj")
stopifnot(all(file.exists(required)))
for (script in scripts) {
  message("Running: ", script)
  source(script, local = .GlobalEnv, encoding = "UTF-8")
  message("Completed: ", script)
}
capture.output(sessionInfo(), file = "sessionInfo.txt")
message("All scripts completed without an uncaught R error.")
