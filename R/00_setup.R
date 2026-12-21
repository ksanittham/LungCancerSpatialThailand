
# ============================================================
# Bayesian Spatial Modelling of Lung Cancer Mortality Risk
# in Thailand
#
# Supplementary Materials
# Author: Kamol Sanittham et al.
#
# Script: 00_setup.R
# Purpose: Set up the R environment and required packages
# ============================================================

# 1. Required R packages --------------------------------------

required_packages <- c(
  "sp",
  "sf",
  "spdep",
  "terra",
  "exactextractr",
  "ncdf4",
  "CARBayes",
  "coda",
  "car",
  "dplyr",
  "tidyr",
  "leaflet",
  "htmlwidgets",
  "webshot2"
)

# 2. Install missing packages ---------------------------------

installed_packages <- rownames(installed.packages())

missing_packages <- setdiff(
  required_packages,
  installed_packages
)

if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}

# 3. Load packages --------------------------------------------

invisible(
  lapply(
    required_packages,
    library,
    character.only = TRUE
  )
)

# 4. Create project directories -------------------------------

directories <- c(
  "data",
  "shapefile",
  "R",
  "output",
  "figures",
  "Supplementary_Material"
)

for (directory in directories) {
  dir.create(
    directory,
    showWarnings = FALSE,
    recursive = TRUE
  )
}

# 5. Record package versions ----------------------------------

package_versions <- data.frame(
  Package = required_packages,
  Version = sapply(
    required_packages,
    function(x) as.character(packageVersion(x))
  )
)

print(package_versions)

write.csv(
  package_versions,
  "output/package_versions.csv",
  row.names = FALSE
)

# 6. Record session information -------------------------------

capture.output(
  sessionInfo(),
  file = "sessionInfo.txt"
)

# End of script
