
# ============================================================
# Bayesian Spatial Modelling of Lung Cancer Mortality Risk
# in Thailand
#
# Supplementary Materials
# Author: Kamol Sanittham et al.
#
# Script: 02_spatial_weights.R
# Purpose: Construct and validate spatial weights
# ============================================================


# 1. Load required packages -----------------------------------

library(sf)
library(sp)
library(spdep)


# 2. Import the validated dataset ------------------------------

data <- readRDS("data/LungData_clean.rds")

data$Code <- as.character(data$Code)


# 3. Import the provincial shapefile ---------------------------

# Restore the shapefile index if the .shx file is missing

if (!file.exists("shapefile/Thailand.shx")) {
  Sys.setenv(SHAPE_RESTORE_SHX = "YES")
}

Thailand_sf <- st_read(
  "shapefile/Thailand.shp",
  quiet = TRUE
)

Sys.unsetenv("SHAPE_RESTORE_SHX")

# Inspect the spatial data

print(dim(Thailand_sf))
print(names(Thailand_sf))
print(st_crs(Thailand_sf))
print(st_bbox(Thailand_sf))

stopifnot(nrow(Thailand_sf) == 77)


# 4. Prepare provincial identifiers ----------------------------

# Remove the country prefix from provincial codes

Thailand_sf$Code <- sub(
  "^TH",
  "",
  as.character(Thailand_sf$ADM1_PCODE)
)

Thailand_sf$Province <- Thailand_sf$ADM1_EN

stopifnot(
  anyDuplicated(Thailand_sf$Code) == 0,
  anyDuplicated(data$Code) == 0,
  setequal(Thailand_sf$Code, data$Code)
)


# 5. Match the dataset to the shapefile ------------------------

# Preserve the original order of the spatial polygons

match_index <- match(
  Thailand_sf$Code,
  data$Code
)

stopifnot(!anyNA(match_index))

sp.dat <- data[match_index, ]

rownames(sp.dat) <- NULL

stopifnot(
  identical(
    Thailand_sf$Code,
    sp.dat$Code
  )
)

# Attach analytical variables to the spatial data

analysis_vars <- c(
  "Y", "E", "SMR", "Alcohol",
  "Smoke", "PM25", "Poverty"
)

for (v in analysis_vars) {
  Thailand_sf[[v]] <- sp.dat[[v]]
}

# Retain the relevant spatial attributes

Thailand_sf <- Thailand_sf[, c(
  "Province",
  "Shape_Leng",
  "Shape_Area",
  "Code",
  analysis_vars
)]

# Convert to SpatialPolygonsDataFrame

Thailand <- as(Thailand_sf, "Spatial")


# 6. Obtain provincial representative coordinates -------------

# Reproduce the original coordinate extraction procedure

poly_final <- SpatialPolygons(
  Thailand@polygons
)

coord_final <- coordinates(poly_final)

stopifnot(
  nrow(coord_final) == 77,
  ncol(coord_final) == 2
)

rownames(coord_final) <- sp.dat$Code


# 7. Construct the 4-nearest neighbours structure --------------

# Euclidean distances in the original coordinate system
# are used to reproduce the original analysis.

W.knn <- knearneigh(
  as.matrix(coord_final[, 1:2]),
  k = 4,
  longlat = FALSE
)

W.nb <- knn2nb(
  W.knn,
  row.names = sp.dat$Code
)

# Symmetrise the neighbourhood structure

W.nn <- make.sym.nb(W.nb)

print(W.nn)


# 8. Construct the binary spatial weights matrix ---------------

# Binary symmetric weights for the Leroux CAR model

W.mat <- nb2mat(
  W.nn,
  style = "B",
  zero.policy = FALSE
)

rownames(W.mat) <- sp.dat$Code
colnames(W.mat) <- sp.dat$Code


# 9. Validate the spatial weights matrix ----------------------

stopifnot(
  identical(dim(W.mat), c(77L, 77L)),
  isSymmetric(W.mat),
  all(diag(W.mat) == 0),
  all(W.mat %in% c(0, 1)),
  all(rowSums(W.mat) > 0)
)

stopifnot(
  identical(rownames(W.mat), sp.dat$Code),
  identical(colnames(W.mat), sp.dat$Code)
)

# Check connectivity

n_components <- n.comp.nb(W.nn)$nc

cat(
  "Number of connected components:",
  n_components, "\n"
)

stopifnot(n_components == 1)

# Number of neighbours per province

n_neighbours <- rowSums(W.mat)

print(table(n_neighbours))

cat(
  "Minimum number of neighbours:",
  min(n_neighbours), "\n"
)

cat(
  "Maximum number of neighbours:",
  max(n_neighbours), "\n"
)

cat(
  "Mean number of neighbours:",
  mean(n_neighbours), "\n"
)

cat(
  "Total number of neighbour pairs:",
  sum(W.mat) / 2, "\n"
)

# Compare with the original neighbourhood distribution

stopifnot(
  identical(
    as.integer(table(n_neighbours)),
    c(31L, 21L, 18L, 7L)
  ),
  identical(
    sort(unique(as.integer(n_neighbours))),
    4:7
  )
)


# 10. Construct spatial weights for Moran's I ------------------

# Row-standardised weights for spatial autocorrelation

W.list <- nb2listw(
  W.nn,
  style = "W",
  zero.policy = FALSE
)

# Binary weights retained for comparison

W.list.B <- nb2listw(
  W.nn,
  style = "B",
  zero.policy = FALSE
)


# 11. Verify Moran's I for SMR ---------------------------------

moran_SMR <- moran.test(
  sp.dat$SMR,
  W.list,
  alternative = "two.sided"
)

print(moran_SMR)

moran_SMR_B <- moran.test(
  sp.dat$SMR,
  W.list.B,
  alternative = "two.sided"
)

print(moran_SMR_B)

# Verify agreement with the reported result

stopifnot(
  abs(
    unname(moran_SMR$estimate[1]) - 0.4981537
  ) < 1e-6
)


# 12. Export spatial objects ----------------------------------

saveRDS(
  Thailand,
  "data/Thailand_spatial.rds"
)

saveRDS(
  sp.dat,
  "data/LungData_spatial_order.rds"
)

saveRDS(
  W.mat,
  "data/W_matrix.rds"
)

saveRDS(
  W.nn,
  "data/W_neighbours.rds"
)

saveRDS(
  W.list,
  "data/W_listw.rds"
)

saveRDS(
  W.list.B,
  "data/W_listw_binary.rds"
)

# Save all spatial objects in a single file

saveRDS(
  list(
    Thailand = Thailand,
    sp.dat = sp.dat,
    coord_final = coord_final,
    W.nn = W.nn,
    W.mat = W.mat,
    W.list = W.list,
    W.list.B = W.list.B
  ),
  "data/spatial_objects.rds"
)

# Export the binary adjacency matrix

write.csv(
  W.mat,
  "output/Spatial_weights_matrix.csv",
  row.names = TRUE
)

# Export the neighbourhood information

neighbour_summary <- data.frame(
  Code = sp.dat$Code,
  Province = sp.dat$Province,
  Longitude = coord_final[, 1],
  Latitude = coord_final[, 2],
  Number_of_neighbours = n_neighbours
)

write.csv(
  neighbour_summary,
  "output/Neighbourhood_summary.csv",
  row.names = FALSE
)


# 13. Visualise the neighbourhood structure --------------------

png(
  "figures/Spatial_neighbourhood.png",
  width = 1800,
  height = 2400,
  res = 300
)

par(mar = c(0, 0, 2, 0))

plot(
  Thailand,
  col = "grey95",
  border = "grey60",
  main = "Symmetric 4-nearest neighbours"
)

plot(
  W.nn,
  coord_final,
  add = TRUE,
  col = "steelblue",
  lwd = 0.8,
  pch = 16,
  cex = 0.4
)

dev.off()


# 14. Completion message --------------------------------------

cat(
  "\nSpatial weights construction completed successfully.\n"
)

# End of script
