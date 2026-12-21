# ============================================================
# Bayesian Spatial Modelling of Lung Cancer Mortality Risk
# in Thailand
#
# Supplementary Materials
# Author: Kamol Sanittham et al.
#
# Script: 09_disease_mapping.R
# Purpose: Generate exploratory data maps and Bayesian
#          disease risk maps using Leaflet
# ============================================================


# 1. Load required packages -----------------------------------

library(sp)
library(sf)
library(dplyr)
library(leaflet)
library(htmlwidgets)
library(htmltools)
library(webshot2)


# 2. Create output directories --------------------------------

dir.create("figures", showWarnings = FALSE)

dir.create(
  "figures/maps",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "figures/maps/html",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "figures/maps/png",
  recursive = TRUE,
  showWarnings = FALSE
)


# 3. Load spatial objects and risk estimates ------------------

spatial_objects <- readRDS(
  "data/spatial_objects.rds"
)

Thailand <- spatial_objects$Thailand

sp.dat <- spatial_objects$sp.dat

mapping_results <- readRDS(
  "output/Disease_mapping_data.rds"
)

stopifnot(
  nrow(sp.dat) == 77,
  nrow(mapping_results) == 77,
  !anyDuplicated(sp.dat$Code),
  !anyDuplicated(mapping_results$Code)
)


# 4. Convert spatial polygons to sf ---------------------------

Thailand_sf <- st_as_sf(Thailand)

Thailand_sf <- st_make_valid(Thailand_sf)

stopifnot(
  nrow(Thailand_sf) == 77,
  !is.na(st_crs(Thailand_sf)),
  all(st_is_valid(Thailand_sf)),
  !any(st_is_empty(Thailand_sf))
)

Thailand_sf$Code <- as.character(
  Thailand_sf$Code
)

sp.dat$Code <- as.character(
  sp.dat$Code
)



# 5. Validate province identification codes -------------------

stopifnot(
  !anyDuplicated(Thailand_sf$Code),
  !anyNA(Thailand_sf$Code),
  setequal(
    Thailand_sf$Code,
    sp.dat$Code
  ),
  setequal(
    Thailand_sf$Code,
    mapping_results$Code
  )
)


# 6. Prepare spatial attributes -------------------------------

# Retain geometry and province identification codes.
# Reattach all analytical variables by province code.

Thailand_map <- Thailand_sf[
  ,
  "Code"
]

exploratory_data <- sp.dat[
  ,
  c(
    "Code",
    "Province",
    "Y",
    "E",
    "Alcohol",
    "Smoke",
    "Poverty",
    "PM25",
    "SMR"
  )
]

risk_data <- mapping_results[
  ,
  c(
    "Code",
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


# 7. Join exploratory data and posterior risk estimates -------

Thailand_map <- Thailand_map %>%
  left_join(
    exploratory_data,
    by = "Code"
  ) %>%
  left_join(
    risk_data,
    by = "Code"
  )


# 8. Validate the joined spatial dataset -----------------------

map_variables <- c(
  "Y",
  "E",
  "Alcohol",
  "Smoke",
  "Poverty",
  "PM25",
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

map_attributes <- st_drop_geometry(
  Thailand_map
)

stopifnot(
  nrow(Thailand_map) == 77,
  !anyDuplicated(Thailand_map$Code),
  !anyNA(map_attributes[, map_variables]),
  all(Thailand_map$E > 0),
  all(Thailand_map$Mean_RR > 0),
  all(Thailand_map$Exceedance >= 0),
  all(Thailand_map$Exceedance <= 1)
)


# Verify the consistency of observed and expected deaths.

risk_index <- match(
  Thailand_map$Code,
  mapping_results$Code
)

stopifnot(
  !anyNA(risk_index),
  isTRUE(
    all.equal(
      Thailand_map$Y,
      mapping_results$Y[risk_index]
    )
  ),
  isTRUE(
    all.equal(
      Thailand_map$E,
      mapping_results$E[risk_index]
    )
  ),
  isTRUE(
    all.equal(
      Thailand_map$SMR,
      mapping_results$SMR[risk_index],
      tolerance = 1e-6
    )
  ),
  isTRUE(
    all.equal(
      Thailand_map$Mean_RR,
      mapping_results$Mean_RR[risk_index]
    )
  ),
  isTRUE(
    all.equal(
      Thailand_map$Exceedance,
      mapping_results$Exceedance[risk_index]
    )
  )
)


# 9. Verify risk classification -------------------------------

risk_class_check <- ifelse(
  Thailand_map$Exceedance > 0.95,
  "High risk",
  ifelse(
    Thailand_map$Exceedance < 0.05,
    "Low risk",
    "Uncertain"
  )
)

stopifnot(
  identical(
    as.character(Thailand_map$Risk_class),
    risk_class_check
  )
)

Thailand_map$Risk_class <- factor(
  Thailand_map$Risk_class,
  levels = c(
    "Low risk",
    "Uncertain",
    "High risk"
  )
)

print(
  table(Thailand_map$Risk_class)
)

stopifnot(
  identical(
    as.integer(table(Thailand_map$Risk_class)),
    c(15L, 51L, 11L)
  )
)


# 10. Transform coordinates for Leaflet -----------------------

Thailand_leaflet <- st_transform(
  Thailand_map,
  crs = 4326
)

stopifnot(
  st_is_longlat(Thailand_leaflet),
  all(st_is_valid(Thailand_leaflet)),
  !any(st_is_empty(Thailand_leaflet))
)

print(
  st_bbox(Thailand_leaflet)
)


# 11. Save the validated spatial mapping dataset --------------

saveRDS(
  Thailand_leaflet,
  "output/Thailand_disease_mapping.rds"
)

write.csv(
  st_drop_geometry(Thailand_leaflet),
  "output/Thailand_disease_mapping.csv",
  row.names = FALSE
)

cat(
  "\nSpatial mapping data validated successfully.\n"
)

mapping_results$Code <- as.character(
  mapping_results$Code
)

print(st_crs(Thailand_sf))

print(st_bbox(Thailand_sf))



# 12. Define common map dimensions ----------------------------

map_width <- 450

map_height <- 800

map_bbox <- st_bbox(
  Thailand_leaflet
)


# 13. Define a common Leaflet base map -------------------------

base_map <- function(data = Thailand_leaflet) {
  
  leaflet(
    data = data,
    width = map_width,
    height = map_height,
    options = leafletOptions(
      zoomControl = FALSE,
      scrollWheelZoom = FALSE
    )
  ) %>%
    
    addTiles() %>%
    
    fitBounds(
      lng1 = as.numeric(map_bbox["xmin"]) - 0.3,
      lat1 = as.numeric(map_bbox["ymin"]) - 0.3,
      lng2 = as.numeric(map_bbox["xmax"]) + 0.3,
      lat2 = as.numeric(map_bbox["ymax"]) + 0.3
    )
  
}


# 14. Define sequential colour palette ------------------------

sequential_colours <- c(
  "#FFFFB2",
  "#FECC5C",
  "#FD8D3C",
  "#F03B20",
  "#BD0026"
)


# Use a common domain for observed and expected deaths.

death_domain <- range(
  Thailand_leaflet$Y,
  Thailand_leaflet$E
)

pal_deaths <- colorNumeric(
  palette = sequential_colours,
  domain = death_domain,
  na.color = "#D9D9D9"
)


# Define individual palettes for covariates.

pal_alcohol <- colorNumeric(
  palette = sequential_colours,
  domain = Thailand_leaflet$Alcohol
)

pal_smoke <- colorNumeric(
  palette = sequential_colours,
  domain = Thailand_leaflet$Smoke
)

pal_poverty <- colorNumeric(
  palette = sequential_colours,
  domain = Thailand_leaflet$Poverty
)

pal_pm25 <- colorNumeric(
  palette = sequential_colours,
  domain = Thailand_leaflet$PM25
)


# 15. Define a common risk colour palette ---------------------

risk_colours <- c(
  "#4292C6",
  "#BDD7E7",
  "#F7F7F7",
  "#FC9272",
  "#DE2D26"
)

risk_domain <- c(
  0.50,
  1.75
)

risk_anchors <- c(
  0.50,
  0.75,
  1.00,
  1.375,
  1.75
)

stopifnot(
  all(
    Thailand_leaflet$SMR >= risk_domain[1] &
      Thailand_leaflet$SMR <= risk_domain[2]
  ),
  all(
    Thailand_leaflet$Mean_RR >= risk_domain[1] &
      Thailand_leaflet$Mean_RR <= risk_domain[2]
  )
)


# Construct a custom colour ramp with RR = 1 as
# the neutral colour.

risk_rgb <- col2rgb(
  risk_colours
)

risk_grid <- seq(
  risk_domain[1],
  risk_domain[2],
  length.out = 1001
)

risk_palette <- rgb(
  
  red = approx(
    risk_anchors,
    risk_rgb[1, ],
    xout = risk_grid
  )$y,
  
  green = approx(
    risk_anchors,
    risk_rgb[2, ],
    xout = risk_grid
  )$y,
  
  blue = approx(
    risk_anchors,
    risk_rgb[3, ],
    xout = risk_grid
  )$y,
  
  maxColorValue = 255
  
)

pal_rr <- colorNumeric(
  palette = risk_palette,
  domain = risk_domain,
  na.color = "#D9D9D9"
)


# 16. Define exceedance probability palette -------------------

pal_ex <- colorNumeric(
  palette = risk_colours,
  domain = c(0, 1),
  na.color = "#D9D9D9"
)


# 17. Define categorical risk palette -------------------------

class_levels <- c(
  "Low risk",
  "Uncertain",
  "High risk"
)

class_colours <- c(
  "#4292C6",
  "#BDBDBD",
  "#DE2D26"
)

pal_class <- colorFactor(
  palette = class_colours,
  domain = class_levels,
  levels = class_levels,
  ordered = TRUE
)


# 18. Validate colour assignments -----------------------------

palette_check <- data.frame(
  RR = risk_anchors,
  Colour = pal_rr(risk_anchors)
)

print(palette_check)

stopifnot(
  toupper(pal_rr(1)) == "#F7F7F7"
)


# ============================================================
# PART A: EXPLORATORY DATA MAPS
# ============================================================


# 19. Define a general choropleth mapping function -------------

make_numeric_map <- function(
    variable,
    palette,
    legend_title,
    legend_values = NULL,
    digits = 2,
    bins = 5
) {
  
  values <- Thailand_leaflet[[variable]]
  
  if (is.null(legend_values)) {
    
    legend_values <- values
    
  }
  
  labels <- paste0(
    Thailand_leaflet$Province,
    ": ",
    formatC(
      values,
      format = "f",
      digits = digits,
      big.mark = ","
    )
  )
  
  base_map() %>%
    
    addPolygons(
      
      fillColor = palette(values),
      
      fillOpacity = 0.85,
      
      color = "#FFFFFF",
      
      weight = 0.7,
      
      opacity = 1,
      
      smoothFactor = 0.5,
      
      label = labels,
      
      highlightOptions = highlightOptions(
        weight = 2,
        color = "#444444",
        fillOpacity = 0.95,
        bringToFront = TRUE
      )
      
    ) %>%
    
    addLegend(
      
      position = "bottomright",
      
      pal = palette,
      
      values = legend_values,
      
      title = legend_title,
      
      opacity = 1,
      
      bins = bins,
      
      labFormat = labelFormat(
        digits = digits
      )
      
    )
  
}


# 20. Map A: Observed deaths ----------------------------------

map_Y <- make_numeric_map(
  variable = "Y",
  palette = pal_deaths,
  legend_title = "Observed deaths",
  legend_values = death_domain,
  digits = 0
)


# 21. Map B: Expected deaths ----------------------------------

map_E <- make_numeric_map(
  variable = "E",
  palette = pal_deaths,
  legend_title = "Expected deaths",
  legend_values = death_domain,
  digits = 0
)


# 22. Map C: Alcohol consumption ------------------------------

map_Alcohol <- make_numeric_map(
  variable = "Alcohol",
  palette = pal_alcohol,
  legend_title = "Alcohol (%)",
  digits = 1
)


# 23. Map D: Smoking prevalence -------------------------------

map_Smoke <- make_numeric_map(
  variable = "Smoke",
  palette = pal_smoke,
  legend_title = "Smoking (%)",
  digits = 1
)


# 24. Map E: Poverty proportion -------------------------------

map_Poverty <- make_numeric_map(
  variable = "Poverty",
  palette = pal_poverty,
  legend_title = "Poverty (%)",
  digits = 1
)


# 25. Map F: PM2.5 concentration ------------------------------

map_PM25 <- make_numeric_map(
  variable = "PM25",
  palette = pal_pm25,
  legend_title = "PM2.5 (\u00B5g/m\u00B3)",
  digits = 1
)


# Preview the exploratory maps.

map_Y

map_E

map_Alcohol

map_Smoke

map_Poverty

map_PM25





# ============================================================
# PART B: DISEASE RISK MAPS
# ============================================================


# 26. Create province-specific popups -------------------------

risk_popup <- paste0(
  
  "<strong>",
  htmlEscape(Thailand_leaflet$Province),
  "</strong><br>",
  
  "<hr style='margin:5px 0;'>",
  
  "Observed deaths: ",
  formatC(
    Thailand_leaflet$Y,
    format = "f",
    digits = 0,
    big.mark = ","
  ),
  
  "<br>Expected deaths: ",
  sprintf("%.2f", Thailand_leaflet$E),
  
  "<br>SMR: ",
  sprintf("%.4f", Thailand_leaflet$SMR),
  
  "<br>Posterior mean RR: ",
  sprintf("%.4f", Thailand_leaflet$Mean_RR),
  
  "<br>95% credible interval: (",
  sprintf("%.4f", Thailand_leaflet$Lower95),
  ", ",
  sprintf("%.4f", Thailand_leaflet$Upper95),
  ")",
  
  "<br>Exceedance probability: ",
  sprintf("%.4f", Thailand_leaflet$Exceedance),
  
  "<br>Risk classification: ",
  as.character(Thailand_leaflet$Risk_class),
  
  "<br>Risk rank: ",
  Thailand_leaflet$Risk_rank,
  " / 77"
  
)


# 27. Define equally spaced legend breaks ---------------------

# Equally spaced breaks avoid the Leaflet legend error
# encountered with irregularly spaced breaks.

rr_breaks <- seq(
  from = 0.50,
  to = 1.75,
  by = 0.25
)

ep_breaks <- seq(
  from = 0,
  to = 1,
  by = 0.25
)

print(rr_breaks)

print(ep_breaks)


# 28. Map A: Standardised mortality ratio ---------------------

map_SMR <- base_map() %>%
  
  addPolygons(
    
    fillColor = ~pal_rr(SMR),
    
    fillOpacity = 0.85,
    
    color = "#FFFFFF",
    
    weight = 0.7,
    
    opacity = 1,
    
    smoothFactor = 0.5,
    
    label = ~paste0(
      Province,
      ": SMR = ",
      sprintf("%.4f", SMR)
    ),
    
    popup = risk_popup,
    
    highlightOptions = highlightOptions(
      weight = 2,
      color = "#444444",
      fillOpacity = 0.95,
      bringToFront = TRUE
    )
    
  ) %>%
  
  addLegend(
    
    position = "bottomright",
    
    pal = pal_rr,
    
    values = risk_domain,
    
    bins = rr_breaks,
    
    title = "SMR",
    
    opacity = 1,
    
    labFormat = labelFormat(
      digits = 2
    )
    
  )


# 29. Map B: Posterior mean relative risk ----------------------

map_RR <- base_map() %>%
  
  addPolygons(
    
    fillColor = ~pal_rr(Mean_RR),
    
    fillOpacity = 0.85,
    
    color = "#FFFFFF",
    
    weight = 0.7,
    
    opacity = 1,
    
    smoothFactor = 0.5,
    
    label = ~paste0(
      Province,
      ": RR = ",
      sprintf("%.4f", Mean_RR)
    ),
    
    popup = risk_popup,
    
    highlightOptions = highlightOptions(
      weight = 2,
      color = "#444444",
      fillOpacity = 0.95,
      bringToFront = TRUE
    )
    
  ) %>%
  
  addLegend(
    
    position = "bottomright",
    
    pal = pal_rr,
    
    values = risk_domain,
    
    bins = rr_breaks,
    
    title = "Relative risk",
    
    opacity = 1,
    
    labFormat = labelFormat(
      digits = 2
    )
    
  )


# 30. Map C: Exceedance probability ----------------------------

map_EX <- base_map() %>%
  
  addPolygons(
    
    fillColor = ~pal_ex(Exceedance),
    
    fillOpacity = 0.85,
    
    color = "#FFFFFF",
    
    weight = 0.7,
    
    opacity = 1,
    
    smoothFactor = 0.5,
    
    label = ~paste0(
      Province,
      ": EP = ",
      sprintf("%.4f", Exceedance)
    ),
    
    popup = risk_popup,
    
    highlightOptions = highlightOptions(
      weight = 2,
      color = "#444444",
      fillOpacity = 0.95,
      bringToFront = TRUE
    )
    
  ) %>%
  
  addLegend(
    
    position = "bottomright",
    
    pal = pal_ex,
    
    values = c(0, 1),
    
    bins = ep_breaks,
    
    title = "Exceedance probability",
    
    opacity = 1,
    
    labFormat = labelFormat(
      digits = 2
    )
    
  )


# 31. Map D: Spatial risk classification -----------------------

map_CLASS <- base_map() %>%
  
  addPolygons(
    
    fillColor = ~pal_class(Risk_class),
    
    fillOpacity = 0.85,
    
    color = "#FFFFFF",
    
    weight = 0.7,
    
    opacity = 1,
    
    smoothFactor = 0.5,
    
    label = ~paste0(
      Province,
      ": ",
      Risk_class
    ),
    
    popup = risk_popup,
    
    highlightOptions = highlightOptions(
      weight = 2,
      color = "#444444",
      fillOpacity = 0.95,
      bringToFront = TRUE
    )
    
  ) %>%
  
  addLegend(
    
    position = "bottomright",
    
    colors = class_colours,
    
    labels = c(
      "Low risk (EP < 0.05)",
      "Uncertain (0.05 - 0.95)",
      "High risk (EP > 0.95)"
    ),
    
    title = "Risk classification",
    
    opacity = 1
    
  )


# Preview the disease risk maps.

map_SMR

map_RR

map_EX

map_CLASS



# ============================================================
# PART C: EXPORT INTERACTIVE MAPS
# ============================================================


# 32. Organise all Leaflet maps -------------------------------

map_list <- list(
  
  Figure1_A_Observed_deaths = map_Y,
  
  Figure1_B_Expected_deaths = map_E,
  
  Figure1_C_Alcohol = map_Alcohol,
  
  Figure1_D_Smoking = map_Smoke,
  
  Figure1_E_Poverty = map_Poverty,
  
  Figure1_F_PM25 = map_PM25,
  
  Figure3_A_SMR = map_SMR,
  
  Figure3_B_Relative_risk = map_RR,
  
  Figure3_C_Exceedance = map_EX,
  
  Figure3_D_Risk_classification = map_CLASS
  
)

stopifnot(
  length(map_list) == 10
)


# 33. Export maps as HTML widgets -----------------------------

html_files <- setNames(
  file.path(
    "figures/maps/html",
    paste0(
      names(map_list),
      ".html"
    )
  ),
  names(map_list)
)

for (nm in names(map_list)) {
  
  saveWidget(
    
    widget = map_list[[nm]],
    
    file = html_files[[nm]],
    
    selfcontained = FALSE,
    
    libdir = "leaflet_libs",
    
    background = "white"
    
  )
  
  cat(
    "HTML saved:",
    html_files[[nm]],
    "\n"
  )
  
}


# 34. Validate HTML output ------------------------------------

stopifnot(
  all(file.exists(html_files)),
  all(file.info(html_files)$size > 0)
)

print(html_files)

cat(
  "\nAll interactive HTML maps saved successfully.\n"
)



# ============================================================
# PART D: EXPORT HIGH-RESOLUTION MAP IMAGES
# ============================================================


# 35. Define PNG output paths ---------------------------------

png_files <- setNames(
  file.path(
    "figures/maps/png",
    paste0(
      names(map_list),
      ".png"
    )
  ),
  names(map_list)
)


# 36. Export maps as high-resolution PNG images ---------------

# A zoom factor of 4 produces approximately
# 1800 x 3200 pixel images from a 450 x 800 pixel widget.

for (nm in names(map_list)) {
  
  webshot(
    
    url = normalizePath(
      html_files[[nm]],
      winslash = "/",
      mustWork = TRUE
    ),
    
    file = png_files[[nm]],
    
    vwidth = map_width,
    
    vheight = map_height,
    
    selector = ".leaflet",
    
    zoom = 4,
    
    delay = 8
    
  )
  
  cat(
    "PNG saved:",
    png_files[[nm]],
    "\n"
  )
  
}


# 37. Validate PNG output -------------------------------------

stopifnot(
  all(file.exists(png_files)),
  all(file.info(png_files)$size > 0)
)


# 38. Create a map export summary -----------------------------

map_export_summary <- data.frame(
  
  Map = names(map_list),
  
  HTML_file = unname(html_files),
  
  HTML_exists = file.exists(html_files),
  
  HTML_size_KB = round(
    file.info(html_files)$size / 1024,
    2
  ),
  
  PNG_file = unname(png_files),
  
  PNG_exists = file.exists(png_files),
  
  PNG_size_KB = round(
    file.info(png_files)$size / 1024,
    2
  )
  
)

rownames(map_export_summary) <- NULL

print(map_export_summary)

write.csv(
  map_export_summary,
  "output/Map_export_summary.csv",
  row.names = FALSE
)


# 39. Save mapping settings -----------------------------------

mapping_settings <- list(
  
  Number_of_provinces = nrow(
    Thailand_leaflet
  ),
  
  Number_of_maps = length(
    map_list
  ),
  
  Map_width = map_width,
  
  Map_height = map_height,
  
  Map_bbox = map_bbox,
  
  Coordinate_reference_system = 4326,
  
  Risk_domain = risk_domain,
  
  Risk_anchors = risk_anchors,
  
  Risk_colours = risk_colours,
  
  RR_legend_breaks = rr_breaks,
  
  EP_legend_breaks = ep_breaks,
  
  Lower_EP_threshold = 0.05,
  
  Upper_EP_threshold = 0.95,
  
  Risk_class_levels = class_levels,
  
  Risk_class_colours = class_colours,
  
  PNG_zoom = 4,
  
  Screenshot_delay = 8,
  
  Leaflet_version = as.character(
    packageVersion("leaflet")
  ),
  
  sf_version = as.character(
    packageVersion("sf")
  ),
  
  webshot2_version = as.character(
    packageVersion("webshot2")
  )
  
)

saveRDS(
  mapping_settings,
  "output/Disease_mapping_settings.rds"
)

capture.output(
  print(mapping_settings),
  file = "output/Disease_mapping_settings.txt"
)


# 40. Update session information ------------------------------

capture.output(
  sessionInfo(),
  file = "sessionInfo.txt"
)


# 41. Completion message -------------------------------------

cat(
  "\n============================================\n"
)

cat(
  "Disease mapping completed successfully.\n"
)

cat(
  "Number of provinces:",
  nrow(Thailand_leaflet),
  "\n"
)

cat(
  "Number of HTML maps:",
  sum(file.exists(html_files)),
  "\n"
)

cat(
  "Number of PNG maps:",
  sum(file.exists(png_files)),
  "\n"
)

cat(
  "============================================\n"
)

# End of script