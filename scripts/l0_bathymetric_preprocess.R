# ==============================================================================
# REVIMAR-MAP: Reference Grid, Spatial Mask & Bathymetry Preprocessing (Level 1)
# Builds the exact 1 km Albers reference mask (mask.tif) from the study area,
# preprocesses GEBCO bathymetry, applies focal smoothing, and derives slope.
# ==============================================================================

# 1. Load Packages and Configuration ----
packages <- c("terra", "sf")

invisible(lapply(packages, function(pkg) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}))

# Target CRS: SIRGAS 2000 / Brazil Albers Equal Area (IBGE standard)
target_crs <- "EPSG:10857"

# Reference grid resolution (in meters) and focal filter window size (cells)
res_target   <- 1000
focal_window <- 7

# Set to TRUE to rebuild processed GEBCO bathymetry from the raw raster
reprocess_gebco <- TRUE

# Input and output paths
study_area_gpkg   <- "data/processed/vector/revimar_input.gpkg"
study_area_layer  <- "study_area"
gebco_raw_path    <- "data/raw/gebco/gebco_2026_n10.0_s-38.0_w-55.0_e-24.0_geotiff.tif"

mask_path         <- "data/processed/mask.tif"
gebco_proc_path   <- "data/processed/bathymetry_gebco.tif"
gebco_smooth_path <- "data/processed/bathymetry_gebco_smooth.tif"
slope_smooth_path <- "data/processed/bathymetry_gebco_slope_smooth.tif"

dir.create(dirname(mask_path), recursive = TRUE, showWarnings = FALSE)

# 2. Build 1 km Reference Grid and Study Area Mask ----
study_area <- read_sf(study_area_gpkg, layer = study_area_layer)

# Ensure study area is in the target CRS before snapping extent
if (st_crs(study_area) != st_crs(target_crs)) {
  study_area <- st_transform(study_area, target_crs)
}

study_vect <- vect(study_area)
e <- ext(study_vect)

# Snap extent outward to exact 1000 m multiples (origin = 0, 0)
ext_snapped <- ext(
  floor(xmin(e) / res_target) * res_target,
  ceiling(xmax(e) / res_target) * res_target,
  floor(ymin(e) / res_target) * res_target,
  ceiling(ymax(e) / res_target) * res_target
)

grid_1km <- rast(
  ext = ext_snapped,
  res = res_target,
  crs = target_crs
)

# Rasterize study area onto the exact 1 km template
study_mask <- rasterize(study_vect, grid_1km)
names(study_mask) <- "mask"

# Confirm exact resolution (1000 x 1000 m) and origin (0, 0)
print(res(study_mask))
print(origin(study_mask))
plot(study_mask, main = "Study Area Reference Mask (1 km)")

writeRaster(
  study_mask,
  mask_path,
  datatype  = "INT1U",
  overwrite = TRUE
)

# 3. Preprocess GEBCO Bathymetry ----
if (reprocess_gebco || !file.exists(gebco_proc_path)) {
  bat_raw <- rast(gebco_raw_path)
  
  # Project directly onto the 1 km mask template and retain marine depths (<= 0 m)
  bat <- project(bat_raw, study_mask, method = "bilinear")
  bat <- clamp(bat, upper = 0)
  bat <- mask(bat, study_mask)
  
  writeRaster(bat, gebco_proc_path, overwrite = TRUE)
} else {
  bat <- rast(gebco_proc_path)
}

plot(bat, main = "Bathymetry (GEBCO, 1 km)")

# 4. Bathymetric Smoothing ----
# Apply 7x7 focal mean filter to attenuate high-frequency noise before morphometry
bat_smooth <- focal(bat, w = focal_window, fun = "mean", na.rm = TRUE)

plot(bat_smooth, main = "Smoothed Bathymetry (GEBCO)")
writeRaster(bat_smooth, gebco_smooth_path, overwrite = TRUE)

# 5. Morphometric Derivatives (Slope) ----
# Slope in degrees distinguishes flat plains (shelves/basins) from steep slopes
slope_deg <- terrain(bat_smooth, v = "slope", unit = "degrees")
plot(slope_deg, main = "Bathymetric Slope (Degrees)")

## 5.1. Focal Maximum Filter ----
# Highlight steep structural breaks (shelf break and continental slope)
slope_deg_max <- focal(slope_deg, w = focal_window, fun = "max", na.rm = TRUE)

plot(slope_deg_max, main = "Focal Max Slope (7x7 Window)")
writeRaster(slope_deg_max, slope_smooth_path, overwrite = TRUE)
