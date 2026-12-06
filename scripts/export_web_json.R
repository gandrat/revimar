# ==============================================================================
# REVIMAR Benthic Habitats: Web & Mapbox Deployment Exports
# Exports Mapbox GL JSON styles (L1-L3, PT/EN), zipped Shapefile for legacy
# Mapbox upload, and 8-bit RGB/RGBA GeoTIFFs (EPSG:3857) for L3.
# ==============================================================================

# 1. Load Packages ----
library(terra)
library(sf)
library(jsonlite)

# 2. Configuration and Paths ----
# Input files
gpkg_path      <- "outputs/revimar_benthic_habitats.gpkg"
l3_web_geojson <- "outputs/l3_benthic_habitats_substrate_web.geojson"
l3_rast_in     <- "outputs/l3_benthic_habitats_substrate.tif"

# Output directories
styles_out_dir <- "outputs/mapbox_styles"
shp_out_dir    <- "outputs/l3_web_shp"

dir.create(styles_out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(shp_out_dir, showWarnings = FALSE, recursive = TRUE)

# Output files
l3_shp_file <- file.path(shp_out_dir, "l3_benthic_habitats_substrate_web.shp")
l3_shp_zip  <- "outputs/l3_benthic_habitats_substrate_web_shp.zip"
l3_rgb_out  <- "outputs/l3_benthic_habitats_substrate_rgb_3857.tif"
l3_rgba_out <- "outputs/l3_benthic_habitats_substrate_rgba_3857.tif"

# Target layers for Mapbox GL style export
layers_to_export <- c(
  "l1_benthic_provinces",
  "l2_biological_zones",
  "l3_benthic_habitats_substrate"
)

# 3. Helper Functions ----
export_mapbox_symbology <- function(gpkg, layer_name, out_dir, lang = c("pt", "en")) {
  lang      <- match.arg(lang)
  label_col <- paste0("habitat_", lang)
  
  v  <- terra::vect(gpkg, layer = layer_name)
  df <- as.data.frame(v)
  
  # Detect numeric ID column dynamically (handles ID_8bit, ID, and id)
  id_col <- intersect(c("ID_8bit", "ID", "id"), names(df))[1]
  if (is.na(id_col)) {
    stop(sprintf(
      "No ID column found in layer '%s'. Available columns: %s",
      layer_name, paste(names(df), collapse = ", ")
    ))
  }
  
  # Extract unique class-color lookup table sorted by ID
  lut <- unique(df[, c(id_col, label_col, "color")])
  lut <- lut[order(lut[[id_col]]), ]
  
  # Build Mapbox GL 'match' expression
  match_expr <- list("match", list("get", label_col))
  for (i in seq_len(nrow(lut))) {
    match_expr <- c(
      match_expr,
      list(as.character(lut[[label_col]][i]), as.character(lut$color[i]))
    )
  }
  # Fallback color required by Mapbox Style Specification
  match_expr <- c(match_expr, list("#cccccc"))
  
  # Export standalone formula (for Mapbox Studio -> Fill Color -> Formula)
  formula_file <- file.path(out_dir, sprintf("%s_%s_formula.json", layer_name, lang))
  writeLines(
    enc2utf8(jsonlite::toJSON(match_expr, auto_unbox = TRUE, pretty = TRUE)),
    formula_file,
    useBytes = TRUE
  )
  
  # Export full Mapbox GL fill layer definition (for SeaSketch / Mapbox GL JS)
  layer_style <- list(
    id    = paste0(layer_name, "_", lang),
    type  = "fill",
    paint = list(
      `fill-color`         = match_expr,
      `fill-opacity`       = 1,
      `fill-outline-color` = "rgba(0, 0, 0, 0)",
      `fill-antialias`     = FALSE
    )
  )
  
  layer_file <- file.path(out_dir, sprintf("%s_%s_layer.json", layer_name, lang))
  writeLines(
    enc2utf8(jsonlite::toJSON(layer_style, auto_unbox = TRUE, pretty = TRUE)),
    layer_file,
    useBytes = TRUE
  )
  
  invisible(list(formula = formula_file, layer = layer_file))
}

# 4. Export Mapbox GL Style Expressions (PT & EN) ----
for (lyr in layers_to_export) {
  export_mapbox_symbology(gpkg_path, lyr, out_dir = styles_out_dir, lang = "pt")
  export_mapbox_symbology(gpkg_path, lyr, out_dir = styles_out_dir, lang = "en")
}

message("Mapbox JSON files exported to: ", styles_out_dir)

# 5. Export L3 Web Vector as Zipped Shapefile (Legacy Mapbox Upload) ----
l3_web <- st_read(l3_web_geojson, quiet = TRUE)

st_write(
  l3_web,
  l3_shp_file,
  delete_layer  = TRUE,
  layer_options = "ENCODING=UTF-8",
  quiet         = TRUE
)

if (file.exists(l3_shp_zip)) unlink(l3_shp_zip)

l3_shp_files <- list.files(
  shp_out_dir,
  pattern    = "^l3_benthic_habitats_substrate_web\\.",
  full.names = TRUE
)

zip(
  zipfile = l3_shp_zip,
  files   = l3_shp_files,
  flags   = "-j"
)

message("Zipped Shapefile exported to: ", l3_shp_zip)

# 6. Convert L3 Categorical Raster to 8-bit RGB / RGBA (EPSG:3857) ----

## 6.1 Load and Reproject Categorical Raster ----
l3_rast <- rast(l3_rast_in)
stopifnot(has.colors(l3_rast))

# Project before RGB conversion to keep class boundaries sharp
l3_3857 <- project(l3_rast, "EPSG:3857", method = "near")

# Strip factor levels (RAT) while keeping the color table for colorize()
l3_ct <- coltab(l3_rast)[[1]]
levels(l3_3857) <- NULL
coltab(l3_3857) <- l3_ct

## 6.2 Export 3-Band 8-bit RGB GeoTIFF ----
l3_rgb <- colorize(l3_3857, to = "rgb", alpha = FALSE)
# plot(l3_rgb)

writeRaster(
  l3_rgb,
  filename  = l3_rgb_out,
  datatype  = "INT1U",
  NAflag    = 0,
  overwrite = TRUE,
  gdal      = c("COMPRESS=DEFLATE", "TILED=YES", "PHOTOMETRIC=RGB")
)

## 6.3 Export 4-Band 8-bit RGBA GeoTIFF (Clean Transparency) ----
alpha_band     <- ifel(is.na(l3_3857), 0, 255)
l3_rgba        <- c(subst(l3_rgb, NA, 0), alpha_band)
names(l3_rgba) <- c("red", "green", "blue", "alpha")

writeRaster(
  l3_rgba,
  filename  = l3_rgba_out,
  datatype  = "INT1U",
  NAflag    = NA,
  overwrite = TRUE,
  gdal      = c("COMPRESS=DEFLATE", "TILED=YES", "PHOTOMETRIC=RGB", "ALPHA=YES")
)

message("RGB and RGBA GeoTIFFs exported to: ", dirname(l3_rgb_out))