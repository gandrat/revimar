## Export Mapbox GL Style Expressions (JSON) for REVIMAR L1, L2, and L3 (PT & EN)

library(terra)
library(jsonlite)

# 1. Configuration and Output Directory ----
gpkg_path <- "outputs/revimar_benthic_habitats.gpkg"
out_dir   <- "outputs/mapbox_styles"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

layers_to_export <- c(
  "l1_benthic_provinces",
  "l2_biological_zones",
  "l3_benthic_habitats_substrate"
)

# 2. Helper Function to Build Mapbox GL Match Expression & Layer JSON ----
export_mapbox_symbology <- function(gpkg, layer_name, lang = c("pt", "en")) {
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
  
  # 2.1 Export standalone formula (for Mapbox Studio -> Fill Color -> Formula)
  formula_file <- file.path(out_dir, sprintf("%s_%s_formula.json", layer_name, lang))
  writeLines(
    enc2utf8(jsonlite::toJSON(match_expr, auto_unbox = TRUE, pretty = TRUE)),
    formula_file,
    useBytes = TRUE
  )
  
  # 2.2 Export full Mapbox GL fill layer definition (for SeaSketch / Mapbox GL JS)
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

# 3. Generate JSON Files for All Layers (PT and EN) ----
for (lyr in layers_to_export) {
  export_mapbox_symbology(gpkg_path, lyr, lang = "pt")
  export_mapbox_symbology(gpkg_path, lyr, lang = "en")
}

cat("Mapbox JSON files exported to:", out_dir, "\n")


library(sf)

shp_dir <- "outputs/l3_web_shp"
dir.create(shp_dir, showWarnings = FALSE, recursive = TRUE)

l3_web <- st_read("outputs/l3_benthic_habitats_substrate_web.geojson", quiet = TRUE)
st_write(
  l3_web,
  file.path(shp_dir, "l3_benthic_habitats_substrate_web.shp"),
  delete_layer  = TRUE,
  layer_options = "ENCODING=UTF-8",
  quiet         = TRUE
)

shp_files <- list.files(shp_dir, full.names = TRUE)
zip(
  zipfile = "outputs/l3_benthic_habitats_substrate_web_shp.zip",
  files   = shp_files,
  flags   = "-j"
)
