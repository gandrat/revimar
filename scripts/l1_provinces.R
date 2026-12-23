# ==============================================================================
# REVIMAR-MAP: Oceanic Provinces Classification & Export (Level 1)
# Applies sequential map algebra on smoothed GEBCO bathymetry and slope,
# integrates seamounts, filters noise (sieve), embeds RAT/CLUT metadata, and
# exports Level 1 products (8-bit GeoTIFF, GeoPackage, EN/PT QML, and GeoJSON).
# ==============================================================================

# 1. Load Packages and Configuration ----
packages <- c("terra", "sf", "rmapshaper")

invisible(lapply(packages, function(pkg) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}))

# 2. Load input data ----
bat<-rast('data/processed/bathymetry_gebco.tif')
slope_deg<-rast('data/processed/bathymetry_gebco_slope_smooth.tif')
# 3. Apply the Classification Logic (Sequential Map Algebra) ----

benthic_zones <- rast(bat)
values(benthic_zones) <- NA

# Fill 1-pixel edge NAs created by terrain(slope) without expanding outside the bat mask
slope_clean <- focal(slope_deg, w = 3, fun = "mean", na.policy = "only", na.rm = TRUE)
slope_clean <- mask(slope_clean, bat)

## Class 4: Abyssal Plain / Ocean Basin ----
# Everything deeper than -5000 m, regardless of minor slope variations
benthic_zones[is.na(benthic_zones) & bat <= -5000] <- 4

## Class 1: Continental Shelf (Plataforma Continental) ----
# Everything shallower than the shelf break
benthic_zones[bat >= -250 & slope_clean < 0.5] <- 1
benthic_zones[bat >= -90] <- 1

## Class 2: Continental Slope (Talude Continental) ----
# Intermediate depths with a steep gradient
benthic_zones[is.na(benthic_zones) & bat >= -2500] <- 2
benthic_zones[is.na(benthic_zones) & slope_clean >= 0.5 & bat >= -3500] <- 2

## Class 3: Continental Rise (Sopé Continental) ----
# Close the gap: gentle areas between -2500 m and -3500 m (including slope < 0.08 deg)
benthic_zones[is.na(benthic_zones) & !is.na(bat) & bat > -3500] <- 3
# Deeper rise sectors (-5000 < bat <= -3500) that still maintain a gentle gradient
benthic_zones[is.na(benthic_zones) & slope_clean >= 0.08] <- 3

## Class 4 (Remaining): Abyssal Plain / Ocean Basin ----
# Flat areas deeper than or equal to -3500 m (slope < 0.08 deg)
benthic_zones[is.na(benthic_zones) & !is.na(bat) & bat <= -3500] <- 4

# Verify zero remaining unclassified ocean pixels
print(global(!is.na(bat) & is.na(benthic_zones), "sum", na.rm = TRUE))
plot(benthic_zones)

# 4. Adding seamounts ----
# Load the seamounts shapefile  generated in QGIS
seamounts_vec <- read_sf('data/processed/vector/revimar_input.gpkg',layer='seamounts')
seamounts_vec<-st_transform(seamounts_vec,10857)
seamounts_rast <- rasterize(seamounts_vec, benthic_zones, field = 5, background = NA)
plot(seamounts_rast)

benthic_zones<-cover(seamounts_rast,benthic_zones)
plot(benthic_zones)

#5. Noize Reduction-----------

## Sieve: Filter small polygons--------
pixels_tresholds <- 5000
benthic_zones_m <- terra::sieve(benthic_zones, 
                                threshold = pixels_tresholds, 
                                directions = 8)
plot(benthic_zones_m)
plot(benthic_zones)

## Focal filter---------

# focal_window <- matrix(1, nrow = 21, ncol = 21)
# benthic_zones_m <- focal(benthic_zones_m, w = focal_window, fun = 'modal', na.rm = TRUE)
# plot(benthic_zones_m)


benthic_zones_m<-cover(seamounts_rast,benthic_zones_m)

benthic_zones_c <- terra::sieve(benthic_zones_m,
                                threshold = 60000,
                                directions = 8)
plot(benthic_zones_c)
benthic_zones_final <- cover(seamounts_rast, benthic_zones_c)
plot(benthic_zones_final)


#6. Color table -------------- 
color_table_geo <- data.frame(
  value = c(1, 2, 3, 4, 5),
  color = c(
    "#00FFFF",  # 1: Continental Shelf (Cyan - representing shallow water)
    "#FFA500",  # 2: Continental Slope (Orange - representing steep transition)
    "#FFD700",   # 3: Continental Rise (Gold - representing gentle sediment accumulation at the base of the slope)
    "#000050",  # 4: Oceanic Basin (Navy - representing deep abyssal areas)
    "#FF4500"  # 5: Seamounts (Red - highlighting isolated topographic peaks)
  )
)

# The coltab() function embeds these colors directly into the raster's metadata
coltab(benthic_zones_final) <- color_table_geo

# Create the new, simplified Raster Attribute Table (RAT)
habitat_table <- data.frame(
  id = c(1, 2, 3, 4, 5),
  Province = c(
    "A. Continental Shelf",
    "B. Slope",
    "C. Continental Rise",
    "D. Oceanic Basin",
    "E. Seamount"
  )
)

write.csv(habitat_table,'outputs/l1_color_table.csv')
levels(benthic_zones_final) <- habitat_table


plot(benthic_zones_final)


# 7. Export the final classified product ----
# Generate final cartographic visualization

jpeg(filename = "figures/l1_benthic_habitats.jpg", 
     width = 40, height = 45, units = "cm", res = 300)

plot(benthic_zones_final, 
     main     = "Benthic Habitats of the Brazilian Margin (L1)",
     mar      = c(3, 3, 3, 26),
     cex.main = 2,
     plg      = list(cex = 1.3))

dev.off()

writeRaster(
  benthic_zones_final,
  "outputs/raster/l1_benthic_provinces.tif",
  datatype  = "INT1U",
  overwrite = TRUE,
  gdal      = c("COMPRESS=DEFLATE")
)

# 8. Vector Conversion and Identical Symbology Export (GPKG + EN/PT QML) ----
# Build bilingual reference table matching the exact L1 raster RAT and palette
l1_reference <- data.frame(
  id         = habitat_table$id,
  habitat_en = habitat_table$Province,
  habitat_pt = c(
    "A. Plataforma Continental",
    "B. Talude",
    "C. Sopé Continental",
    "D. Bacia Oceânica",
    "E. Monte Submarino"
  ),
  color = color_table_geo$color,
  stringsAsFactors = FALSE
)

# Convert raster to dissolved polygons and split into singlepart geometries
l1_vec <- as.polygons(benthic_zones_final, dissolve = TRUE)
l1_vec <- disagg(l1_vec)

# Attach standardized bilingual columns preserving exact geometry row order
idx <- match(as.character(l1_vec$Province), l1_reference$habitat_en)
attr_df <- l1_reference[idx, c("id", "habitat_en", "habitat_pt", "color")]
rownames(attr_df) <- NULL
values(l1_vec) <- attr_df

# Verify table structure in the R console (id, habitat_en, habitat_pt, color)
print(head(as.data.frame(l1_vec)))

# Insert L1 layer into the unified GeoPackage without erasing L2 and L3
gpkg_out <- "outputs/vector/revimar_benthic_habitats.gpkg"

if (file.exists(gpkg_out)) {
  writeVector(
    l1_vec,
    filename  = gpkg_out,
    layer     = "l1_benthic_provinces",
    insert    = TRUE,
    overwrite = TRUE
  )
} else {
  writeVector(
    l1_vec,
    filename  = gpkg_out,
    layer     = "l1_benthic_provinces",
    overwrite = TRUE
  )
}

# Verify all layers inside the unified GeoPackage
print(vector_layers(gpkg_out))

# Helper function to generate a QGIS-compatible categorized QML style (3.4+)
build_qgis_qml <- function(rat_df,
                           attr_field  = "id",
                           label_field = "habitat_en",
                           color_field = "color") {
  rat_df <- rat_df[order(rat_df[[attr_field]]), ]
  n <- nrow(rat_df)
  
  categories_xml <- character(n)
  symbols_xml    <- character(n)
  
  for (i in seq_len(n)) {
    sym_idx <- i - 1
    val     <- rat_df[[attr_field]][i]
    lbl     <- rat_df[[label_field]][i]
    rgb_val <- col2rgb(rat_df[[color_field]][i])
    rgba    <- paste(rgb_val[1], rgb_val[2], rgb_val[3], 255, sep = ",")
    
    categories_xml[i] <- sprintf(
      '      <category value="%s" label="%s" symbol="%d" render="true"/>',
      val, lbl, sym_idx
    )
    
    symbols_xml[i] <- sprintf(paste0(
      '      <symbol type="fill" name="%d" alpha="1" clip_to_extent="1">\n',
      '        <layer class="SimpleFill" pass="0" enabled="1" locked="0">\n',
      '          <prop k="color" v="%s"/>\n',
      '          <prop k="outline_style" v="no"/>\n',
      '          <prop k="style" v="solid"/>\n',
      '        </layer>\n',
      '      </symbol>'
    ), sym_idx, rgba)
  }
  
  paste0(
    '<!DOCTYPE qgis PUBLIC \'http://mrcc.com/qgis.dtd\' \'SYSTEM\'>\n',
    '<qgis styleCategories="Symbology" version="3.4.0">\n',
    '  <renderer-v2 type="categorizedSymbol" attr="', attr_field,
    '" forceraster="0" enableorderby="0" symbollevels="0">\n',
    '    <categories>\n',
    paste(categories_xml, collapse = "\n"), '\n',
    '    </categories>\n',
    '    <symbols>\n',
    paste(symbols_xml, collapse = "\n"), '\n',
    '    </symbols>\n',
    '  </renderer-v2>\n',
    '</qgis>\n'
  )
}

# Export English and Portuguese QML files (UTF-8 encoded to preserve accents)
qml_l1_en <- build_qgis_qml(l1_reference, attr_field = "id", label_field = "habitat_en")
writeLines(enc2utf8(qml_l1_en), "outputs/vector/l1_benthic_provinces.qml", useBytes = TRUE)

qml_l1_pt <- build_qgis_qml(l1_reference, attr_field = "id", label_field = "habitat_pt")
writeLines(enc2utf8(qml_l1_pt), "outputs/vector/l1_benthic_provinces_pt.qml", useBytes = TRUE)


# 9. Web-Ready Vector Export (WGS 84 GeoJSON for SeaSketch / Mapbox) ----
l1_wgs84 <- project(l1_vec, "EPSG:4326")

if (requireNamespace("rmapshaper", quietly = TRUE)) {
  l1_web_sf <- sf::st_as_sf(l1_wgs84)
  l1_web_sf <- rmapshaper::ms_simplify(
    l1_web_sf,
    keep        = 0.10,
    keep_shapes = TRUE
  )
  sf::st_write(
    l1_web_sf,
    "outputs/web/l1_benthic_provinces_web.geojson",
    delete_dsn = TRUE,
    quiet      = TRUE
  )
} else {
  writeVector(
    l1_wgs84,
    "outputs/web/l1_benthic_provinces_web.geojson",
    filetype  = "GeoJSON",
    overwrite = TRUE
  )
}

