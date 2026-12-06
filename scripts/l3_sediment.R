## Final Benthic Habitat Integration & Cartography Script (L3)
## Integrates EUNIS 4-class sediment model + Biogenic layer with L2 biological zones

packages <- c('terra', 'sf','dplyr','rmapshaper')

# Dynamically check, install, and load required packages
package.check <- lapply(packages, FUN = function(x) {
  if (!require(x, character.only = TRUE)) {
    install.packages(x, dependencies = TRUE)
    library(x, character.only = TRUE)
  }
})

crs_albers_brasil <- "+proj=aea +lat_0=-12 +lon_0=-54 +lat_1=-2 +lat_2=-22 +x_0=5000000 +y_0=10000000 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs"

# 1. Load Data and Align Spatial Grids ----
geom_photic <- rast('outputs/l2_biological_zones.tif')
sediments   <- rast('data/processed/sediment_folk_classification_5classes.tif') 
sediments   <- project(sediments, geom_photic, method = 'near')

# 2. Map Algebra (L2 Zones x Substrate Intersection) ----
# Shelf (1, 2) and shallow Seamounts (7, 8) receive sediment IDs (1 to 5).
# Deep-water features (3, 4, 5, 6, 9) remain multiplied by 100 without sediment overlay.
habitats_raw <- ifel(
  geom_photic %in% c(1, 2, 7, 8), 
  (geom_photic * 100) + sediments, 
  geom_photic * 100
)

# 3. Construct Master Reference Table (Habitat Names EN/PT & Color Scheme) ----
# Structural photic zones that receive sediment data
base_zones <- data.frame(
  Zone_ID      = c(1, 2, 7, 8),
  Prefix       = c("A1", "A2", "E1", "E2"),
  Zone_Name    = c("Euphotic Shelf", "Mesophotic Shelf", "Euphotic Seamount", "Mesophotic Seamount"),
  Zone_Name_PT = c("Plataforma Eufótica", "Plataforma Mesofótica", "Monte Submarino Eufótico", "Monte Submarino Mesofótico"),
  Gender_PT    = c("f", "f", "m", "m"),
  Geo_Hex      = c("#00FFFF", "#00688B", "#FF4500", "#8B0000")
)

# EUNIS modified sediment classes + Biogenic
folk_classes <- data.frame(
  Sed_ID        = 1:5,
  Letter        = letters[1:5],
  Sed_Name      = c("Coarse", "Mixed", "Sand", "Mud", "Biogenic"),
  Sed_Name_PT_F = c("de Sedimento Grosso", "de Sedimento Misto", "Arenosa", "Lamosa", "Biogênica"),
  Sed_Name_PT_M = c("de Sedimento Grosso", "de Sedimento Misto", "Arenoso", "Lamoso", "Biogênico"),
  Sed_Hex       = c("#B95246", "#C68F8A", "#F6D173", "#7F9953", "#FF69B4")
)

# Mathematical color blending function
mix_colors <- function(c1, c2, weight = 0.6) {
  rgb1 <- col2rgb(c1)
  rgb2 <- col2rgb(c2)
  mixed <- round(rgb1 * (1 - weight) + rgb2 * weight)
  rgb(mixed[1], mixed[2], mixed[3], maxColorValue = 255)
}

# Shallow combinations with substrate (IDs: 101 to 805)
shallow_table <- expand.grid(Zone_ID = c(1, 2, 7, 8), Sed_ID = 1:5) %>%
  left_join(base_zones, by = "Zone_ID") %>%
  left_join(folk_classes, by = "Sed_ID") %>%
  rowwise() %>%
  mutate(
    id       = (Zone_ID * 100) + Sed_ID,
    habitat_en = paste0(Prefix, Letter, ". ", Sed_Name, " ", Zone_Name),
    Sed_PT       = ifelse(Gender_PT == "f", Sed_Name_PT_F, Sed_Name_PT_M),
    habitat_pt   = paste0(Prefix, Letter, ". ", Zone_Name_PT, " ", Sed_PT),
    color        = mix_colors(Geo_Hex, Sed_Hex, weight = 0.6)
  ) %>%
  ungroup() %>%
  select(id, habitat_en, habitat_pt, color)

# Deep-water features without substrate data (IDs: 300 to 900)
deep_table <- data.frame(
  id       = c(300, 400, 500, 600, 900),
  habitat_en = c("B3. Bathyal Slope",
                   "C3. Bathyal Continental Rise",
                   "C4. Abyssal Continental Rise",
                   "D4. Abyssal Oceanic Basin",
                   "E3. Bathyal Seamount"),
  habitat_pt   = c("B3. Talude Batial",
                   "C3. Sopé Continental Batial",
                   "C4. Sopé Continental Abissal",
                   "D4. Bacia Oceânica Abissal",
                   "E3. Monte Submarino Batial"),
  color        = c("#FFA500", "#FFD700", "#B8860B", "#000050", "#8C3100")
)

# Unified theoretical master table
master_table <- bind_rows(shallow_table, deep_table) %>%
  arrange(id)

# 4. Filter Active Map IDs and Map to 8-bit Sequential IDs (1 to N) ----
present_ids <- freq(habitats_raw)$value

final_rat <- master_table %>%
  filter(id %in% present_ids) %>%
  mutate(ID_8bit = row_number())

# 5. Direct 8-bit Reclassification and Metadata Attachment ----
# Reclassification matrix: Column 1 = id, Column 2 = ID_8bit
rcl_mat <- as.matrix(final_rat[, c("id", "ID_8bit")])
habitats_8bit <- classify(habitats_raw, rcl_mat, others = NA)

# Convert to categorical SpatRaster and attach RAT and Color Palette
habitats_8bit <- as.factor(habitats_8bit)
levels(habitats_8bit) <- data.frame(ID = final_rat$ID_8bit, habitat_en = final_rat$habitat_en)
coltab(habitats_8bit) <- data.frame(value = final_rat$ID_8bit, color = final_rat$color)
plot(habitats_8bit)
# 6. Data Export and Cartographic Output ----
# Export native 8-bit GeoTIFF with embedded color palette
writeRaster(
  habitats_8bit, 
  'outputs/l3_benthic_habitats_substrate.tif', 
  datatype  = "INT1U", 
  overwrite = TRUE
)


# Generate final cartographic visualization
jpeg(filename = "figures/l3_benthic_habitats.jpg", 
     width = 40, height = 45, units = "cm", res = 300)

plot(habitats_8bit, 
     main     = "Benthic Habitats of the Brazilian Margin (L3)",
     col      = final_rat$color,
     mar      = c(3, 3, 3, 26),
     cex.main = 2,
     plg      = list(cex = 1.3))

dev.off()

# 7. Vector Conversion and Identical Symbology Export (GPKG + EN/PT QML) ----
l3_vec <- as.polygons(habitats_8bit, dissolve = TRUE)
l3_vec <- disagg(l3_vec)

l3_vec <- merge(
  l3_vec,
  final_rat,
  by  = "habitat_en",
  all.x = TRUE
)

# Reorder attribute columns cleanly (including Portuguese labels)
l3_vec <- l3_vec[, c("ID_8bit", "id", "habitat_en", "habitat_pt", "color")]

# Export native GeoPackage
gpkg_out <- "outputs/revimar_benthic_habitats.gpkg"

writeVector(l3_vec, 
            gpkg_out, 
            layer = "l3_benthic_habitats_substrate", 
            insert = TRUE, 
            overwrite=T)

# Helper function to generate a QGIS-compatible categorized QML style (3.4+)
build_qgis_qml <- function(rat_df,
                           attr_field  = "ID_8bit",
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

# Export English QML (auto-loaded by QGIS with the GPKG)
qml_en <- build_qgis_qml(final_rat, label_field = "habitat_en")
writeLines(enc2utf8(qml_en), "outputs/l3_benthic_habitats_substrate.qml", useBytes = TRUE)

# Export Portuguese QML (UTF-8 encoded to preserve accents)
qml_pt <- build_qgis_qml(final_rat, label_field = "habitat_pt")
writeLines(enc2utf8(qml_pt), "outputs/l3_benthic_habitats_substrate_pt.qml", useBytes = TRUE)

# 8. Web-Ready Vector Export (WGS 84 GeoJSON for SeaSketch / Mapbox) ----
# Reproject to WGS 84 (EPSG:4326) required by GeoJSON and web mapping platforms
habitats_wgs84 <- project(l3_vec, "EPSG:4326")

geojson_out <- "outputs/l3_benthic_habitats_substrate_web.geojson"
if (file.exists(geojson_out)) unlink(geojson_out)

# Topology-preserving simplification to reduce file size and pixel stair-stepping
if (requireNamespace("sf", quietly = TRUE) && requireNamespace("rmapshaper", quietly = TRUE)) {
  habitats_web_sf <- sf::st_as_sf(habitats_wgs84)
  habitats_web_sf <- rmapshaper::ms_simplify(
    habitats_web_sf,
    keep        = 0.10,
    keep_shapes = TRUE
  )
  sf::st_write(
    habitats_web_sf,
    geojson_out,
    delete_dsn = TRUE,
    quiet      = TRUE
  )
} else {
  writeVector(
    habitats_wgs84,
    geojson_out,
    filetype  = "GeoJSON",
    overwrite = TRUE
  )
}
