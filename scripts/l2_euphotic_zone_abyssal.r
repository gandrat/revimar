## Light Penetration (Euphotic Zone) Script
## Deriving benthic light availability from CMEMS NetCDF data and combining with Geomorphology

# 1. Loading Packages and Data ----
packages <- c('terra', 'sf','dplyr','ggplot2','scales','rmapshaper')

# Dynamically check, install, and load required packages
package.check <- lapply(packages, FUN = function(x) {
  if (!require(x, character.only = TRUE)) {
    install.packages(x, dependencies = TRUE)
    library(x, character.only = TRUE)
  }
})

# 1. Load the base rasters (Provinces and Bathymetry) ----
crs_albers_brasil <- "+proj=aea +lat_0=-12 +lon_0=-54 +lat_1=-2 +lat_2=-22 +x_0=5000000 +y_0=10000000 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs"

l1 <- rast('outputs/l1_benthic_provinces.tif')
plot(l1, main = "L1 Benthic Provinces")

bat <- rast('data/processed/bathymetry_gebco.tif')


# 2. Temporal Aggregation of Zeu ----
# # Load the Copernicus CMEMS Euphotic Depth (Zeu) NetCDF file.
# zeu <- rast('data/raw/cmems_zeu/cmems_mod_glo_bgc_my_0.083deg-lmtl_P1D-i_1773341382551.nc')

# Calculate the cell-wise median across all time layers to get a climatological baseline
# zeu_med <- median(zeu, na.rm = TRUE)

# 3. Spatial Alignment (Resampling and Cropping) ----
# Project to Albers Equal Area and mask to match bathymetry exactly
# zeu_med <- project(zeu_med, l1)
# zeu_med <- mask(zeu_med, bat)
# plot(zeu_med)
# writeRaster(zeu_med, 'data/processed/zeu_cmems_2024.tif', overwrite = TRUE)

# 4. Defining the Euphotic Benthos ----
# Create a boolean mask to identify where sunlight reaches the seafloor.
zeu_med<-rast('data/processed/zeu_cmems_2024.tif')
zeu_med<-project(zeu_med,bat)
zeu_med <- mask(zeu_med, bat)
zeu_bat <- zeu_med >= (bat * -1)
plot(zeu_bat, main = "Light Reaches Bottom (Euphotic)")
writeRaster(zeu_bat, 'data/processed/zeu_boolean.tif', overwrite = TRUE)


zeu_bat<-rast('data/processed/zeu_boolean.tif')

# Convert the TRUE/FALSE boolean raster into numeric 1 (Euphotic) and 0 (Aphotic)
zeu_bat_num <- ifel(zeu_bat, 1, 0)

# 5. Overlapping with Provinces (Habitat Zones) ----
# Combine the rasters to create unique two-digit IDs.
# Geomorphology L1 (1 to 5) * 10 + Photic Zone (0 or 1)
# 1=Shelf, 2=Slope, 3=Rise, 4=Basin, 5=Seamount
geom_photic <- (l1 * 10) + zeu_bat_num

# 6. Reclassification and Deep Water Stratification ----

## 6.1 Initial Photic Clean-up
# Force Slope (20/21), Rise (30/31), and Basin (40/41) to drop the euphotic distinction.
reclass_matrix <- matrix(c(
  10, 10,  # Aphotic Shelf    -> Aphotic Shelf
  11, 11,  # Euphotic Shelf   -> Euphotic Shelf
  20, 20,  # Aphotic Slope    -> Continental Slope
  21, 20,  # Euphotic Slope   -> Continental Slope
  30, 30,  # Aphotic Rise     -> Continental Rise
  31, 30,  # Euphotic Rise    -> Continental Rise
  40, 40,  # Aphotic Basin    -> Oceanic Basin
  41, 40,  # Euphotic Basin   -> Oceanic Basin
  50, 50,  # Aphotic Seamount -> Aphotic Seamount
  51, 51   # Euphotic Seamount-> Euphotic Seamount
), ncol = 2, byrow = TRUE)

geom_photic <- classify(geom_photic, reclass_matrix)

## 6.2 Isolating Abyssal vs Bathyal Zones (Threshold: -3500m)
# We separate the deep features into Bathyal (> -2000m) and Abyssal (<= -2000m)
# 20 = Bathyal Slope, 22 = Abyssal Slope
geom_photic <- ifel(geom_photic == 20 & bat <= -4000, 22, geom_photic)

# 30 = Bathyal Rise, 32 = Abyssal Rise
geom_photic <- ifel(geom_photic == 30 & bat <= -4000, 32, geom_photic)

# 40 = Bathyal Basin, 42 = Abyssal Basin
geom_photic <- ifel(geom_photic == 40 & bat <= -4000, 42, geom_photic)

## 6.3 Isolating Deep Seamounts (Depth < -200m)
geom_photic <- ifel(geom_photic %in% c(50, 51) & bat < -200, 52, geom_photic)


# 7. Sequential ID Reclassification Matrix ----
# Map the logical IDs to a sequential 1 to 11 ID for the final legend
alpha_matrix <- matrix(c(
  11, 1,   
  10, 2,  
  20, 3,  
  22, 3,  # Merge with B3. Bathyal Continental Slope
  30, 4,   
  32, 5,   
  40, 6,   # Merge with D4. Abyssal Oceanic Basin
  42, 6,   
  51, 7,   
  50, 8,  
  52, 9   
), ncol = 2, byrow = TRUE)

geom_photic_id <- classify(geom_photic, alpha_matrix)

# 8. Raster Attribute Table (RAT) ----
geom_photic_id <- as.factor(geom_photic_id)

habitat_table <- data.frame(
  id = 1:9,
  habitat_en = c(
    "A1. Euphotic Shelf",
    "A2. Mesophotic Shelf",
    "B3. Bathyal Slope",
    "C3. Bathyal Continental Rise",
    "C4. Abyssal Continental Rise",
    "D4. Abyssal Oceanic Basin",
    "E1. Euphotic Seamount",
    "E2. Mesophotic Seamount",
    "E3. Bathyal Seamount"
  )
)

levels(geom_photic_id) <- habitat_table

# 9. Defining the Color Palette ----
color_table <- data.frame(
  value = 1:9,
  color = c(
    "#00FFFF",  # 1: A1. Euphotic Shelf (Cyan)
    "#00688B",  # 2: A2. Mesophotic Shelf (Deep Sky Blue)
    "#FFA500",  # 3: B3. Bathyal Slope (Orange)
    "#FFD700",  # 4: C5. Bathyal Rise (Gold)
    "#B8860B",  # 5: C6. Abyssal Rise (Dark Goldenrod)
    "#000050",  # 6: C8. Abyssal Basin (Navy)
    "#FF4500",  # 7: D1. Euphotic Seamount (Orange Red)
    "#b50000",  # 8: D2. Mesophotic Seamount (Dark Red)
    "#8c3100"   # 9: D3. Bathyal/Abyssal Seamount (Indigo)
  )
)

coltab(geom_photic_id) <- color_table
plot(geom_photic_id, main = "Benthic Habitats of the Brazilian Margin (L2)")


# 10. Statistical Summary and Export (km²) ----
photic_summary <- as.data.frame(freq(geom_photic_id))
# Ensure the value column is treated as integer for joining
photic_summary$value <- 1:9

## 10.1. Plot areas ----
habitat_reference <- data.frame(
  value = 1:9,
  habitat_en = habitat_table$habitat_en,
  color = color_table$color
)

plot_data <- photic_summary %>%
  left_join(habitat_reference, by = "value") %>%
  select(value, count = count, color, habitat_en)

# Preserve order for the chart (reversed so A1 is on top when flipped)
plot_data$habitat_en <- factor(plot_data$habitat_en, levels = rev(habitat_reference$habitat_en))
custom_colors <- setNames(plot_data$color, plot_data$habitat_en)

## 10.2. Generating the Bar Chart (ggplot2) ----
ggplot(plot_data, aes(x = habitat_en, y = count / sum(count), fill = habitat_en, color = habitat_en)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_fill_manual(values = custom_colors) +
  scale_color_manual(values = custom_colors) +
  labs(title = "Photic and Bathymetric Zones (L2)", y = "Relative Area", x = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_blank()
  )

ggsave('figures/l2_area.jpg', width = 20, height = 15, dpi = 150, units = 'cm', bg = 'white')

# 11. Export data ----


# Generate final cartographic visualization

jpeg(filename = "figures/l2_benthic_habitats.jpg", 
     width = 40, height = 45, units = "cm", res = 300)

plot(geom_photic_id, 
     main     = "Benthic Habitats of the Brazilian Margin (L2)",
     mar      = c(3, 3, 3, 26),
     cex.main = 2,
     plg      = list(cex = 1.3))

dev.off()

writeRaster(geom_photic_id, 
            'outputs/l2_biological_zones.tif', 
            datatype = "INT1U",
            overwrite = TRUE)


# 12. Vector Conversion and Identical Symbology Export (GPKG + EN/PT QML) ----
# Build bilingual reference table matching the exact L2 raster RAT and palette
l2_reference <- data.frame(
  id = habitat_table$habitat_en,
  habitat_en = habitat_table$habitat_en,
  habitat_pt = c(
    "A1. Plataforma Eufótica",
    "A2. Plataforma Mesofótica",
    "B3. Talude Batial",
    "C3. Sopé Continental Batial",
    "C4. Sopé Continental Abissal",
    "D4. Bacia Oceânica Abissal",
    "E1. Monte Submarino Eufótico",
    "E2. Monte Submarino Mesofótico",
    "E3. Monte Submarino Batial"
  ),
  color = color_table$color,
  stringsAsFactors = FALSE
)

# Convert raster to dissolved polygons and split into singlepart geometries
l2_vec <- as.polygons(geom_photic_id, dissolve = TRUE)
l2_vec <- disagg(l2_vec)

# Attach bilingual labels, sequential IDs, and exact hex colors
l2_vec <- merge(
  l2_vec,
  l2_reference,
  by    = "habitat_en",
  all.x = TRUE
)

# Reorder attribute columns cleanly
l2_vec <- l2_vec[, c("id", "habitat_en", "habitat_pt", "color")]

gpkg_out <- "outputs/revimar_benthic_habitats.gpkg"

# Export native GeoPackage (same CRS as the raster)
writeVector(
  l2_vec,
  gpkg_out,
  layer     = "l2_biological_zones",
  insert = TRUE,
  overwrite = TRUE
)

# Helper function to generate a QGIS-compatible categorized QML style (3.4+)
build_qgis_qml <- function(rat_df,
                           attr_field  = "habitat_en",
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
qml_l2_en <- build_qgis_qml(l2_reference, attr_field = "id", label_field = "habitat_en")
writeLines(enc2utf8(qml_l2_en), "outputs/l2_biological_zones.qml", useBytes = TRUE)

# Export Portuguese QML (UTF-8 encoded to preserve accents)
qml_l2_pt <- build_qgis_qml(l2_reference, attr_field = "id", label_field = "habitat_pt")
writeLines(enc2utf8(qml_l2_pt), "outputs/l2_biological_zones_pt.qml", useBytes = TRUE)


# 13. Web-Ready Vector Export (WGS 84 GeoJSON for SeaSketch / Mapbox) ----
l2_wgs84 <- project(l2_vec, "EPSG:4326")

if (requireNamespace("rmapshaper", quietly = TRUE)) {
  l2_web_sf <- sf::st_as_sf(l2_wgs84)
  l2_web_sf <- rmapshaper::ms_simplify(
    l2_web_sf,
    keep        = 0.10,
    keep_shapes = TRUE
  )
  sf::st_write(
    l2_web_sf,
    "outputs/l2_biological_zones_web.geojson",
    delete_dsn = TRUE,
    quiet      = TRUE
  )
} else {
  writeVector(
    l2_wgs84,
    "outputs/l2_biological_zones_web.geojson",
    filetype  = "GeoJSON",
    overwrite = TRUE
  )
}
