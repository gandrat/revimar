## Sediment Interpolation Script
## Data from BNDO (Banco Nacional de Dados Oceanográficos)

# 1. Loading Packages ----
packages <- c('sf', 'ggplot2', 'terra', 'dplyr', 'Rsagacmd','janitor')

# Function to dynamically check, install (if missing), and load packages
package.check <- lapply(packages, FUN = function(x) {
  if (!require(x, character.only = TRUE)) {
    install.packages(x, dependencies = TRUE)
    library(x, character.only = TRUE)
  }
})

# Initialize the SAGA GIS environment via Rsagacmd
saga <- saga_gis()

# 2. Creating Projection ----
# Using SIRGAS 2000 / Brazil Albers Equal Area (EPSG:10857) [Image of Albers Equal Area Conic projection]
# Crucial for Natural Neighbors interpolation and area calculations, 
# as it preserves area proportions across the continental scale.
crs_albers_brasil <- "+proj=aea +lat_0=-12 +lon_0=-54 +lat_1=-2 +lat_2=-22 +x_0=5000000 +y_0=10000000 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs"

# 3. Reading and Preprocessing Data ----

## 3.1 Points Data Setup ----
pts <- read_sf('data/raw/bndo/bndo.gpkg', layer='bndo_2021')

max(pts$data_hora)



# Reprojecting to Albers Equal Area
pts <- st_transform(pts, crs = 10857)

# Selecting, renaming, and mutating variables into a clean architecture
pts <- pts %>% transmute(
  id = num_amostr,
  lon = lon,
  lat = lat,
  time = as.POSIXct(data_hora, tz = "America/Sao_Paulo", format = '%Y/%m/%d %H:%M:%S'),
  sand = areia,
  gravel = cascalho,
  mud = argila + silte,          # Grouping fines into 'mud' for Folk classification
  carb=NA,
  tot = areia + cascalho + argila + silte,
  
)

hist(pts$tot)
table(pts$tot)
# Filtering out inconsistent samples (ensuring granulometric fractions sum to exactly 100%)
pts <- pts %>% filter(tot == 100)


## Reading new sediment points (downloaded in sep 2026)
pts2026<-read.delim('data/raw/bndo/GEO-BRASIL-FAS',sep = ';')
pts2026<-clean_names(pts2026)

pts2026 <- pts2026 %>% transmute(
  id = numero_da_analise_read_me,
  lon = longitude_deg,
  lat = latitude_deg,
  time = as.POSIXct(data_hora, tz = "America/Sao_Paulo"),
  sand = as.numeric(percentual_de_areia_read_me),
  gravel = as.numeric(percentual_de_cascalho_read_me),
  mud = as.numeric(percentual_de_argila_read_me) + as.numeric(percentual_de_silte_read_me),
  carb = as.numeric(percentual_de_carbonato_read_me)
)
pts2026<-pts2026%>%mutate(tot=sand+gravel+mud)
pts2026<-st_as_sf(pts2026,
                  coords=c('lon','lat'),
                  crs=4326,
                  remove=F,
                  sf_column_name='geom')



pts2026<-pts2026%>%filter(tot<=100)

pts2026 <- st_transform(pts2026, crs = 10857)

pts_all<-rbind(pts,pts2026)


#Removing duplicates
pts_all_clean <- pts_all %>%
  distinct(geom, .keep_all = TRUE)%>%
  mutate(time=format(time,"%Y-%m-%d %H:%M:%S"))

pts<-pts_all_clean

## 3.2 Splitting Data: Interpolation vs. Accuracy Assessment ----
# Setting aside a 5% holdout dataset for validation
n_acc <- round(nrow(pts) * 0.05)

# Creating a control column
pts <- pts %>% mutate(use = 'interp')

# Randomly sampling indices for the accuracy subset
index <- sample(seq_len(nrow(pts)), size = n_acc)
pts$use[index] <- 'accuracy'

# Separating the datasets based on the control column
pts_interp <- pts %>% filter(use == 'interp')
pts_acc <- pts %>% filter(use == 'accuracy')

write_sf(pts,'data/processed/vector/revimar_input.gpkg',layer='bndo_sediment')

# 4. Bathymetric Model Mask ----
bat <- rast('data/processed/bathymetry_gebco.tif')
res(bat)
plot(bat)

# Creating a Boolean mask to restrict modeling to depths shallower than 1000m
# (e.g., continental shelf and upper slope)
mask_bat <- bat >= -1500
plot(mask_bat, main = "Bathymetric Mask (>= -1000m)")

# Converting 0s to NA to optimize processing in subsequent steps
mask_bat <- subst(mask_bat, from = 0, to = NA)

# 5. Interpolating Sediments ----
# Using Natural Neighbors (Sibson's method) via SAGA GIS [Image of Natural Neighbor interpolation Voronoi area stealing]

## 5.1 Sand Interpolation ----
sand <- saga$grid_gridding$natural_neighbour(
  points = pts_interp,
  field = "sand",
  target_definition = 1,     # Tells SAGA to use a user-defined grid
  target_template = mask     # Provides the grid template (our 1km EEZ mask)
)
plot(sand)
# Applying the bathymetric depth limit
sand <- mask(sand, mask_bat)
plot(sand, main = "Interpolated Sand (%)")
writeRaster(sand, 'data/processed/nn_sand.tif', overwrite = TRUE)

## 5.2 Mud Interpolation ----
mud <- saga$grid_gridding$natural_neighbour(
  points = pts_interp,         
  field = "mud",
  target_definition = 1,
  target_template = mask
)

mud <- mask(mud, mask_bat)
plot(mud, main = "Interpolated Mud (%)")
writeRaster(mud, 'data/processed/nn_mud.tif', overwrite = TRUE)

## 5.3 Gravel Interpolation ----
gravel <- saga$grid_gridding$natural_neighbour(
  points = pts_interp,         
  field = "gravel",
  target_definition = 1,
  target_template = mask
)

gravel <- mask(gravel, mask_bat)
plot(gravel, main = "Interpolated Gravel (%)")
writeRaster(gravel, 'data/processed/nn_gravel.tif', overwrite = TRUE)


# 6. Accuracy Assessment ----
sand<-rast('data/processed/nn_sand.tif')
mud<-rast('data/processed/nn_mud.tif')
gravel<-rast('data/processed/nn_gravel.tif')

## 6.1. Extract Predicted Values at Holdout Points ----
acc_sand   <- extract(sand, pts_acc)
acc_mud    <- extract(mud, pts_acc)
acc_gravel <- extract(gravel, pts_acc)

# Join interpolated values and compute residuals (Observed - Predicted)
pts_acc <- pts_acc %>%
  mutate(
    sand_interp   = acc_sand[[2]],
    mud_interp    = acc_mud[[2]],
    gravel_interp = acc_gravel[[2]],
    sand_error    = sand - sand_interp,
    mud_error     = mud - mud_interp,
    gravel_error  = gravel - gravel_interp
  )

# Drop geometry and keep only holdout points inside the interpolated domain
acc_df <- pts_acc %>%
  st_drop_geometry() %>%
  filter(!is.na(sand_interp), !is.na(mud_interp), !is.na(gravel_interp))

## 6.2. Calculate and Export Statistical Error Metrics ----
# Tidy summary table (one row per sediment fraction) ready for reports
accuracy_table <- data.frame(
  fraction = c("Sand", "Mud", "Gravel"),
  n        = nrow(acc_df),
  me       = c(
    mean(acc_df$sand_error),
    mean(acc_df$mud_error),
    mean(acc_df$gravel_error)
  ),
  mae      = c(
    mean(abs(acc_df$sand_error)),
    mean(abs(acc_df$mud_error)),
    mean(abs(acc_df$gravel_error))
  ),
  rmse     = c(
    sqrt(mean(acc_df$sand_error^2)),
    sqrt(mean(acc_df$mud_error^2)),
    sqrt(mean(acc_df$gravel_error^2))
  ),
  stringsAsFactors = FALSE
) %>%
  mutate(across(c(me, mae, rmse), ~ round(.x, 2)))

print(accuracy_table)

write.csv(
  accuracy_table,
  file      = "data/processed/sediment_interpolation_accuracy.csv",
  row.names = FALSE
)

## 6.3. Plot and Export Error Distributions (Residuals) ----
# Build individual histograms with a zero-error reference line
plot_error_hist <- function(df, error_col, title_text, fill_color) {
  ggplot(df, aes(x = .data[[error_col]])) +
    geom_histogram(bins = 30, fill = fill_color, color = "white", alpha = 0.85) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.6) +
    labs(
      title = title_text,
      x     = "Residual Error (Observed - Predicted, %)",
      y     = "Frequency (Number of Samples)"
    ) +
    theme_minimal(base_size = 11)
}

p_sand   <- plot_error_hist(acc_df, "sand_error",   "Sand Error Distribution",   "#F6D173")
p_mud    <- plot_error_hist(acc_df, "mud_error",    "Mud Error Distribution",    "#7F9953")
p_gravel <- plot_error_hist(acc_df, "gravel_error", "Gravel Error Distribution", "#B95246")


# Save combined 3-panel figure (ideal for the technical report, no extra packages needed)
errors_long <- rbind(
  data.frame(fraction = "Sand",   error = acc_df$sand_error),
  data.frame(fraction = "Mud",    error = acc_df$mud_error),
  data.frame(fraction = "Gravel", error = acc_df$gravel_error)
)
errors_long$fraction <- factor(errors_long$fraction, levels = c("Sand", "Mud", "Gravel"))

p_all_errors <- ggplot(errors_long, aes(x = error, fill = fraction)) +
  geom_histogram(bins = 30, color = "white", alpha = 0.85, show.legend = FALSE) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.6) +
  scale_fill_manual(values = c(
    "Sand"   = "#F6D173",
    "Mud"    = "#7F9953",
    "Gravel" = "#B95246"
  )) +
  facet_wrap(~ fraction, scales = "free_y") +
  labs(
    title = "Sediment Interpolation Residual Distributions (Natural Neighbor)",
    x     = "Residual Error (Observed - Predicted, %)",
    y     = "Frequency (Number of Samples)"
  ) +
  theme_minimal(base_size = 11)

print(p_all_errors)

ggsave(
  filename = "figures/accuracy_sediment_errors_panel.png",
  plot     = p_all_errors,
  width    = 17,
  height   = 9,
  units    = "cm",
  dpi      = 300,
  bg       = "white"
)
