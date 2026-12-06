library(zen4R)

# 1. Initialize Zenodo manager with environment token
zenodo_token <- Sys.getenv("ZENODO_TOKEN")
zenodo       <- ZenodoManager$new(token = zenodo_token)

# 2. Fetch the published parent record object

record_id       <- "22834505"
existing_record <- zenodo$getRecordById(record_id)

# 3. Create a new draft version linked to the concept DOI
# delete_latest_files = TRUE (default) clears previous files in the new draft
my_deposit <- zenodo$depositRecordVersion(existing_record)

# 4. Update metadata for the new release in R memory
my_deposit$setVersion("0.5")
my_deposit$setLicense("cc-by-4.0")
my_deposit$setSubjects(c("R", "Marine Habitats", "Benthic", "Active Development"))

# 5. Push updated metadata to Zenodo server (MANDATORY step)
my_deposit <- zenodo$depositRecord(my_deposit)

# 6. Upload output raster layers to the draft
zenodo$uploadFile("outputs/l1_benthic_provinces.tif", record = my_deposit)
zenodo$uploadFile("outputs/l2_biological_zones.tif", record = my_deposit)       # Added .tif extension
zenodo$uploadFile("outputs/l3_benthic_habitats_substrate.tif", record = my_deposit)

# 7. Publish record to mint the new version DOI (Permanent & Irreversible)
zenodo$publishRecord(my_deposit$id)