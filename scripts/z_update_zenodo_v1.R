# ==============================================================================
# REVIMAR Benthic Habitats: Incremental Zenodo New Version Release
# Keeps unchanged input archives from the previous version and replaces only
# the updated output archives (output_vector.zip, output_raster.zip).
# ==============================================================================

# 1. Load Packages and Configuration ----
library(zen4R)

record_id      <- "22834505"
record_version <- "1.1" # Update version tag before publishing

# Define ONLY the folders that changed and need to be replaced
zip_plan <- data.frame(
  source_dir = c(
    "data/raw",
    "data/processed",
    "outputs/vector",
    "outputs/raster"
  ),
  zip_name = c(
    "input_data",
    "input_data_processed",
    "output_vector",
    "output_raster"
  ),
  stringsAsFactors = FALSE
)
zip_dir <- file.path(tempdir(), "zenodo_release")
dir.create(zip_dir, recursive = TRUE, showWarnings = FALSE)

zenodo_token <- Sys.getenv("ZENODO_TOKEN")
if (!nzchar(zenodo_token)) {
  stop("ZENODO_TOKEN environment variable is empty or not set.")
}

# 2. Build ZIP Archives Only for Updated Folders ----
zip_paths <- character(nrow(zip_plan))

for (i in seq_len(nrow(zip_plan))) {
  src_dir  <- zip_plan$source_dir[i]
  zip_path <- file.path(zip_dir, paste0(zip_plan$zip_name[i], ".zip"))
  
  dir_files <- list.files(src_dir, full.names = TRUE, recursive = TRUE)
  dir_files <- dir_files[!dir.exists(dir_files)]
  
  if (length(dir_files) == 0) {
    stop("No files found inside: ", src_dir)
  }
  
  if (file.exists(zip_path)) unlink(zip_path)
  zip_status <- zip(zipfile = zip_path, files = dir_files)
  
  if (zip_status != 0 || !file.exists(zip_path)) {
    stop("Failed to create ZIP archive for: ", src_dir)
  }
  
  zip_paths[i] <- zip_path
  message(sprintf(
    "Prepared %s (%.2f MB)",
    basename(zip_path), file.info(zip_path)$size / (1024^2)
  ))
}

# 3. Create New Draft Inheriting Previous Version Files ----
zenodo          <- ZenodoManager$new(token = zenodo_token)
existing_record <- zenodo$getRecordById(record_id)

# delete_latest_files = FALSE keeps files from the previous published version
my_deposit <- zenodo$depositRecordVersion(
  existing_record,
  delete_latest_files = FALSE
)

# Update metadata for the new version
my_deposit$setVersion(record_version)
my_deposit$setPublicationDate(format(Sys.Date(), "%Y-%m-%d"))
my_deposit <- zenodo$depositRecord(my_deposit)

# 4. Inspect Inherited Files and Delete Only Those Being Replaced ----
draft_files   <- zenodo$getFiles(my_deposit$id)
files_to_swap <- basename(zip_paths)

if (length(draft_files) == 0) {
  warning(
    "No files were automatically imported into the draft. ",
    "Click 'Import files' in the Zenodo web UI for draft ID ", my_deposit$id,
    " before uploading the replacements."
  )
} else {
  for (f in draft_files) {
    fname <- if (!is.null(f$filename)) f$filename else f$key
    fid   <- if (!is.null(f$id)) f$id else fname
    
    if (fname %in% files_to_swap) {
      message("Removing outdated file from draft: ", fname)
      zenodo$deleteFile(recordId = my_deposit$id, fileId = fid)
      Sys.sleep(0.5)
    } else {
      message("Keeping unchanged file from previous version: ", fname)
    }
  }
}

# 5. Upload Only the Updated Archives ----
for (file_path in zip_paths) {
  message("Uploading updated archive: ", basename(file_path))
  zenodo$uploadFile(file_path, record = my_deposit)
}

# Verify final file list inside the draft before publishing
final_files <- zenodo$getFiles(my_deposit$id)
print(sapply(final_files, function(f) if (!is.null(f$filename)) f$filename else f$key))

# 6. Publish Record (Permanent & Irreversible) ----
zenodo$publishRecord(my_deposit$id)
