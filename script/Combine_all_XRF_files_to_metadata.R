# Load required packages
library(readxl)
library(dplyr)
library(purrr)
library(stringr)

# Folder containing the individual XRF files
input_folder <- paste0(
  "/Users/talimass/Documents/Documents - MacBook Pro/",
  "GitHub/Black-coral/data/Spin vs inner vs outer reng analysis"
)

# Output CSV file
output_file <- paste0(
  "/Users/talimass/Documents/Documents - MacBook Pro/",
  "GitHub/Black-coral/data/XRF_metadata.csv"
)

# Find all Excel files in the input folder
files <- list.files(
  path = input_folder,
  pattern = "\\.xls[x]?$",
  full.names = TRUE,
  ignore.case = TRUE
)

# Stop if no files were found
if (length(files) == 0) {
  stop("No .xls or .xlsx files were found in the input folder.")
}

# Read and combine all files
xrf_metadata <- map_dfr(files, function(file_path) {
  
  # Extract filename without extension
  file_name <- basename(file_path)
  file_stem <- tools::file_path_sans_ext(file_name)
  
  # Split filename:
  # Species_Colony_ROI_Location
  parts <- str_split(file_stem, "_", simplify = TRUE)
  
  if (ncol(parts) < 4) {
    warning(paste("Skipping file with unexpected name:", file_name))
    return(NULL)
  }
  
  species_name <- parts[1, 1]
  colony_number <- parts[1, 2]
  roi_name <- parts[1, 3]
  
  # Keep all remaining filename parts as Location
  location_name <- paste(parts[1, 4:ncol(parts)], collapse = "_")
  
  # Read from row 8 onward
  xrf_table <- read_excel(
    path = file_path,
    sheet = 1,
    skip = 7,
    col_names = TRUE,
    .name_repair = "unique"
  )
  
  # Check that the expected number of columns exists
  if (ncol(xrf_table) < 8) {
    warning(paste("Skipping file with fewer than 8 columns:", file_name))
    return(NULL)
  }
  
  # Keep the first 8 columns only
  xrf_table <- xrf_table[, 1:8]
  
  # Standardize column names
  names(xrf_table) <- c(
    "Element",
    "AN",
    "Series",
    "Net",
    "WtPercent",
    "NormWtPercent",
    "NormAtPercent",
    "Error"
  )
  
  # Remove empty rows and the Sum row
  xrf_table <- xrf_table %>%
    filter(
      !is.na(Element),
      str_trim(as.character(Element)) != "",
      !str_detect(
        str_trim(as.character(Element)),
        regex("^sum:?$", ignore_case = TRUE)
      )
    )
  
  # Add metadata columns at the beginning
  xrf_table %>%
    mutate(
      Species = species_name,
      Colony = as.integer(colony_number),
      ROI = roi_name,
      Location = location_name,
      SourceFile = file_name,
      .before = 1
    )
})

# Check that data were imported
if (nrow(xrf_metadata) == 0) {
  stop("No data rows were imported. Check the filenames and Excel structure.")
}

# Reorder columns
xrf_metadata <- xrf_metadata %>%
  select(
    Species,
    Colony,
    ROI,
    Location,
    SourceFile,
    Element,
    AN,
    Series,
    Net,
    WtPercent,
    NormWtPercent,
    NormAtPercent,
    Error
  )

# Save as CSV
write.csv(
  xrf_metadata,
  file = output_file,
  row.names = FALSE,
  na = ""
)

# Print summary
cat(
  "\nImport completed successfully.\n",
  "Files imported:", length(files), "\n",
  "Rows in combined dataset:", nrow(xrf_metadata), "\n",
  "Species:", paste(unique(xrf_metadata$Species), collapse = ", "), "\n",
  "Colonies:", paste(sort(unique(xrf_metadata$Colony)), collapse = ", "), "\n",
  "Locations:", paste(unique(xrf_metadata$Location), collapse = ", "), "\n",
  "Output file:\n", output_file, "\n"
)

# View the first rows
head(xrf_metadata)