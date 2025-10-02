# Load necessary library
library(dplyr)
library(readr)

# Set working directory
setwd("C:/Users/Annitso/Desktop/BIOINFO/Διπλωματική Εργασία/Μελέτη Ηπείρου/Metabolomics")

# --- 1. Read the two CSV files ---
file1 <- read_delim("cleaned_filled_file_1.csv", delim = ";")  # contains column "s2m"
file2 <- read_delim("EHS_data_diseases_modified.csv", delim = ";")  # contains column "s2sya"

# --- 2. Convert "yes"/"no" to 1/0 ---
file1 <- file1 %>%
  mutate(s2m = ifelse(tolower(tolower(s2m)) == "yes", 1, 0))

file2 <- file2 %>%
  mutate(s2sya = ifelse(tolower(s2sya) == "yes", 1, 0))

# --- 3. Merge files by "id" ---
combined <- file1 %>%
  inner_join(file2 %>% select(id, s2sya), by = "id")

# --- 4. Save to CSV ---
write_csv(combined, "combined_file.csv")

cat("✅ Combined file written to 'combined_file.csv'\n")
