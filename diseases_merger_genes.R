# Load libraries
library(dplyr)
library(readr)

# Set working directory
setwd("C:/Users/Annitso/Desktop/BIOINFO/Διπλωματική Εργασία/Μελέτη Ηπείρου/Genomics")

# Read genes.csv
genes <- read_delim("genes.csv", delim = ";")

# Clean the id column: keep only the part before "_"
genes <- genes %>%
  mutate(id = sub("_.*", "", id))

# Read combined_file.csv
combined <- read_delim("combined_file.csv", delim = ";")

# Clean column names and IDs
colnames(combined) <- trimws(colnames(combined))
combined <- combined %>%
  mutate(id = trimws(id))

# Check columns available
print(colnames(combined))

# Force select so we know exactly what's included
merged <- inner_join(
  genes,
  combined %>% select(id, s2m, s2sya),
  by = "id"
) %>%
  select(id, everything()) %>%    # put id first, then all others
  filter(!is.na(s2m) & !is.na(s2sya))   # keep only rows where traits are not NA

# Confirm in R
print(colnames(merged))
head(merged)

# Save explicitly with UTF-8 and ; delimiter
write_delim(merged, "genes_with_traits.csv", delim = ";", na = "NA")