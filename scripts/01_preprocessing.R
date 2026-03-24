#### 01_preprocessing.R ####
# Data loading, cleaning, aggregation, metadata creation

# Load libraries
library(dplyr)
library(tibble)
set.seed(123)

#### Upload Data ####
raw_data <- read.csv("data.csv", header = TRUE)  # user-supplied file of expression data with Gene and sample columns

#### Initial Cleaning ####
# Keep Genes + numeric PDO sample columns
raw_data <- raw_data[ ,c("Genes", colnames(raw_data)[grepl("PDO", colnames(raw_data)) & sapply(raw_data, is.numeric)])]

# Remove empty gene names
raw_data <- raw_data %>%
  filter(Genes != "")

#### Aggregation of Duplicate Proteins ####
raw_aggregated <- raw_data %>%
  group_by(Genes) %>%
  summarise(across(everything(), \(x) mean(x, na.rm = TRUE)), .groups = "drop") %>%
  column_to_rownames(var = "Genes")

#### Metadata Creation ####
sample_names <- colnames(raw_aggregated)
split_parts <- strsplit(sample_names, "\\.")

sample_metadata <- data.frame(
  sample = sample_names,
  group = sapply(split_parts, function(x) paste0(x[1], ".", x[2])),
  subgroup = sapply(split_parts, function(x) paste0(x[1], ".", x[2], ".", x[3]))
)

# Define non-fetal samples
non_fetal_samples <- c("PDO.4.1.1", "PDO.4.1.2", "PDO.4.2.1", "PDO.4.2.2", "PDO.4.3.1", "PDO.4.3.2",
                       "PDO.10.1.1", "PDO.10.1.2", "PDO.10.2.1", "PDO.10.2.2", "PDO.10.3.1", "PDO.10.3.2",
                       "PDO.66.1.1", "PDO.66.1.2", "PDO.66.2.1", "PDO.66.2.2", "PDO.66.3.1", "PDO.66.3.2")

sample_metadata$origin <- "Fetal"
sample_metadata$origin[sample_metadata$sample %in% non_fetal_samples] <- "Non-fetal"

#### Save outputs ####
save(raw_aggregated, sample_metadata, file = "preprocessed_data.RData")

cat("Preprocessing complete.\n")
