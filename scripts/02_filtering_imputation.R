#### 02_filtering_imputation.R ####
# Log transform, filtering, imputation

library(tibble)
library(dplyr)
library(imputeLCMD)
set.seed(123)

#### Load preprocessed data ####
load("preprocessed_data.RData")

#### Log2 Transform ####
raw_log <- raw_aggregated %>%
  mutate(across(where(is.numeric), ~ ifelse(.x <= 0, NA, log2(.x + 1))))

#### Create group vector ####
group_vector <- sample_metadata$group[match(colnames(raw_log), sample_metadata$sample)]
names(group_vector) <- colnames(raw_log)

#### Prepare dataframe ####
raw_log_df <- as.data.frame(raw_log)
raw_log_df$Genes <- rownames(raw_log)

#### Filtering (≥70% valid values in at least one group) ####
raw_filtered_by_group <- raw_log_df %>%
  rowwise() %>%
  filter({
    any(
      sapply(
        unique(group_vector),
        function(g) {
          cols <- names(group_vector)[group_vector == g]
          mean(!is.na(c_across(all_of(cols)))) >= 0.7
        }
      )
    )
  }) %>%
  ungroup()

# Restore rownames
raw_filtered_by_group <- as.data.frame(raw_filtered_by_group)
rownames(raw_filtered_by_group) <- raw_filtered_by_group$Genes
raw_filtered_by_group$Genes <- NULL

#### Imputation ####
imputed_matrix <- impute.MinProb(
  as.matrix(raw_filtered_by_group),
  q = 0.01,
  tune.sigma = 0.3
)

#### Save outputs ####
save(imputed_matrix, raw_filtered_by_group, sample_metadata, file = "processed_data.RData")

cat("Filtering and imputation complete.\n")
