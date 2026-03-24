#### 03_visualisation.R ####
# Plots and heatmaps

library(ggplot2)
library(viridis)
library(ComplexHeatmap)
library(circlize)
set.seed(123)

#### Load processed data ####
load("processed_data.RData")

#### Density Plot (Observed vs Imputed) ####
imputed_values <- imputed_matrix[is.na(raw_filtered_by_group)]
observed_values <- raw_filtered_by_group[!is.na(raw_filtered_by_group)]

df <- data.frame(
  value = c(observed_values, imputed_values),
  type = rep(c("Observed", "Imputed"),
             c(length(observed_values), length(imputed_values)))
)

ggplot(df, aes(x = value, color = type, fill = type)) +
  geom_density(alpha = 0.3, linewidth = 1.2) +
  scale_color_manual(values = c("Observed" = "#1f77b4", "Imputed" = "#ff7f0e")) +
  scale_fill_manual(values = c("Observed" = "#1f77b4", "Imputed" = "#ff7f0e")) +
  theme_classic(base_size = 14) +
  labs(x = "Log LFQ Intensity", y = "Density")

#### Heatmap ####
proteins_of_interest <- c("SUZ12", "EZH2", "EPOP", "EED", "JARID2", "MTF2", "AEBP2")        # proteins related to PRC2 complex

proteins_present <- proteins_of_interest[proteins_of_interest %in% rownames(imputed_matrix)]

heatmap_spec <- imputed_matrix[proteins_present, , drop = FALSE]

heatmap_spec_scaled <- t(scale(t(heatmap_spec)))

col_anno_spec <- HeatmapAnnotation(
  Condition = sample_metadata$origin,
  col = list(Condition = c("Fetal" = "#FEA400", "Non-fetal" = "#4682B4"))
)

col_order <- c("PDO.4.1.1", "PDO.4.1.2", "PDO.4.2.1", "PDO.4.2.2", "PDO.4.3.1", "PDO.4.3.2",
               "PDO.10.1.1", "PDO.10.1.2", "PDO.10.2.1", "PDO.10.2.2", "PDO.10.3.1", "PDO.10.3.2",
               "PDO.66.1.1", "PDO.66.1.2", "PDO.66.2.1", "PDO.66.2.2", "PDO.66.3.1", "PDO.66.3.2",
               "PDO.5.1.1", "PDO.5.1.2", "PDO.5.2.1", "PDO.5.2.2", "PDO.5.3.1", "PDO.5.3.2",
               "PDO.27.1.1", "PDO.27.1.2", "PDO.27.2.1", "PDO.27.2.2", "PDO.27.3.1", "PDO.27.3.2",
               "PDO.127.1.1", "PDO.127.1.2", "PDO.127.2.1", "PDO.127.2.2", "PDO.127.3.1", "PDO.127.3.2")  

Heatmap(
  heatmap_spec_scaled,
  name = "Z-score",
  top_annotation = col_anno_spec,
  col = colorRamp2(c(-2, 0, 2), c("#71A9CF", "white", "#6F1429")),
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  column_order = col_order,
  column_title = "PDOs",
  column_names_gp = gpar(fontsize = 10),
  row_names_gp = gpar(fontsize = 12),
  column_title_gp = gpar(fontsize = 12),
  heatmap_legend_param = list(
    title_gp  = gpar(fontsize = 12),
    labels_gp = gpar(fontsize = 12)
  )
) 
