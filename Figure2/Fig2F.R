library(ggplot2)
library(dplyr)
library(tidyr)
library(pheatmap)
library(ComplexHeatmap)
library(Seurat)

# Load data
FBs <- readRDS("~/.../FBs_sca.rds")

# Map cell type V2 to V3
celltype_map <- c(
  "FB8" = "F8_ITM2B+", "FB3" = "F3_Int", "FB7" = "F7_Inflam", 
  "FB2" = "F2_PSL", "FB10" = "F10_CML", "FB11" = "F11_ECL",
  "FB1" = "F1_Basal", "FB6" = "F6_SLIT3+", "FB4" = "F4_Act", 
  "FB5" = "F5_ECM", "FB9" = "F9_Mech"
)

FBs@meta.data$cell_type_V3 <- recode(FBs@meta.data$cell_type_V2, !!!celltype_map)

# Set condition order
condition_order <- c("CTRL", "HCM", "ACM", "AS", "MI", "ICM", "DCM", "HF", "COVID19")
present_conditions <- intersect(condition_order, levels(FBs@meta.data$condition_v2))
FBs@meta.data$condition_v2 <- factor(
  FBs@meta.data$condition_v2, 
  levels = present_conditions, 
  ordered = TRUE
)

# Set cell type order
cell_type_order <- c(
  "F1_Basal", "F2_PSL", "F3_Int", "F4_Act", "F5_ECM",
  "F6_SLIT3+", "F7_Inflam", "F8_ITM2B+", "F9_Mech", "F10_CML", "F11_ECL"
)
present_celltypes <- cell_type_order[cell_type_order %in% as.character(FBs@meta.data$cell_type_V3)]
FBs@meta.data$cell_type_V3 <- factor(
  FBs@meta.data$cell_type_V3,
  levels = present_celltypes,
  ordered = TRUE
)

# Calculate observed counts
fb_counts <- FBs@meta.data %>%
  count(condition_v2, cell_type_V3, name = "n_observed") %>%
  mutate(
    condition_v2 = as.character(condition_v2),
    cell_type_V3 = as.character(cell_type_V3)
  )

# Complete all combinations
all_combinations <- expand.grid(
  condition_v2 = as.character(levels(FBs@meta.data$condition_v2)),
  cell_type_V3 = as.character(levels(FBs@meta.data$cell_type_V3)),
  stringsAsFactors = FALSE
)

fb_counts <- all_combinations %>%
  left_join(fb_counts, by = c("condition_v2", "cell_type_V3")) %>%
  replace_na(list(n_observed = 0)) %>%
  mutate(
    condition_v2 = factor(
      condition_v2,
      levels = levels(FBs@meta.data$condition_v2),
      ordered = TRUE
    ),
    cell_type_V3 = factor(
      cell_type_V3,
      levels = levels(FBs@meta.data$cell_type_V3),
      ordered = TRUE
    )
  ) %>%
  arrange(condition_v2, cell_type_V3)

# Calculate totals and proportions
total_fb_per_condition <- fb_counts %>%
  group_by(condition_v2) %>%
  summarise(total = sum(n_observed), .groups = "drop")

overall_counts <- FBs@meta.data %>%
  group_by(cell_type_V3) %>%
  tally(name = "n_total_subtype") %>%
  ungroup()

total_fb_all <- sum(overall_counts$n_total_subtype)
overall_counts <- overall_counts %>%
  mutate(overall_proportion = n_total_subtype / total_fb_all)

# Calculate expected values and Ro/e
fb_expected <- fb_counts %>%
  left_join(overall_counts, by = "cell_type_V3") %>%
  left_join(total_fb_per_condition, by = "condition_v2") %>%
  mutate(
    n_expected = total * overall_proportion,
    Ro_e = n_observed / n_expected,
    Ro_e = ifelse(is.finite(Ro_e), Ro_e, NA_real_)
  )

# Prepare matrix for heatmap
heatmap_data <- fb_expected %>%
  select(condition_v2, cell_type_V3, Ro_e) %>%
  pivot_wider(
    id_cols = cell_type_V3,
    names_from = condition_v2,
    values_from = Ro_e
  )

heatmap_matrix <- as.matrix(heatmap_data[, -1, drop = FALSE])
rownames(heatmap_matrix) <- heatmap_data$cell_type_V3

# Reorder columns
condition_order_use <- intersect(condition_order, colnames(heatmap_matrix))
heatmap_matrix <- heatmap_matrix[, condition_order_use, drop = FALSE]
heatmap_matrix[!is.finite(heatmap_matrix)] <- NA_real_

# Prepare log2-transformed matrix
roe_mat <- heatmap_matrix
log2_mat <- log2(roe_mat)
finite_vals <- log2_mat[is.finite(log2_mat)]

if (length(finite_vals) == 0) {
  max_abs <- 1
} else {
  max_abs <- max(abs(finite_vals), na.rm = TRUE)
  if (!is.finite(max_abs) || max_abs <= 0) max_abs <- 1
}

log2_mat[is.infinite(log2_mat) & roe_mat == 0] <- -max_abs

# Create color scale
n_breaks <- 101
breaks <- seq(-max_abs, max_abs, length.out = n_breaks)
colors <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(n_breaks - 1)

# Create annotation symbols
annotation_symbols <- matrix(
  "", nrow = nrow(roe_mat), ncol = ncol(roe_mat),
  dimnames = dimnames(roe_mat)
)

for (i in seq_len(nrow(roe_mat))) {
  for (j in seq_len(ncol(roe_mat))) {
    x <- roe_mat[i, j]
    
    if (is.na(x) || !is.finite(x)) {
      annotation_symbols[i, j] <- ""
      next
    }
    
    if (x == 0) {
      annotation_symbols[i, j] <- "---"
      next
    }
    
    lfc <- log2(x)
    ax <- abs(lfc)
    
    if (ax >= 0.58) {           # ~1.5 fold
      annotation_symbols[i, j] <- if (lfc > 0) "+++" else "---"
    } else if (ax >= 0.32) {    # ~1.25 fold
      annotation_symbols[i, j] <- if (lfc > 0) "++" else "--"
    } else if (ax >= 0.10) {    # ~1.07 fold
      annotation_symbols[i, j] <- if (lfc > 0) "+" else "-"
    } else {
      annotation_symbols[i, j] <- "+/-"
    }
  }
}

# Create legend
legend_breaks <- pretty(c(-max_abs, max_abs), n = 5)
legend_breaks <- legend_breaks[legend_breaks >= -max_abs & legend_breaks <= max_abs]
legend_labels <- sprintf("%.1f", legend_breaks)

# Define condition colors
condition_colors <- c(
  normal = '#b8e186', HF = '#c51b7d', AS = '#fee090',
  HCM = '#fdb462', DCM = '#fb8072', ICM = '#1d91c0',
  ACM = '#fccde5', MI = '#d6604d', COVID19 = '#17becf'
)

annotation_col <- data.frame(condition = colnames(log2_mat))
rownames(annotation_col) <- annotation_col$condition
annotation_colors <- list(condition = condition_colors)

# Create heatmap
pheatmap(
  mat = log2_mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = colors,
  breaks = breaks,
  display_numbers = annotation_symbols,
  number_color = "black",
  fontsize = 10,
  fontsize_number = 12,
  main = "FB subtype enrichment (log2[Obs/Exp])",
  legend_breaks = legend_breaks,
  legend_labels = legend_labels,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  annotation_legend = FALSE
)