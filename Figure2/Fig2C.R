library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)

# Load data
DefaultAssay(FB) <- "RNA"

# Merge layers for Seurat v5
if ("layers" %in% slotNames(FB@assays$RNA)) {
  FB <- JoinLayers(FB)
}

# Define cell type colors and order
celltype_colors <- c(
  "F1_Basal"  = "#8dd3c7",
  "F2_PSL"    = "#ffffb3",
  "F3_Int"   = "#bebada",
  "F4_Act"    = "#fb8072",
  "F5_ECM"    = "#80b1d3",
  "F6_SLIT3+" = "#fdb462",
  "F7_Inflam" = "#b3de69",
  "F8_ITM2B+"    = "#fccde5",
  "F9_Mech"   = "#e08214",
  "F10_CML"   = "#ccebc5",
  "F11_ECL"   = "#bc80bd"
)

celltype_order <- names(celltype_colors)
FB$cell_type_V3 <- factor(FB$cell_type_V3, levels = celltype_order)

# Activation gene sets
fibro_activation_pos <- c(
  "COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", 
  "FN1", "TNC", "POSTN", "FAP", "ACTA2", "TAGLN"
)

fibro_quiescent <- c(
  "DCN", "TCF21", "PDGFRA"
)

# Find available genes
pos_genes <- intersect(fibro_activation_pos, rownames(FB))
neg_genes <- intersect(fibro_quiescent, rownames(FB))

if (length(pos_genes) < 5) {
  stop("Insufficient activation genes found.")
}

# Calculate activation score
FB <- AddModuleScore(
  FB, 
  features = list(pos_genes), 
  name = "FibActPOS_", 
  assay = "RNA",
  nbin = 24, 
  ctrl = 200
)

pos_col <- tail(grep("^FibActPOS_", colnames(FB@meta.data), value = TRUE), 1)

if (length(neg_genes) >= 3) {
  FB <- AddModuleScore(
    FB, 
    features = list(neg_genes), 
    name = "FibActQUI_", 
    assay = "RNA",
    nbin = 24, 
    ctrl = 200
  )
  neg_col <- tail(grep("^FibActQUI_", colnames(FB@meta.data), value = TRUE), 1)
  FB$Fib_Activation_Contrast <- FB[[pos_col]] - FB[[neg_col]]
} else {
  message("Using activation score only (insufficient quiescent genes).")
  FB$Fib_Activation_Contrast <- FB[[pos_col]]
}

# Create visualization
df <- FetchData(
  FB, 
  vars = c("cell_type_V3", "Fib_Activation_Contrast")
) %>%
  rename(Activation = Fib_Activation_Contrast)

p <- ggplot(df, aes(x = cell_type_V3, y = Activation, fill = cell_type_V3)) +
  geom_violin(scale = "width", trim = TRUE, adjust = 2) +
  geom_boxplot(width = 0.10, outlier.shape = NA, alpha = 0.6, color = "black") +
  scale_fill_manual(values = celltype_colors, breaks = celltype_order) +
  labs(
    x = NULL, 
    y = "Activation Score", 
    title = "FB Activation Score by Subtype"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 35, hjust = 1),
    plot.title = element_text(hjust = 0.5, size = 14)
  )

print(p)
