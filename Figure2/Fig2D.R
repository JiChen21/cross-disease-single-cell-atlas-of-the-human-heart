library(SeuratDisk)
library(Seurat)
library(dplyr)
library(ggplot2)
library(org.Hs.eg.db)
library(enrichplot)
library(clusterProfiler)


# Differential expression analysis
Idents(FBs_filtered) <- FBs_filtered@meta.data$cell_type_V2
all_degs <- FindAllMarkers(
  object = FBs_filtered,
  only.pos = TRUE,
  min.pct = 0.1,
  logfc.threshold = 0.25,
  test.use = "wilcox",
  return.thresh = 0.05
)

# Update cell type names
map_fb_to_ct <- c(
  "FB1" = "F1_Basal", "FB2" = "F2_PSL", "FB3" = "F3_Int", "FB4" = "F4_Act",
  "FB5" = "F5_ECM", "FB6" = "F6_SLIT3+", "FB7" = "F7_Inflam", "FB8" = "F8_ITM2B+",
  "FB9" = "F9_Mech", "FB10" = "F10_CML", "FB11" = "F11_ECL"
)

all_degs <- all_degs %>%
  mutate(cluster = recode(as.character(cluster), !!!map_fb_to_ct, .default = as.character(cluster))) %>%
  mutate(cluster = factor(cluster, levels = unname(map_fb_to_ct))) %>%
  filter(avg_log2FC > 0, p_val_adj < 0.05)

# Calculate DEG counts
deg_counts <- all_degs %>%
  group_by(cluster) %>%
  summarise(n_DEGs = n()) %>%
  arrange(desc(n_DEGs))

# Define colors
custom_colors <- c(
  "F1_Basal" = "#8dd3c7", "F2_PSL" = "#ffffb3", "F3_Int" = "#bebada",
  "F4_Act" = "#fb8072", "F5_ECM" = "#80b1d3", "F6_SLIT3+" = "#fdb462",
  "F7_Inflam" = "#b3de69", "F8_ITM2B+" = "#fccde5", "F9_Mech" = "#e08214",
  "F10_CML" = "#ccebc5", "F11_ECL" = "#bc80bd"
)

# Plot DEG counts
deg_counts_plot <- deg_counts %>%
  mutate(cluster = factor(cluster, levels = cluster)) %>%
  ggplot(aes(x = cluster, y = n_DEGs, fill = cluster)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = n_DEGs), vjust = -0.5, size = 4) +
  scale_fill_manual(values = custom_colors) +
  theme_minimal() +
  labs(
    title = "Number of Markers per FB Subtype", 
    x = "FB Subtype", 
    y = "Number of Markers"
  ) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(face = "bold", size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  )

print(deg_counts_plot)

# Prepare gene list for GO analysis
deg_list <- all_degs %>%
  group_by(cluster) %>%
  summarise(entrez_ids = list(
    mapIds(
      org.Hs.eg.db,
      keys = gene,
      column = "ENTREZID",
      keytype = "SYMBOL",
      multiVals = "first"
    )
  )) %>%
  mutate(entrez_ids = lapply(entrez_ids, na.omit))

# GO enrichment analysis
go_results <- compareCluster(
  geneCluster = setNames(deg_list$entrez_ids, deg_list$cluster),
  fun = "enrichGO",
  ont = "BP",
  OrgDb = org.Hs.eg.db,
  pvalueCutoff = 0.05
)

go_results <- pairwise_termsim(go_results)

# Plot GO results
go_emap <- emapplot(
  go_results, 
  showCategory = 30,
  layout = "fr",
  color = "cluster",
  size = "geneRatio",
  cex_line = 0.2,
  cex_category = 2,
  label_size = 0.7,
  pie.params = list(
    pie = "Count",
    legend_n = 3,
    cex_pie2axis = 1.5
  )
) +
  scale_fill_manual(values = custom_colors) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 10)
  )

print(go_emap)

# Filter GO results
df_go <- go_results@compareClusterResult
df_go_filtered <- df_go %>%
  filter(p.adjust < 0.01, Count >= 5) %>%
  group_by(Cluster) %>%
  slice_max(order_by = -log10(p.adjust), n = 8) %>%
  ungroup()

go_results_filtered <- go_results
go_results_filtered@compareClusterResult <- df_go_filtered
go_results_filtered <- pairwise_termsim(go_results_filtered)

# Plot filtered GO results
go_emap_filtered <- emapplot(
  go_results_filtered,
  showCategory = 30,
  layout = "kk",
  color = "cluster",
  size = "geneRatio",
  cex_line = 0.2,
  cex_category = 2,
  label_size = 0.7,
  pie.params = list(
    pie = "Count",
    legend_n = 3,
    cex_pie2axis = 1.5
  )
) +
  scale_fill_manual(values = custom_colors) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 10)
  )

print(go_emap_filtered)