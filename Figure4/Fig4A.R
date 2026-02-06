suppressPackageStartupMessages({
  library(nichenetr)
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(Matrix)
})

# ------------------------
# User config
# ------------------------
organism <- "human"

seurat_rds <- "~/Nichenet/normal/combined_adata_normal.rds"

lr_network_rds          <- "~/Nichenet/Network/Human/lr_network_human_21122021.rds"
ligand_target_matrix_rds<- "~/Nichenet/Network/Human/ligand_target_matrix_nsga2r_final.rds"
weighted_networks_rds   <- "~/Nichenet/Network/Human/weighted_networks_nsga2r_final.rds"

receiver_celltype <- "F8_ITM2B+"
pct_expr <- 0.05

geneset_source <- c("FB_markers", "external_markers")[1]

fb_markers_rds <- "normal_FB_markers.rds"   # 例如你前面保存的 FindAllMarkers 结果
fb_cluster     <- "F8_ITM2B+"
padj_cut       <- 0.05
logfc_cut      <- 0.58

external_markers_rds <- "~/DEG_all.rds"
external_cluster     <- "F8_ITM2B+"
external_logfc_cut   <- 0.25

top_n_ligands <- 30
top_n_targets <- 200
lt_cutoff_quantile <- 0.25

# ------------------------
# 1) Load Seurat object
# ------------------------
seuratObj <- readRDS(seurat_rds)
seuratObj <- UpdateSeuratObject(seuratObj)

if (organism %in% c("human", "mouse")) {
  seuratObj <- alias_to_symbol_seurat(seuratObj, organism)
}

Idents(seuratObj) <- "cell_type_V10"

stopifnot(receiver_celltype %in% levels(Idents(seuratObj)))

# ------------------------
# 2) Load NicheNet networks
# ------------------------
lr_network <- readRDS(lr_network_rds) %>% distinct(from, to)
ligand_target_matrix <- readRDS(ligand_target_matrix_rds)
weighted_networks <- readRDS(weighted_networks_rds)

# ------------------------
# 3) Define potential ligands (sender-focused)
#    - First: ligands whose receptors are expressed in receiver
#    - Then: keep only ligands expressed in sender populations
# ------------------------
expressed_genes_receiver <- get_expressed_genes(receiver_celltype, seuratObj, pct = pct_expr)

all_receptors <- unique(lr_network$to)
expressed_receptors <- intersect(all_receptors, expressed_genes_receiver)

potential_ligands <- lr_network %>%
  filter(to %in% expressed_receptors) %>%
  pull(from) %>% unique()

sender_celltypes <- levels(Idents(seuratObj))

list_expressed_genes_sender <- lapply(
  sender_celltypes,
  get_expressed_genes,
  seurat_obj = seuratObj,
  pct = pct_expr
)
expressed_genes_sender <- unique(unlist(list_expressed_genes_sender))

potential_ligands_focused <- intersect(potential_ligands, expressed_genes_sender)

message(sprintf("Receiver expressed genes: %d", length(expressed_genes_receiver)))
message(sprintf("Potential ligands (receptor-expressed): %d", length(potential_ligands)))
message(sprintf("Potential ligands (sender-focused): %d", length(potential_ligands_focused)))

stopifnot(length(potential_ligands_focused) > 0)

# ------------------------
# 4) Define gene set of interest (genes_F8)
# ------------------------
get_geneset_from_markers <- function(df, cluster_col, gene_col, p_col, lfc_col,
                                     cluster_name, p_cut, lfc_cut) {
  df %>%
    filter(.data[[cluster_col]] == cluster_name) %>%
    filter(.data[[p_col]] <= p_cut) %>%
    filter(abs(.data[[lfc_col]]) >= lfc_cut) %>%
    pull(.data[[gene_col]]) %>%
    unique()
}

if (geneset_source == "FB_markers") {
  all_degs <- readRDS(fb_markers_rds)
  genes_F8 <- get_geneset_from_markers(
    df = all_degs,
    cluster_col = "cluster", gene_col = "gene",
    p_col = "p_val_adj", lfc_col = "avg_log2FC",
    cluster_name = fb_cluster, p_cut = padj_cut, lfc_cut = logfc_cut
  )
} else {
  deg_df <- readRDS(external_markers_rds)
  genes_F8 <- get_geneset_from_markers(
    df = deg_df,
    cluster_col = "cluster", gene_col = "gene",
    p_col = "p_val_adj", lfc_col = "avg_log2FC",
    cluster_name = external_cluster, p_cut = padj_cut, lfc_cut = external_logfc_cut
  )
}

genes_F8 <- intersect(genes_F8, rownames(ligand_target_matrix))
stopifnot(length(genes_F8) > 0)

message(sprintf("Gene set of interest (in ligand_target_matrix): %d", length(genes_F8)))

# ------------------------
# 5) Background genes
# ------------------------
background_expressed_genes <- intersect(expressed_genes_receiver, rownames(ligand_target_matrix))
message(sprintf("Background expressed genes: %d", length(background_expressed_genes)))

# ------------------------
# 6) Ligand activity (sender-focused) + AUPR heatmap
# ------------------------
ligand_activities <- predict_ligand_activities(
  geneset = genes_F8,
  background_expressed_genes = background_expressed_genes,
  ligand_target_matrix = ligand_target_matrix,
  potential_ligands = potential_ligands_focused
) %>%
  arrange(desc(aupr_corrected))

best_upstream_ligands <- ligand_activities %>%
  slice_head(n = min(top_n_ligands, n())) %>%
  pull(test_ligand) %>%
  unique()

vis_ligand_aupr <- ligand_activities %>%
  filter(test_ligand %in% best_upstream_ligands) %>%
  select(test_ligand, aupr_corrected) %>%
  column_to_rownames("test_ligand") %>%
  arrange(aupr_corrected) %>%
  as.matrix()

p_ligand_aupr <- make_heatmap_ggplot(
  vis_ligand_aupr,
  x_name = "Prioritized ligands",
  y_name = "Ligand activity",
  legend_title = "AUPR",
  color = "darkorange"
) + theme(axis.text.x.top = element_blank())

print(p_ligand_aupr)

# ------------------------
# 7) Ligand-target heatmap (sender-focused)
# ------------------------
active_ligand_target_links_df <- lapply(
  best_upstream_ligands,
  get_weighted_ligand_target_links,
  geneset = genes_F8,
  ligand_target_matrix = ligand_target_matrix,
  n = top_n_targets
) %>%
  bind_rows() %>%
  tidyr::drop_na()

active_ligand_target_links <- prepare_ligand_target_visualization(
  ligand_target_df = active_ligand_target_links_df,
  ligand_target_matrix = ligand_target_matrix,
  cutoff = lt_cutoff_quantile
)

order_ligands <- intersect(best_upstream_ligands, colnames(active_ligand_target_links)) %>% rev()
order_targets <- intersect(unique(active_ligand_target_links_df$target), rownames(active_ligand_target_links))

vis_ligand_target <- t(active_ligand_target_links[order_targets, order_ligands, drop = FALSE])

p_ligand_target <- make_heatmap_ggplot(
  vis_ligand_target,
  x_name = "Prioritized ligands",
  y_name = "Predicted target genes",
  color = "purple",
  legend_title = "Regulatory potential"
) + scale_fill_gradient2(low = "whitesmoke", high = "purple")

print(p_ligand_target)

# ------------------------
# 8) Ligand-receptor heatmap (sender-focused)
# ------------------------
ligand_receptor_links_df <- get_weighted_ligand_receptor_links(
  ligands = best_upstream_ligands,
  receptors = expressed_receptors,
  lr_network = lr_network,
  weighted_networks = weighted_networks$lr_sig
)

vis_ligand_receptor_network <- prepare_ligand_receptor_visualization(
  ligand_receptor_links_df,
  best_upstream_ligands,
  order_hclust = "both"
)

p_ligand_receptor <- make_heatmap_ggplot(
  t(vis_ligand_receptor_network),
  y_name = "Ligands",
  x_name = "Receptors",
  color = "mediumvioletred",
  legend_title = "Prior interaction potential"
)

print(p_ligand_receptor)

# ------------------------
# 9) Sender expression DotPlot for top ligands
# ------------------------
p_dotplot <- DotPlot(
  object   = seuratObj,
  features = rev(best_upstream_ligands),
  cols     = "RdYlBu"
) +
  coord_flip() +
  scale_y_discrete(position = "right") +
  scale_x_discrete(position = "bottom") +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
  )

print(p_dotplot)
