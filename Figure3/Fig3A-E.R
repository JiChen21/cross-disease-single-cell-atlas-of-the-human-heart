library(monocle)
library(ggplot2)
library(dplyr)
library(scales)
library(RColorBrewer)
library(cowplot)

# Load Monocle2 data
cds <- readRDS("~/combined_cds.rds")

# Define colors
fb_cols <- c(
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

state_cols <- c(
  "1" = "#66c2a5",
  "2" = "#fc8d62", 
  "3" = "#8da0cb",
  "4" = "#e78ac3",
  "5" = "#a6d854"
)

# Set cell type order
pd <- pData(cds)
pd$cell_type_V3 <- factor(pd$cell_type_V3, levels = names(fb_cols))
pData(cds) <- pd

# Plot trajectories
p_state <- plot_cell_trajectory(
  cds,
  color_by  = "State",
  cell_size = 0.4
) +
  scale_color_manual(
    values = state_cols,
    name   = "State",
    guide  = guide_legend(override.aes = list(size = 4))
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold")
  )

p_fb <- plot_cell_trajectory(
  cds,
  color_by  = "cell_type_V3",
  cell_size = 0.4
) +
  scale_color_manual(
    values = fb_cols,
    drop   = FALSE,
    name   = "FB subtype",
    guide  = guide_legend(override.aes = list(size = 4))
  ) +
  theme_classic()

p_fb

# Roe
library(tidyr)

pd <- as.data.frame(pData(cds))

pd <- pd %>% filter(State %in% names(state_cols))

pd$cell_type_V3 <- factor(pd$cell_type_V3, levels = fb_levels, ordered = TRUE)
pd$State        <- factor(pd$State, levels = names(state_cols), ordered = TRUE)

st_counts <- pd %>%
  count(State, cell_type_V3, name = "n_observed") %>%
  mutate(State = as.character(State), cell_type_V3 = as.character(cell_type_V3))

all_combinations <- expand.grid(
  State        = as.character(levels(pd$State)),
  cell_type_V3 = as.character(levels(pd$cell_type_V3)),
  stringsAsFactors = FALSE
)

st_counts <- all_combinations %>%
  left_join(st_counts, by = c("State", "cell_type_V3")) %>%
  replace_na(list(n_observed = 0)) %>%
  mutate(
    State        = factor(State, levels = levels(pd$State), ordered = TRUE),
    cell_type_V3 = factor(cell_type_V3, levels = levels(pd$cell_type_V3), ordered = TRUE)
  )

# row total: total cells per State
total_per_state <- st_counts %>%
  group_by(State) %>%
  summarise(total_in_state = sum(n_observed), .groups = "drop")

# overall proportion: each cell_type proportion in all cells (within the filtered pd)
overall_counts <- pd %>%
  count(cell_type_V3, name = "n_total_subtype") %>%
  ungroup()

total_all <- sum(overall_counts$n_total_subtype)
overall_counts <- overall_counts %>%
  mutate(overall_proportion = n_total_subtype / total_all)

# expected & Ro/e
st_expected <- st_counts %>%
  left_join(overall_counts, by = "cell_type_V3") %>%
  left_join(total_per_state, by = "State") %>%
  mutate(
    n_expected = total_in_state * overall_proportion,
    Ro_e       = n_observed / n_expected,
    obs_pct    = ifelse(total_in_state > 0, 100 * n_observed / total_in_state, NA_real_),
    Ro_e       = ifelse(is.finite(Ro_e), Ro_e, NA_real_)
  )

finite_vals <- log2(st_expected$Ro_e[is.finite(st_expected$Ro_e) & st_expected$Ro_e > 0])
max_abs <- ifelse(length(finite_vals) == 0, 1, max(abs(finite_vals), na.rm = TRUE))
if (!is.finite(max_abs) || max_abs <= 0) max_abs <- 1

st_expected <- st_expected %>%
  mutate(
    log2_RoE = case_when(
      is.na(Ro_e) | !is.finite(Ro_e) ~ NA_real_,
      Ro_e == 0 ~ -max_abs,
      TRUE ~ log2(Ro_e)
    )
  )

p_roe_dot <- ggplot(st_expected, aes(x = State, y = cell_type_V3)) +
  geom_point(aes(size = obs_pct, color = log2_RoE), alpha = 0.9) +
  scale_size_area(
    name = "Observed %\n(within State)",
    max_size = 8
  ) +
  scale_color_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0,
    name = "log2(Ro/e)"
  ) +
  labs(
    x = "Monocle2 State",
    y = "Fibroblast subtype",
    #title = "FB subtype enrichment across Monocle2 States"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(face = "bold"),
    axis.text.y = element_text(face = "bold"),
    plot.title  = element_text(hjust = 0.5, face = "bold")
  )

p_roe_dot


# Add CytoTRACE2 score
ct2 <- readRDS("~/combined_ct2.rds")
ct_score <- ct2$CytoTRACE2_Score

ct_df <- data.frame(
  cell = names(ct_score),
  CytoTRACE2_Score = as.numeric(ct_score),
  row.names = names(ct_score),
  stringsAsFactors = FALSE
)

pd <- pData(cds)
common_cells <- intersect(rownames(pd), rownames(ct_df))

pd$CytoTRACE2_Score <- NA_real_
pd[common_cells, "CytoTRACE2_Score"] <- ct_df[common_cells, "CytoTRACE2_Score"]
pData(cds) <- pd

# Plot CytoTRACE2 score
ct2_plot <- plot_cell_trajectory(
  cds,
  cell_size = 0.4,
  color_by = "CytoTRACE2_Score"
) + 
  scale_color_gradientn(
    colours = brewer.pal(9, "YlOrRd"),
    name = "CytoTRACE2\nScore",
    guide = guide_colorbar(
      barwidth = unit(0.5, "cm"),
      barheight = unit(2, "cm"),
      direction = "vertical",
      title.position = "top",
      title.hjust = 0.5,
      label.position = "right"
    )
  ) +
  theme_classic() +
  theme(
    legend.position = "right",
    legend.box = "vertical"
  )

# Combined plot
combined_plot <- p_state + p_fb + ct2_plot

# Print plots
print(p_state)
print(p_fb)
print(p_roe_dot)
print(combined_plot)