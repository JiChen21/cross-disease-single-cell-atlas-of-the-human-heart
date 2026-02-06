suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggpubr)
  library(emmeans)
  library(speckle)
})

# ---------- Parameters ----------
rds_path        <- "~/.../FBs_sca.rds"
combine_F8_F3   <- TRUE
condition_order <- c("normal","HCM","ACM","AS","MI","ICM","DCM","HF","COVID19")
region_keep     <- "LV"
normal_ds_only  <- "HCA"
label_mode      <- "stars"   # "stars" or "fdr"

# ---------- Read Seurat object ----------
# FBs <- readRDS(rds_path)

need_cols <- c("cell_type_V3","condition_v2","region","donor","dataset_name")
stopifnot(all(need_cols %in% colnames(FBs@meta.data)))

# ---------- 1) Region subset: LV only, AS all regions (lack of sample) ----------
meta0 <- FBs@meta.data
keep_region <- with(
  meta0,
  (condition_v2 == "AS") |                      # AS: no region restriction
    (!is.na(region) & region %in% region_keep)  # Others: LV only
)
FBs <- subset(FBs, cells = colnames(FBs)[keep_region])

# ---------- 2) Normal: use high-quality HCA only ----------
keep_normal_hca <- with(
  FBs@meta.data,
  (condition_v2 != "normal") | (dataset_name %in% normal_ds_only)
)
FBs <- subset(FBs, cells = colnames(FBs)[keep_normal_hca])

FBs$condition_v2 <- droplevels(FBs$condition_v2)

present <- intersect(condition_order, levels(FBs$condition_v2))
if (length(present) == 0) stop("No overlap between condition_v2 and condition_order. Please check metadata.")

# To avoid factor becoming NA, explicitly keep groups in 'present'
FBs <- subset(FBs, subset = condition_v2 %in% present)

FBs$condition_v2 <- factor(as.character(FBs$condition_v2),
                           levels = present, ordered = TRUE)

# ---------- 4) Merge / select subpopulation ----------
if (combine_F8_F3) {
  FBs$cell_type_V3_merged <- as.character(FBs$cell_type_V3)
  FBs$cell_type_V3_merged[FBs$cell_type_V3 %in% c("F8_ITM2B+","F3_Int")] <- "F3F8_quiescent"
  FBs$cell_type_V3_merged <- factor(FBs$cell_type_V3_merged)
  ct_focus <- "F3F8_quiescent"
} else {
  FBs$cell_type_V3_merged <- FBs$cell_type_V3
  ct_focus <- "F8_ITM2B+"
}

# ---------- 5) Donor as replicate unit ----------
FBs <- subset(FBs, cells = colnames(FBs)[!is.na(FBs$donor)])
FBs$sample <- factor(FBs$donor)
FBs$group  <- factor(FBs$condition_v2, levels = present, ordered = TRUE)
Idents(FBs) <- FBs$cell_type_V3_merged

# ---------- 6) Per-donor proportion ----------
meta_tbl <- FBs@meta.data %>%
  as_tibble(rownames = "cell") %>%
  transmute(
    sample    = sample,
    group     = group,
    cell_type = .data[["cell_type_V3_merged"]]
  )

counts_tbl <- meta_tbl %>%
  dplyr::count(sample, group, cell_type)

counts_full <- counts_tbl %>%
  complete(
    nesting(sample, group),
    cell_type = unique(counts_tbl$cell_type),
    fill = list(n = 0)
  )

props_by_donor <- counts_full %>%
  group_by(sample, group) %>%
  mutate(
    n_total = sum(n),
    prop    = if_else(n_total > 0, n / n_total, NA_real_)
  ) %>%
  ungroup()

props_by_donor$group <- factor(props_by_donor$group,
                               levels = present, ordered = TRUE)

df_focus <- props_by_donor %>%
  filter(cell_type == ct_focus)

stopifnot(nrow(df_focus) > 0)

# ---------- 7) Group mean ± 95%CI (for printing only; NOT plotted) ----------
sum_focus <- df_focus %>%
  group_by(group) %>%
  summarise(
    mean_prop = mean(prop, na.rm = TRUE),
    se        = stats::sd(prop, na.rm = TRUE) / sqrt(sum(!is.na(prop))),
    n_donor   = n_distinct(sample),
    .groups   = "drop"
  ) %>%
  mutate(
    ci_low = pmax(0, mean_prop - 1.96 * se),
    ci_up  = pmin(1, mean_prop + 1.96 * se)
  )

cat("\n===== Per-group descriptive statistics (mean ± 95%CI) =====\n")
print(sum_focus)

# ---------- 8) GLM (binomial) + emmeans ----------
if (!("normal" %in% levels(FBs$group))) {
  stop("The current subset does not contain the 'normal' group. Cannot perform Dunnett reference comparison.")
}

df_cnt <- counts_full %>%
  group_by(sample, group) %>%
  mutate(n_total = sum(n)) %>%
  ungroup() %>%
  filter(cell_type == ct_focus) %>%
  transmute(
    sample,
    group = factor(group, levels = present, ordered = TRUE),
    k = n,
    n = n_total
  )

m <- glm(cbind(k, n - k) ~ group, family = binomial, data = df_cnt)

emm_grp  <- emmeans(m, ~ group)
emm_resp <- summary(emm_grp, type = "response")

ref_idx   <- which(levels(df_cnt$group) == "normal")
cmp_logit <- contrast(emm_grp, method = "trt.vs.ctrl", ref = ref_idx)
res_dun   <- test(cmp_logit, adjust = "dunnett", side = "<")

cmp_resp <- contrast(
  regrid(emm_grp, transform = "response"),
  method = "trt.vs.ctrl", ref = ref_idx
)
rd <- summary(cmp_resp, infer = c(TRUE, TRUE), adjust = "sidak", side = "<")

# ---------- 9) Organize results table ----------
df_dun <- as.data.frame(res_dun)
stat_col <- intersect(c("t.ratio","z.ratio","statistic"), names(df_dun))
if (length(stat_col) == 0) stat_col <- NA_character_
df_dun$stat <- if (!is.na(stat_col[1])) df_dun[[stat_col[1]]] else NA_real_

tab_logit <- df_dun %>%
  transmute(
    group = sub(" - normal","", as.character(contrast)),
    estimate_logit = estimate,
    SE = SE,
    stat = stat,
    p_dunnett = p.value
  )

emm_resp_df <- as.data.frame(emm_resp)
low_prob <- if ("asymp.LCL" %in% names(emm_resp_df)) "asymp.LCL" else "lower.CL"
up_prob  <- if ("asymp.UCL" %in% names(emm_resp_df)) "asymp.UCL" else "upper.CL"
num_cols <- setdiff(names(emm_resp_df),
                    c("group",".group","SE","df",low_prob,up_prob))
num_cols <- num_cols[vapply(emm_resp_df[num_cols], is.numeric, TRUE)]
prob_col <- if (length(num_cols) > 0) num_cols[1] else NA_character_

emm_prob <- emm_resp_df %>%
  transmute(
    group    = as.character(group),
    prob_hat = if (!is.na(prob_col)) .data[[prob_col]] else NA_real_,
    prob_low = .data[[low_prob]],
    prob_up  = .data[[up_prob]]
  )

rd_df  <- as.data.frame(rd)
low_col <- intersect(c("lower.CL","asymp.LCL","LCL"),  names(rd_df))
up_col  <- intersect(c("upper.CL","asymp.UCL","UCL"),  names(rd_df))
if (length(low_col) == 0 || length(up_col) == 0)
  stop("Cannot find confidence interval columns in 'rd'.")

tab_rd <- rd_df %>%
  transmute(
    group     = sub(" - normal","", as.character(contrast)),
    risk_diff = estimate,
    rd_low    = .data[[low_col[1]]],
    rd_up     = .data[[up_col[1]]]
  )

fmt_p <- function(p, floor = 1e-300) {
  ifelse(
    is.na(p), NA_character_,
    ifelse(
      p < floor, paste0("<", format(floor, scientific = TRUE)),
      format(p, digits = 3, scientific = TRUE)
    )
  )
}

p_normal <- emm_prob$prob_hat[emm_prob$group == "normal"][1]

tab <- tab_logit %>%
  left_join(emm_prob, by = "group") %>%
  left_join(tab_rd,  by = "group") %>%
  mutate(
    OR            = exp(estimate_logit),
    prob_normal   = p_normal,
    risk_diff     = ifelse(is.na(risk_diff), prob_hat - prob_normal, risk_diff),
    p_dunnett_fmt = fmt_p(p_dunnett)
  ) %>%
  select(
    group, prob_normal, prob_hat, risk_diff, rd_low, rd_up,
    estimate_logit, OR, SE, stat, p_dunnett, p_dunnett_fmt
  ) %>%
  arrange(p_dunnett)

print(tab, digits = 4, row.names = FALSE)

# ---------- 10) Prepare significance annotation dataframe ----------
present_groups <- levels(df_focus$group)

cond_cols <- c(
  "normal"="#b8e186","HCM"="#fdb462","ACM"="#fccde5","AS"="#fee090",
  "MI"="#d6604d","ICM"="#1d91c0","DCM"="#fb8072","HF"="#c51b7d","COVID19"="#17becf"
)
cond_cols_use <- cond_cols[names(cond_cols) %in% present_groups]
cond_cols_use <- cond_cols_use[match(present_groups, names(cond_cols_use))]

p_to_stars <- function(p) dplyr::case_when(
  is.na(p)    ~ NA_character_,
  p <= 1e-4   ~ "****",
  p <= 1e-3   ~ "***",
  p <= 1e-2   ~ "**",
  p <= 5e-2   ~ "*",
  TRUE        ~ NA_character_
)

base_y <- max(df_focus$prop, na.rm = TRUE) + 0.06

pv_df <- tab %>%
  transmute(
    group1 = "normal",
    group2 = group,
    p      = p_dunnett,
    label  = if (label_mode == "fdr")
      paste0("Dunnett p=", p_dunnett_fmt)
    else p_to_stars(p_dunnett),
    rankx      = match(group, present_groups),
    y.position = base_y + (rankx - 1L) * 0.08
  ) %>%
  filter(!is.na(label))

# ---------- 11) Main plot with significance (BOX + DONOR POINTS; no mean±CI line) ----------
y_upper <- max(df_focus$prop, na.rm = TRUE)
if (nrow(pv_df) > 0) {
  y_upper <- max(y_upper, max(pv_df$y.position, na.rm = TRUE))
}
y_upper <- y_upper + 0.06

p_focus <- ggplot(df_focus, aes(x = group, y = prop, fill = group, color = group)) +
  geom_boxplot(width = 0.72, outlier.shape = NA, alpha = 0.85, linewidth = 0.5) +
  geom_point(
    position = position_jitter(width = 0.12, height = 0),
    size = 1.6, alpha = 0.9, show.legend = FALSE
  ) +
  scale_y_continuous(
    limits = c(0, y_upper),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  scale_fill_manual(values = cond_cols_use, drop = FALSE) +
  scale_colour_manual(values = cond_cols_use, drop = FALSE) +
  labs(
    title    = paste0(ct_focus, " proportion per donor (non-AS: LV only; AS: all regions)"),
    subtitle = "Binomial GLM + emmeans: Dunnett (logit) vs normal",
    x = NULL, y = "Proportion (per donor)"
  ) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1),
    legend.position = "none",
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 10),
    plot.margin = margin(t = 16, r = 10, b = 6, l = 6)
  )

if (nrow(pv_df) > 0) {
  p_focus <- p_focus +
    ggpubr::stat_pvalue_manual(
      pv_df,
      label         = "label",
      xmin          = "group1", xmax = "group2",
      y.position    = "y.position",
      tip.length    = 0.01,
      step.increase = 0,
      bracket.size  = 0.5,
      size          = if (label_mode == "fdr") 3.6 else 4,
      hide.ns       = TRUE,
      inherit.aes   = FALSE
    )
}

print(p_focus)

# ---------- 12) Simplified version: boxplot + donor points only ----------
y_upper2 <- max(df_focus$prop, na.rm = TRUE) + 0.06

p_focus2 <- ggplot(df_focus, aes(x = group, y = prop, fill = group, color = group)) +
  geom_boxplot(width = 0.72, outlier.shape = NA, alpha = 0.85, linewidth = 0.5) +
  geom_point(
    position = position_jitter(width = 0.12, height = 0),
    size = 1.8, alpha = 0.9, show.legend = FALSE
  ) +
  scale_y_continuous(
    limits = c(0, y_upper2),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  scale_fill_manual(values = cond_cols_use, drop = FALSE) +
  scale_colour_manual(values = cond_cols_use, drop = FALSE) +
  labs(
    title = paste0(ct_focus, " proportion per donor (non-AS: LV only; AS: all regions)"),
    x = NULL, y = "Proportion (per donor)"
  ) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(size = 13, face = "bold", margin = margin(t = 4)),
    legend.position = "none",
    plot.title = element_text(size = 16, face = "bold"),
    plot.margin = margin(t = 10, r = 10, b = 6, l = 6)
  )

print(p_focus2)

# ---------- 13) Overall speckle reference ----------
prop_res <- speckle::propeller(
  clusters  = as.character(FBs$cell_type_V3_merged),
  sample    = as.character(FBs$sample),
  group     = as.character(FBs$group),
  transform = "logit", robust = TRUE, trend = FALSE
)
prop_res$CellType <- rownames(prop_res)
fdr_overall <- prop_res$FDR[prop_res$CellType == ct_focus][1]
cat(sprintf("\n[Overall propeller FDR (logit) for %s] = %.2e\n", ct_focus, fdr_overall))
