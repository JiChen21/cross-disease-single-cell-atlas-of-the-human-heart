library(SCENIC)
library(dplyr)
library(corrplot)

# Load TF activity data
auc_mat <- read.table(
  "~/decoupler/FB_TFactivity_ulm.tsv",
  sep = "\t",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

# Transpose: rows = TFs, columns = cells
AUC <- t(as.matrix(auc_mat))

# Load Monocle2 data
#cds <- readRDS("~/combined_cds.rds")
pd <- pData(cds)

# Align State with AUC matrix
state_vec <- pd$State
names(state_vec) <- rownames(pd)
state_vec <- state_vec[colnames(AUC)]

# Check alignment
sum(is.na(state_vec))

# Calculate z-scores for each TF
auc_mat_num <- data.matrix(auc_mat)
auc_z <- scale(auc_mat_num)

# Calculate mean z-score per State per TF
df <- as.data.frame(auc_z)
df$State <- state_vec

state_tf <- df %>%
  group_by(State) %>%
  summarise(
    across(
      .cols = where(is.numeric),
      .fns  = ~ mean(.x, na.rm = TRUE)
    )
  ) %>%
  ungroup()

mat_state_tf <- as.matrix(state_tf[, -1])
rownames(mat_state_tf) <- state_tf$State

# Calculate correlation matrix
cor_mat <- cor(t(mat_state_tf), method = "pearson")
diag(cor_mat) <- 1

# Set color scheme
col_fun <- colorRampPalette(c("#41b6c4", "#f7f7f7", "#fd8d3c"))

# Create plot with adjusted margins
op <- par(xpd = NA, mar = c(6, 6, 11, 8))

# Plot numbers in lower triangle
corrplot(
  cor_mat,
  method = "number",
  type = "full",
  tl.col = "black",
  tl.srt = 0,
  tl.cex = 1.1,
  number.cex = 0.85,
  col = "black",
  cl.pos = "n",
  addgrid.col = "grey85",
  diag = TRUE,
  tl.offset = 0.8,
  mar = c(6, 6, 11, 8)
)

# Add pie chart in upper triangle with colorbar
corrplot(
  cor_mat,
  add = TRUE,
  method = "pie",
  type = "upper",
  diag = FALSE,
  tl.pos = "n",
  col = col_fun(200),
  cl.lim = c(-1, 1),
  cl.length = 11,
  cl.ratio = 0.2,
  cl.align.text = "l",
  cl.cex = 0.9,
  tl.offset = 0.8,
  mar = c(6, 6, 11, 8)
)

par(op)