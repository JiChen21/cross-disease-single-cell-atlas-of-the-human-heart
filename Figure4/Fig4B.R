library(circlize)

# -------------------------
# Input
# -------------------------
df <- read.csv(
  "~/.../F8_DEGs_cpdb/F8_grouped_summary.csv",
  stringsAsFactors = FALSE
)

# -------------------------
# Color palette + label-to-color mapping
# -------------------------
palette <- c(
  FB="#8dd3c7", Myel="#bf812d", EC="#bebada", Meso="#ffff33",
  Mural="#fb8072", Lymp="#80b1d3", CM="#fdb462", Neural="#b3de69",
  Adip="#fccde5", Mast="#d9d9d9"
)

map_color <- function(lbl) {
  key <- lbl
  if (lbl %in% c("PC", "SMC")) key <- "Mural"
  if (lbl == "vCM")           key <- "CM"
  if (lbl == "Mesothelial")   key <- "Meso"
  if (!key %in% names(palette)) return("#cccccc")
  palette[[key]]
}

# -------------------------
# 1) Robust min-max scaling (5–95% quantiles), clipped to [0,1]
# -------------------------
robust_minmax <- function(x, lo = 0.05, hi = 0.95) {
  q <- quantile(x, probs = c(lo, hi), na.rm = TRUE)
  z <- (x - q[1]) / (q[2] - q[1])
  pmin(pmax(z, 0), 1)
}

S <- robust_minmax(df$sum_score)
M <- robust_minmax(df$mean_score)
E <- robust_minmax(df$mean_means)

# -------------------------
# 2) Weighted geometric mean (equal weights by default)
# -------------------------
alpha <- 1.0; beta <- 1.0; gamma <- 1.0
df$W_geom <- (S^alpha * M^beta * E^gamma)^(1 / (alpha + beta + gamma))

# -------------------------
# 3) Visual compression + map to line width
# -------------------------
w <- sqrt(df$W_geom)
w <- 1 + 19 * (w - min(w)) / (max(w) - min(w) + 1e-12)

# -------------------------
# 4) Build edge list: F8_ITM2B+ -> group
# -------------------------
edges <- data.frame(
  from  = "F8_ITM2B+",
  to    = df$group,
  value = w,
  stringsAsFactors = FALSE
)

link_cols <- vapply(edges$to, map_color, character(1))

all_labels <- unique(c(edges$from, edges$to))
grid.col <- setNames(vapply(all_labels, map_color, character(1)), all_labels)
grid.col["F8_ITM2B+"] <- "#dd3497"

# -------------------------
# 5) Draw chord diagram
# -------------------------
circos.clear()

chordDiagram(
  x               = edges,
  grid.col        = grid.col,
  col             = link_cols,
  directional     = 1,
  direction.type  = "arrows",
  link.arr.type   = "big.arrow",  
  link.arr.col    = link_cols,
  link.lwd        = edges$value,
  transparency    = 0.25,
  annotationTrack = "grid",
  preAllocateTracks = list(track.height = 0.12),
  small.gap       = 4             
)

# -------------------------
# 6) Add sector labels on track 1 
# -------------------------
circos.trackPlotRegion(
  track.index = 1,
  panel.fun = function(x, y) {
    sector.name <- get.cell.meta.data("sector.index")
    xlim <- get.cell.meta.data("xlim")
    ylim <- get.cell.meta.data("ylim")
    
    circos.text(
      x = mean(xlim),
      y = ylim[1] + mm_y(2),   # inward shift to avoid clipping
      labels = sector.name,
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(0, 0.5),
      cex = 0.8,
      font = 2
    )
  },
  bg.border = NA
)
