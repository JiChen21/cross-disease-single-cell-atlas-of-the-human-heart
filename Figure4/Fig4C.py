import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# -----------------------------
# Input: grouped summary (one row per receiver group)
# -----------------------------
in_csv = "/data/chenji/.../F8_grouped_summary.csv"
out_pdf = "/data/chenji/.../F8_sender_strength_dotplot.pdf"
os.makedirs(os.path.dirname(out_pdf), exist_ok=True)

df = pd.read_csv(in_csv)

need = {"group", "sum_score", "mean_score", "mean_means"}
missing = need - set(df.columns)
if missing:
    raise ValueError(f"Missing columns in {in_csv}: {sorted(missing)}")

# Keep a stable, interpretable ordering for labels (optional)
df = df.sort_values("sum_score", ascending=False).reset_index(drop=True)

# -----------------------------
# Group -> color mapping
# -----------------------------
color_map = {
    "FB": "#8dd3c7",
    "Myeloid": "#bf812d",
    "EC": "#bebada",
    "Meso": "#ffff33",
    "Mural": "#fb8072",     
    "Lymphoid": "#80b1d3",
    "CM": "#fdb462",       
    "Neural": "#b3de69",
    "Adip": "#fccde5",
    "Mast": "#d9d9d9",
}

def map_color(g: str) -> str:
    if g in ("PC", "SMC"):
        key = "Mural"
    elif g == "vCM":
        key = "CM"
    elif g == "Mesothelial":
        key = "Meso"
    else:
        key = g
    return color_map.get(key, "#cccccc")

colors = df["group"].map(map_color).to_numpy()

# -----------------------------
# Bubble size: mean_means -> marker area (points^2)
# -----------------------------
mm = df["mean_means"].to_numpy(dtype=float)
mm_min, mm_max = float(np.nanmin(mm)), float(np.nanmax(mm))
min_s, max_s = 30.0, 180.0

sizes = ((mm - mm_min) / (mm_max - mm_min + 1e-12)) * (max_s - min_s) + min_s
sizes = np.nan_to_num(sizes, nan=min_s)

# -----------------------------
# Plot: x=mean_score, y=sum_score, size=mean_means, color=group
# -----------------------------
fig, ax = plt.subplots(figsize=(4, 5))

sc = ax.scatter(
    df["mean_score"].to_numpy(float),
    df["sum_score"].to_numpy(float),
    s=sizes,
    c=colors,
    alpha=0.85,
    edgecolors="black",
    linewidths=0.3,
)

ax.set_xlabel("Average Interaction Specificity (mean_score)")
ax.set_ylabel("Total Interaction Strength (sum_score)")
ax.set_title("F8_PSH → Cell Groups (bubble size = mean_means)")

for _, r in df.iterrows():
    x = float(r["mean_score"])
    y = float(r["sum_score"])
    lab = str(r["group"])
    if lab == "Myeloid":
        continue
    ax.text(x, y, lab, fontsize=8, ha="center", va="center")

if (df["group"] == "Myeloid").any():
    r = df.loc[df["group"] == "Myeloid"].iloc[0]
    ax.annotate(
        "Myeloid",
        xy=(float(r["mean_score"]), float(r["sum_score"])),
        xytext=(8, 0),
        textcoords="offset points",
        ha="left",
        va="center",
        fontsize=8,
    )

ax.margins(x=0.03, y=0.06)

# -----------------------------
# Legends: (1) color legend (groups) (2) size legend (mean_means)
# -----------------------------
# Color legend
handles = []
seen = set()
for g in df["group"].tolist():
    if g in seen:
        continue
    seen.add(g)
    handles.append(mpatches.Patch(color=map_color(g), label=g))

leg1 = ax.legend(
    handles=handles,
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    title="Cell group",
    frameon=False,
)
ax.add_artist(leg1)

def size_to_mm(s):
    return ((s - min_s) / (max_s - min_s + 1e-12)) * (mm_max - mm_min) + mm_min

size_handles, size_labels = sc.legend_elements(
    prop="sizes",
    num=4,
    fmt="{x:.2f}",
    func=size_to_mm,
)

ax.legend(
    size_handles,
    size_labels,
    title="mean_means",
    loc="lower right",
    frameon=False,
)

plt.tight_layout()

fig.savefig(out_pdf, format="pdf", bbox_inches="tight")
plt.show()
