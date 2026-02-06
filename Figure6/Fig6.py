# Figure 6A:
import scFates as scf
import scanpy as sc
import numpy as np
import matplotlib.pyplot as plt

FBs_subset = sc.read_h5ad("/data/chenji/.../F8_F4_scFate_v1.h5ad")

scf.pl.trajectory(FBs_subset, basis="umap",
                  arrows=True, arrow_offset=4, color_cells="t",
                  size=5)
plt.show()

# Figure 6B:
sc.pl.umap(
    FBs_subset,
    color="cell_type_V3",
    palette=palette,      
    size=6,               
    frameon=False,
    legend_loc="on data"
)

plt.show()


# Figure 6C:
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

final_result = pd.read_csv('/data/chenji/.../selected_12drugs_complete_info.csv')

def plot_unagi_bar_seaborn(final_result, top_n=20, x_max=0.5):
    # Column name fallback handling
    def pick(cols, cands):
        for c in cands:
            if c in cols: return c
        raise KeyError(f"Missing required column. Expected one of: {cands}, Available: {list(cols)}")

    cols = final_result.columns
    score_col = pick(cols, ['perturbation score','perturbation_score','score'])
    padj_col  = pick(cols, ['pval_adjusted','pvals_adj','pvals.adj'])
    name_col  = pick(cols, ['compound','drug','name'])

    # Extract top N compounds
    df = (final_result[[name_col, score_col, padj_col]]
          .dropna()
          .drop_duplicates(subset=[name_col])
          .sort_values(score_col, ascending=False)
          .head(top_n)
          .copy())

    order = df[name_col].tolist()

    # Create seaborn bar plot
    sns.set_style("white")
    plt.figure(figsize=(10, max(6, 0.4*len(df))))
    
    ax = sns.barplot(
        x=score_col, y=name_col, data=df,
        order=order, palette="viridis_r", edgecolor="black", linewidth=0.6
    )

    # Set x-axis limits
    ax.set_xlim(0.8, x_max)

    # Configure plot appearance
    ax.grid(False)
    ax.set_title('UNAGI Drug Perturbation', fontsize=16, fontweight='bold')
    ax.set_xlabel('Perturbation Score', fontsize=12)
    ax.set_ylabel('Compound', fontsize=12)

    # Significance annotation function
    def stars(p):
        return '***' if p < 1e-3 else ('**' if p < 1e-2 else ('*' if p < 0.05 else ''))

    xmin, xmax = ax.get_xlim()
    offset = 0.005
    edge_margin = 0.01

    # Add significance stars
    for i, (_, row) in enumerate(df.iterrows()):
        score = row[score_col]
        pval = row[padj_col]
        s = stars(pval)
        if not s:
            continue
            
        # Calculate text width estimate
        text_width = len(s) * 0.008 * xmax
        
        # Position stars to the right of bars
        x_pos = score + offset
        
        # Adjust position if near edge
        if x_pos + text_width > xmax - edge_margin:
            x_pos = xmax - edge_margin - text_width
            ha = 'right'
        else:
            ha = 'left'
            
        y_pos = i
        ax.text(x_pos, y_pos, s, va='center', ha=ha,
                fontsize=9, fontweight='bold', color='black',
                clip_on=True)

    plt.tight_layout()

    # Save plot
    plt.savefig('/data/chenji/.../perturbation_score_barplot_original.pdf', 
                bbox_inches='tight', dpi=300)
    plt.show()

plot_unagi_bar_seaborn(final_result, top_n=20, x_max=1)


# Figure 6G (PC plot):
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

H5AD_PATH = "/data/chenji/.../ad_vis_latent_PF4.h5ad"

MAX_PLOT_PER_GROUP = 2000
RANDOM_STATE = 0
N_NEIGHBORS = 50
PAGA_EDGE_THRESHOLD = 0.0
EDGE_LW_BASE = 0.4
EDGE_LW_SCALE = 5.0
K_NEAREST_PER_GROUP = 500

BASE_COLORS = {
    "F3": "#bebada",
    "F4": "#fb8072",
    "F8": "#fccde5",
}
PERT_COLOR = "orange"
PREFERRED_BASE_ORDER = ["F8", "F3", "F4"]

def stratified_downsample_indices(labels: np.ndarray, max_per_group: int, seed: int = 0):
    rng = np.random.default_rng(seed)
    keep = []
    for g in pd.unique(labels):
        idx = np.where(labels == g)[0]
        if idx.size <= max_per_group:
            keep.append(idx)
        else:
            keep.append(rng.choice(idx, size=max_per_group, replace=False))
    keep = np.concatenate(keep)
    keep.sort()
    return keep

def k_nearest_to_centroid_mask(XY: np.ndarray, labels: np.ndarray, centroids: dict, k: int):
    n = XY.shape[0]
    mask = np.zeros(n, dtype=bool)
    for g in pd.unique(labels):
        idx = np.where(labels == g)[0]
        if idx.size == 0:
            continue
        cen = centroids[g]
        d2 = np.sum((XY[idx] - cen) ** 2, axis=1)
        kk = min(k, idx.size)
        sel_local = np.argpartition(d2, kth=kk - 1)[:kk]
        sel = idx[sel_local]
        mask[sel] = True
    return mask

ad = sc.read_h5ad(H5AD_PATH)
if "X_latent" not in ad.obsm:
    raise ValueError("Missing ad.obsm['X_latent'] in saved h5ad.")
if "group" not in ad.obs:
    raise ValueError("Missing ad.obs['group'] in saved h5ad.")

run_cfg = ad.uns.get("run_cfg", {})
drug = run_cfg.get("DRUG_NAME", "drug")
delta = run_cfg.get("DELTA", None)
P_LABEL = run_cfg.get("P_LABEL", None)

groups_all = list(pd.Categorical(ad.obs["group"]).categories) if str(ad.obs["group"].dtype) == "category" else sorted(ad.obs["group"].astype(str).unique())
if P_LABEL is None:
    candidates = [g for g in groups_all if g not in BASE_COLORS]
    P_LABEL = candidates[0] if len(candidates) == 1 else (candidates[-1] if len(candidates) > 0 else "PERT")

group_colors = dict(BASE_COLORS)
group_colors[P_LABEL] = PERT_COLOR

grp = ad.obs["group"].astype(str).values
keep = stratified_downsample_indices(grp, max_per_group=MAX_PLOT_PER_GROUP, seed=RANDOM_STATE)
ad_plot = ad[keep].copy()
grp_plot = ad_plot.obs["group"].astype(str).values

print(f"[INFO] After stratified downsample: {ad_plot.n_obs}")
print(pd.Series(grp_plot).value_counts())

XY = PCA(n_components=2, random_state=RANDOM_STATE).fit_transform(ad_plot.obsm["X_latent"])
ad_plot.obsm["X_pca2"] = XY

sc.pp.neighbors(ad_plot, use_rep="X_latent", n_neighbors=N_NEIGHBORS)
sc.tl.paga(ad_plot, groups="group")

conn = ad_plot.uns["paga"]["connectivities"].toarray()
groups = list(ad_plot.obs["group"].cat.categories)

cent = {}
for g in groups:
    m = (grp_plot == g)
    cent[g] = XY[m].mean(axis=0)

disp_mask = k_nearest_to_centroid_mask(
    XY=XY, labels=grp_plot, centroids=cent, k=K_NEAREST_PER_GROUP
)

plot_groups = [g for g in (PREFERRED_BASE_ORDER + [P_LABEL]) if g in groups] + [g for g in groups if g not in (PREFERRED_BASE_ORDER + [P_LABEL])]

plt.figure(figsize=(7.2, 6.2))

for g in plot_groups:
    m = (grp_plot == g)
    m_show = m & disp_mask
    plt.scatter(
        XY[m_show, 0], XY[m_show, 1],
        s=4, alpha=0.45,
        c=group_colors.get(g, "#999999"),
        label=g
    )

for g in plot_groups:
    x, y = cent[g]
    plt.scatter(
        [x], [y],
        s=180, c=group_colors.get(g, "#999999"),
        edgecolor="black", linewidth=1.0, zorder=10
    )

for i in range(len(groups)):
    for j in range(i + 1, len(groups)):
        w = float(conn[i, j])
        if w <= PAGA_EDGE_THRESHOLD:
            continue
        gi, gj = groups[i], groups[j]
        xi, yi = cent[gi]
        xj, yj = cent[gj]
        plt.plot(
            [xi, xj], [yi, yj],
            linewidth=EDGE_LW_BASE + EDGE_LW_SCALE * w,
            alpha=0.8, color="black", zorder=9
        )

plt.xlabel("PC1")
plt.ylabel("PC2")
plt.legend(frameon=False, fontsize=9, markerscale=2)
plt.tight_layout()
plt.show()


# Figure 6H (PC plot):
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

H5AD_PATH = "/data/chenji/.../ad_vis_latent_PF3.h5ad"

MAX_PLOT_PER_GROUP = 2000
RANDOM_STATE = 0
N_NEIGHBORS = 50
PAGA_EDGE_THRESHOLD = 0.0
EDGE_LW_BASE = 0.4
EDGE_LW_SCALE = 5.0
K_NEAREST_PER_GROUP = 500

BASE_COLORS = {
    "F3": "#bebada",
    "F4": "#fb8072",
    "F8": "#fccde5",
}
PERT_COLOR = "orange"
PREFERRED_BASE_ORDER = ["F8", "F3", "F4"]

def stratified_downsample_indices(labels: np.ndarray, max_per_group: int, seed: int = 0):
    rng = np.random.default_rng(seed)
    keep = []
    for g in pd.unique(labels):
        idx = np.where(labels == g)[0]
        if idx.size <= max_per_group:
            keep.append(idx)
        else:
            keep.append(rng.choice(idx, size=max_per_group, replace=False))
    keep = np.concatenate(keep)
    keep.sort()
    return keep

def k_nearest_to_centroid_mask(XY: np.ndarray, labels: np.ndarray, centroids: dict, k: int):
    n = XY.shape[0]
    mask = np.zeros(n, dtype=bool)
    for g in pd.unique(labels):
        idx = np.where(labels == g)[0]
        if idx.size == 0:
            continue
        cen = centroids[g]
        d2 = np.sum((XY[idx] - cen) ** 2, axis=1)
        kk = min(k, idx.size)
        sel_local = np.argpartition(d2, kth=kk - 1)[:kk]
        sel = idx[sel_local]
        mask[sel] = True
    return mask

ad = sc.read_h5ad(H5AD_PATH)
if "X_latent" not in ad.obsm:
    raise ValueError("Missing ad.obsm['X_latent'] in saved h5ad.")
if "group" not in ad.obs:
    raise ValueError("Missing ad.obs['group'] in saved h5ad.")

run_cfg = ad.uns.get("run_cfg", {})
drug = run_cfg.get("DRUG_NAME", "drug")
delta = run_cfg.get("DELTA", None)
P_LABEL = run_cfg.get("P_LABEL", None)

groups_all = list(pd.Categorical(ad.obs["group"]).categories) if str(ad.obs["group"].dtype) == "category" else sorted(ad.obs["group"].astype(str).unique())
if P_LABEL is None:
    candidates = [g for g in groups_all if g not in BASE_COLORS]
    P_LABEL = candidates[0] if len(candidates) == 1 else (candidates[-1] if len(candidates) > 0 else "PERT")

group_colors = dict(BASE_COLORS)
group_colors[P_LABEL] = PERT_COLOR

grp = ad.obs["group"].astype(str).values
keep = stratified_downsample_indices(grp, max_per_group=MAX_PLOT_PER_GROUP, seed=RANDOM_STATE)
ad_plot = ad[keep].copy()
grp_plot = ad_plot.obs["group"].astype(str).values

print(f"[INFO] After stratified downsample: {ad_plot.n_obs}")
print(pd.Series(grp_plot).value_counts())

XY = PCA(n_components=2, random_state=RANDOM_STATE).fit_transform(ad_plot.obsm["X_latent"])
ad_plot.obsm["X_pca2"] = XY

sc.pp.neighbors(ad_plot, use_rep="X_latent", n_neighbors=N_NEIGHBORS)
sc.tl.paga(ad_plot, groups="group")

conn = ad_plot.uns["paga"]["connectivities"].toarray()
groups = list(ad_plot.obs["group"].cat.categories)

cent = {}
for g in groups:
    m = (grp_plot == g)
    cent[g] = XY[m].mean(axis=0)

disp_mask = k_nearest_to_centroid_mask(
    XY=XY, labels=grp_plot, centroids=cent, k=K_NEAREST_PER_GROUP
)

plot_groups = [g for g in (PREFERRED_BASE_ORDER + [P_LABEL]) if g in groups] + [g for g in groups if g not in (PREFERRED_BASE_ORDER + [P_LABEL])]

plt.figure(figsize=(7.2, 6.2))

for g in plot_groups:
    m = (grp_plot == g)
    m_show = m & disp_mask
    plt.scatter(
        XY[m_show, 0], XY[m_show, 1],
        s=4, alpha=0.45,
        c=group_colors.get(g, "#999999"),
        label=g
    )

for g in plot_groups:
    x, y = cent[g]
    plt.scatter(
        [x], [y],
        s=180, c=group_colors.get(g, "#999999"),
        edgecolor="black", linewidth=1.0, zorder=10
    )

for i in range(len(groups)):
    for j in range(i + 1, len(groups)):
        w = float(conn[i, j])
        if w <= PAGA_EDGE_THRESHOLD:
            continue
        gi, gj = groups[i], groups[j]
        xi, yi = cent[gi]
        xj, yj = cent[gj]
        plt.plot(
            [xi, xj], [yi, yj],
            linewidth=EDGE_LW_BASE + EDGE_LW_SCALE * w,
            alpha=0.8, color="black", zorder=9
        )

plt.xlabel("PC1")
plt.ylabel("PC2")
plt.legend(frameon=False, fontsize=9, markerscale=2)
plt.tight_layout()
plt.show()

# Figure 6I (Violin plot):
import os
import scanpy as sc
import matplotlib.pyplot as plt
import pandas as pd

out_dir = "/data/chenji/.../trimethobenzamide_violin"

ad_vis_path = os.path.join(out_dir, "ad_vis_trimethobenzamide_stage2.h5ad")

save_pdf = True
pdf_path = os.path.join(out_dir, "violin_plot.pdf")

genes_order = None  # e.g. ["COL1A1","COL3A1","ACTA2","POSTN","SERPINF1"]

if not os.path.exists(ad_vis_path):
    raise FileNotFoundError(
        f"Cannot find {ad_vis_path}\n"
        f"Please export ad_vis to this path first (see the export snippet below)."
    )

ad_vis = sc.read_h5ad(ad_vis_path)

if "condition" not in ad_vis.obs.columns:
    raise KeyError("ad_vis.obs must contain column 'condition' with ['unperturbed','perturbed'].")

# enforce categorical order (important for consistent plotting)
ad_vis.obs["condition"] = ad_vis.obs["condition"].astype(str)
ad_vis.obs["condition"] = pd.Categorical(
    ad_vis.obs["condition"],
    categories=["unperturbed", "perturbed"],
    ordered=True
)

presentU = list(ad_vis.var_names)

if genes_order is not None:
    genes_order_upper = [g.upper() for g in genes_order]
    var_upper = [g.upper() for g in ad_vis.var_names]
    # keep only those present, preserving requested order
    presentU = [ad_vis.var_names[var_upper.index(gU)] for gU in genes_order_upper if gU in var_upper]
    if len(presentU) == 0:
        raise ValueError("None of genes_order are found in ad_vis.var_names.")

print(f"[OK] Loaded: {ad_vis_path}")
print(f"[OK] n_obs={ad_vis.n_obs} | n_vars={ad_vis.n_vars}")
print(f"[OK] Plot genes: {presentU}")


sc.set_figure_params(figsize=(4, 4), dpi_save=300)

sc.pl.violin(
    ad_vis,
    keys=presentU,
    groupby="condition",
    use_raw=False,
    stripplot=False,
    rotation=0,
    multi_panel=True,
    show=False,
)
plt.tight_layout()
plt.show()

