# Figure 5A:
import scanpy as sc
import matplotlib.pyplot as plt

combined = sc.read_h5ad("/data/chenji/.../MI_HCA_spatial_niche.h5ad")

niche_palette = {
  0: "#a6cee3",
  1: "#fb9a99",
  2: "#F18F01",
  3: "#cab2d6",
  4: "#C73E1D",
  5: "#A6761D",
  6: "#8DB38B",
  7: "#548687"
}

combined.obs['niche'] = combined.obs['niche'].astype(str).astype('category')

combined.uns['niche_colors'] = {str(k): v for k, v in niche_palette.items()}

sc.pl.umap(
    combined,
    color='niche',
    palette=combined.uns['niche_colors'],
    legend_loc='on data',
    legend_fontsize=7,
    legend_fontoutline=1,
    size=5,
    alpha=0.8,
    frameon=False,
    title='UMAP of ST data (niche)'
)
plt.show()

import matplotlib.pyplot as plt
ax = sc.pl.umap(
    combined,
    color='niche',
    palette=combined.uns['niche_colors'],
    legend_loc='right',
    legend_fontsize=7,
    legend_fontoutline=1,
    size=5,
    alpha=0.8,
    frameon=False,
    title='UMAP of ST data (niche)',
    show=False
)
legend = ax.get_legend()
legend.set_title("Niche", prop={'size':7})  
for text in legend.get_texts():
    text.set_fontsize(5)  
plt.show()

# Figure 5B:
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Configuration for visualization
celltype = 'F8_ITM2B+'
value_col = celltype + '_abund'  

# Prepare data with niche annotations
plot_df = combined.obs[['niche', value_col]].dropna().copy()

# Define niche order from categorical data
if 'niche' in combined.obs and str(combined.obs['niche'].dtype) == 'category':
    niche_order = combined.obs['niche'].cat.categories.tolist()
else:
    niche_order = sorted(plot_df['niche'].unique().tolist())

plot_df['niche'] = pd.Categorical(
    plot_df['niche'],
    categories=niche_order,
    ordered=True
)

# Clip extreme values for better visualization
q_low = plot_df[value_col].quantile(0.01)
q_high = plot_df[value_col].quantile(0.99)
plot_df['value_clip'] = plot_df[value_col].clip(lower=q_low, upper=q_high)

# Get color palette matching UMAP visualization
palette_3 = combined.uns['niche_colors']
niche_palette = {n: c for n, c in zip(niche_order, palette_3)}

# Create boxplot 
sns.set(style='whitegrid')
plt.figure(figsize=(6, 5), dpi=150)

ax = sns.boxplot(
    data=plot_df,
    x='niche',
    y='value_clip',
    order=niche_order,
    palette=niche_palette,
    showcaps=True,
    boxprops={'linewidth': 1.2},
    whiskerprops={'linewidth': 1.2},
    medianprops={'linewidth': 1.4, 'color': 'black'},
    showfliers=False,
    width=0.6
)

sns.stripplot(
    data=plot_df,
    x='niche',
    y='value_clip',
    order=niche_order,
    color='black',
    size=0.3,
    jitter=0.15,
    alpha=0.2
)

# Configure plot labels and appearance
ax.set_xlabel('Niche', fontsize=10)
ax.set_ylabel('Standardized F8_ITM2B+ abundance', fontsize=10)
ax.set_title('F8_ITM2B+ standardized abundance across spatial niches', fontsize=11)

ax.tick_params(axis='x', rotation=0)
sns.despine(offset=5, trim=True)
plt.tight_layout()
plt.show()


# Figure 5C:
import pandas as pd
import matplotlib.pyplot as plt

# Set global font size
plt.rcParams['font.size'] = 10

# Get color palette from the data
palette_3 = combined.uns['niche_colors']

# Prepare region_group × niche data
df = combined.obs[['region_group', 'niche']].copy()

# Define region order for consistent plotting
region_order = ['CTRL', 'RZ_BZ', 'IZ', 'FZ', 'Other']
df['region_group'] = pd.Categorical(
    df['region_group'],
    categories=region_order,
    ordered=True
)

# Create contingency table
ct = pd.crosstab(df['region_group'], df['niche'])

# Convert to percentages
ct_pct = ct.div(ct.sum(axis=1), axis=0) * 100

# Reorder columns by niche category order
niche_order = combined.obs['niche'].cat.categories.tolist()
ct_pct = ct_pct.reindex(columns=niche_order)
colors = palette_3[:len(niche_order)]

# Create stacked bar plot
fig, ax = plt.subplots(figsize=(8, 5))

ct_pct.plot(
    kind='bar',
    stacked=True,
    ax=ax,
    color=colors,
    width=0.8
)

# Configure plot labels
ax.set_ylabel("Percentage of niches (%)", fontsize=10)
ax.set_xlabel("Region group", fontsize=10)
ax.set_title("Niche composition within each region_group", fontsize=10)

# Configure tick parameters
ax.tick_params(axis='x', labelsize=10)
ax.tick_params(axis='y', labelsize=10)

# Configure legend
ax.legend(
    title="Niche",
    title_fontsize=11,
    fontsize=9,
    bbox_to_anchor=(1.02, 1),
    loc='upper left'
)

plt.xticks(rotation=0)
ax.grid(False)
plt.tight_layout()
plt.show()


# Figure 5D:
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import scanpy as sc

# Verify region_cluster_z categories exist
print("Region cluster categories:", combined.obs['region_cluster_z'].cat.categories)

# Get unique samples
samples = combined.obs['sample'].unique().tolist()
print(f"Total samples: {len(samples)}")
print(f"Samples: {samples}")

# Prepare output directory
outdir = "/data/chenji/cell2location/MI_HCA_niche"
os.makedirs(outdir, exist_ok=True)
pdf_path = os.path.join(outdir, "combined_region_cluster_z_by_sample.pdf")

# Identify HCA and MI samples
HCA_samples = set(HCA_adata.obs['sample'].unique().tolist())
MI_samples = set(MI_adata.obs['sample'].unique().tolist())

print(f"HCA samples: {len(HCA_samples)}")
print(f"MI samples: {len(MI_samples)}")

# Layout: 2 rows × 3 columns per page
n_rows, n_cols = 2, 3
plots_per_page = n_rows * n_cols

# Create multi-page PDF
with PdfPages(pdf_path) as pdf:
    for i in range(0, len(samples), plots_per_page):
        batch = samples[i:i + plots_per_page]
        
        fig, axes = plt.subplots(
            n_rows, n_cols,
            figsize=(n_cols * 4.0, n_rows * 4.0)
        )
        axes = np.array(axes).reshape(n_rows, n_cols)
        
        for ax, sample in zip(axes.flatten(), batch):
            print(f"Plotting sample: {sample}")
            
            # Subset data for current sample
            ad_s = combined[combined.obs['sample'] == sample].copy()
            
            # Add spatial image data based on dataset
            if sample in HCA_samples:
                ad_s.uns['spatial'] = {sample: HCA_adata.uns['spatial'][sample]}
                dataset_label = "HCA"
            elif sample in MI_samples:
                ad_s.uns['spatial'] = {sample: MI_adata.uns['spatial'][sample]}
                dataset_label = "MI"
            else:
                ad_s.uns['spatial'] = {}
                dataset_label = "Unknown"
            
            # Ensure categorical type
            ad_s.obs['region_cluster_z'] = ad_s.obs['region_cluster_z'].astype('category')
            
            # Create spatial plot
            sc.pl.spatial(
                ad_s,
                color='region_cluster_z',
                img_key='hires',
                size=1.3,
                alpha=0.7,
                title=f"{dataset_label} | {sample}",
                legend_loc=None,
                ax=ax,
                show=False
            )
        
        # Hide unused subplots
        n_used = len(batch)
        if n_used < plots_per_page:
            for ax in axes.flatten()[n_used:]:
                ax.axis("off")
        
        plt.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

print(f"PDF saved to: {pdf_path}")


# Figure 5E:
import mudata as mu
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# Read MISTy results
h5mu_path = "/data/chenji/.../F8_F3_MISTy_intraECNC.h5mu"
misty = mu.read_h5mu(h5mu_path)

print("MISTy object structure:", misty)
print("Available .uns keys:", list(misty.uns.keys()))

# Extract interaction data
interactions = misty.uns["interactions"].copy()
target_metrics = misty.uns["target_metrics"].copy()

print("\nInteractions preview:")
print(interactions.head())
print("\nTarget metrics preview:")
print(target_metrics.head())

# Target fibroblast subtypes
target_cts = ["F8_ITM2B+", "F3_PSHI"]

# Filter intra-view interactions for target cell types
sub_all = interactions[
    (interactions["view"] == "intra") &
    (interactions["target"].isin(target_cts))
].copy()

# Identify EC/NC/LEC predictors
predictors_all = sub_all["predictor"].unique().tolist()
endo_cts = [ct for ct in predictors_all if ct.startswith("EC")]
neuro_cts = [ct for ct in predictors_all if ct.startswith("NC")]

# Include LEC if present
if "LEC" in predictors_all:
    endo_cts.append("LEC")

print("\nEndothelial subtypes (EC* + LEC):", endo_cts)
print("Neuronal subtypes (NC*):", neuro_cts)

# Filter for relevant intra-view interactions
sub_intra = interactions[
    (interactions["view"] == "intra") &
    (interactions["target"].isin(target_cts)) &
    (interactions["predictor"].isin(endo_cts + neuro_cts))
].copy()

print("\nFiltered intra-view interactions:")
print(sub_intra.head())

if sub_intra.empty:
    raise ValueError("No intra-view EC*/NC*/LEC → F8/F3 interactions found.")

# Create heatmap matrix
heat_df = sub_intra.pivot_table(
    index="predictor",
    columns="target",
    values="importances",
    aggfunc="mean"
)

# Sort by F8_ITM2B+ importance
if "F8_ITM2B+" in heat_df.columns:
    heat_df = heat_df.sort_values("F8_ITM2B+", ascending=False)

print("\nHeatmap matrix:")
print(heat_df)


# heatmap for F8_ITM2B+
if "F8_ITM2B+" in heat_df.columns:
    heat_f8 = heat_df[["F8_ITM2B+"]]
    
    plt.figure(figsize=(3, 0.4 * heat_f8.shape[0] + 1.5))
    sns.heatmap(
        heat_f8,
        cmap="RdBu_r",
        center=0,
        annot=False,
        cbar_kws={"label": "Importance (t statistic)"}
    )
    plt.title("Linear MISTy intra-view\nPredictor importance for F8_ITM2B+ fibroblasts")
    plt.ylabel("Predictor cell types (ECs & NCs)")
    plt.xlabel("Target cell type (F8_ITM2B+)")
    plt.tight_layout()
    plt.show()
