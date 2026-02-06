import pandas as pd
import scanpy as sc
import numpy as np
import matplotlib.pyplot as plt

# Load and filter data
FB_adata = sc.read_h5ad("/data/chenji/.../FB_adata_Final.h5ad")

# Define cell type colors
fb_palette = {
    "F1_Basal":  "#8dd3c7",
    "F2_PSL":    "#ffffb3",
    "F3_Int":   "#bebada",
    "F4_Act":    "#fb8072",
    "F5_ECM":    "#80b1d3",
    "F6_SLIT3+": "#fdb462",
    "F7_Inflam": "#b3de69",
    "F8_ITM2B+":    "#fccde5",
    "F9_Mech":   "#e08214",
    "F10_CML":   "#ccebc5",
    "F11_ECL":   "#bc80bd",
}

# Convert to categorical
for col in ['condition_v2', 'cell_type_V3']:
    if col in FB_adata.obs:
        FB_adata.obs[col] = FB_adata.obs[col].astype('category')
        FB_adata.obs[col] = FB_adata.obs[col].cat.remove_unused_categories()

# Calculate composition
df = FB_adata.obs[['condition_v2', 'cell_type_V3']].copy()
df = df.dropna(subset=['condition_v2', 'cell_type_V3'])

counts = df.groupby(['condition_v2', 'cell_type_V3']).size().reset_index(name='count')
composition = counts.pivot(index='condition_v2', columns='cell_type_V3', values='count').fillna(0)
composition_prop = composition.div(composition.sum(axis=1), axis=0).fillna(0)

# Set ordering
condition_order = ['CTRL', 'HCM', 'ACM', 'AS', 'MI', 'ICM', 'DCM', 'HF', 'COVID19']
condition_order = [c for c in condition_order if c in composition_prop.index]
composition_prop = composition_prop.reindex(condition_order)

cell_type_order = [
    "F1_Basal", "F2_PSL", "F3_Int", "F4_Act", "F5_ECM",
    "F6_SLIT3+", "F7_Inflam", "F8_ITM2B+", "F9_Mech", "F10_CML", "F11_ECL"
]
cell_type_order = [ct for ct in cell_type_order if ct in composition_prop.columns]
composition_prop = composition_prop[cell_type_order]

# Calculate total percentages
total_counts = counts.groupby('cell_type_V3')['count'].sum()
total_counts = total_counts.reindex(cell_type_order).fillna(0)
total_percentage = (total_counts / total_counts.sum() * 100).round(2)

# Prepare colors
ordered_colors = [fb_palette.get(ct, "#BBBBBB") for ct in cell_type_order]

# Create plot
fig, ax = plt.subplots(figsize=(15, 8))
composition_prop.plot(
    kind='bar',
    stacked=True,
    ax=ax,
    width=0.9,
    color=ordered_colors
)

ax.set_ylabel('Proportion of cells')
ax.tick_params(axis='x', labelsize=14)
ax.set_xlabel('')
ax.set_title('Fibroblast Composition by Condition')

# Update legend with percentages
handles, labels = ax.get_legend_handles_labels()
label_to_pct = total_percentage.to_dict()
new_labels = [f"{lab} ({label_to_pct.get(lab, 0.0)}%)" for lab in labels]
leg = ax.legend(
    handles,
    new_labels,
    bbox_to_anchor=(1.02, 1),
    loc='upper left',
    title='Cell Type',
    frameon=False
)

plt.tight_layout()
plt.show()
