import scanpy as sc
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
import anndata as ad

combined_adata = sc.read_h5ad("/data/chenji/.../combined_adata.h5ad")

# Define colours:
cell_type_color_map = {
    'FB': '#8dd3c7',
    'Myeloid': '#bf812d',
    'EC': '#bebada',
    'Meso': '#ffff33',
    'Mural': '#fb8072',
    'Lymphoid': '#80b1d3',
    'CM': '#fdb462',
    'Neural': '#b3de69',
    'Adip': '#fccde5',
    'Mast': '#d9d9d9'
}

# Summarize the cell count of each cell type in the 'cell_type_V2' column
cell_type_counts = combined_adata.obs['cell_type_V2'].value_counts()

# Generate a list of colors in the same order as the cell type counts
colors = [cell_type_color_map[ct] for ct in cell_type_counts.index]

# Calculate percentages for each cell type
total_cells = cell_type_counts.sum()
percentages = 100 * cell_type_counts / total_cells

# Create legend labels with cell types and their percentages
legend_labels = [f"{ct} ({pct:.1f}%)" for ct, pct in zip(cell_type_counts.index, percentages)]

# Define autopct function to display percentages above a threshold
def autopct_func(pct):
    return ('%1.1f%%' % pct) if pct >= 1 else ''

# Create a pie chart with percentages outside the pie and no labels
fig, ax = plt.subplots(figsize=(8, 8))
wedges, texts, autotexts = ax.pie(
    cell_type_counts, colors=colors, autopct=autopct_func, 
    startangle=90, counterclock=False, 
    wedgeprops=dict(width=0.3, edgecolor='w'),
    pctdistance=0.85, labeldistance=1.05
)

# Add a legend with cell types and their percentages
ax.legend(
    wedges, legend_labels, title="Cell Types", 
    loc="center left", bbox_to_anchor=(1, 0, 0.5, 1)
)

# Adjust percentage label properties
for autotext in autotexts:
    autotext.set_fontsize(10)
    autotext.set_color('black')

plt.title("Cell Type Distribution with Matching UMAP Colors", pad=20)
plt.axis('equal')  # Equal aspect ratio ensures that pie is drawn as a circle.

plt.show()
