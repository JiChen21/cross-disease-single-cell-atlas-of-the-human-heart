import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

combined_adata = sc.read_h5ad("/data/chenji/.../combined_adata.h5ad")
combined_adata

combined_adata.obs['cell_type_V2'].unique().tolist()

# Figure 1B: UMAP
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

plt.figure(figsize=(4, 4))

sc.pl.umap(combined_adata, color='cell_type_V2', legend_loc='on data', size=0.8, alpha=0,frameon=False,
           palette=[cell_type_color_map[ct] for ct in combined_adata.obs['cell_type_V2'].cat.categories], 
           legend_fontsize=7)
plt.show()


# Figure 1C: Marker dot plot
marker_genes_dict = {
    'CM': ['TNNT2', 'MYH7', 'MYBPC3'],
    'FB': ['DCN', 'COL6A3', 'PDGFRA'],
    'EC': [ 'VWF', 'PECAM1', 'EMCN'],
    'Mural': ['PDGFRB','RGS5', 'ACTA2'],
    'Myeloid': ['CD163', 'MRC1', 'C1QA'],
    'Lymphoid': ['CCL5', 'NKG7', 'CD3E'],
    'Neural': ['NRXN1', 'NRXN3', 'CADM2'],
    'Mast': ['KIT', 'TPSB2', 'RGS13'],
    'Adip': ['PPARG', 'GPAM', 'FABP4'],
    'Meso': ['WT1', 'CALB2', 'BNC1']
}

sc.pl.dotplot(
    combined_adata,
    var_names=marker_genes_dict,
    groupby='cell_type_V2',  
    #dendrogram=True,
    standard_scale='var',
    use_raw=False, 
    swap_axes=True,
    cmap = 'Blues',
    size_title='Cells (%)', 
    colorbar_title='Mean expr'
)

plt.show()


# Figure 1D: cell type composition bar plot
celltype_colors = {
    'FB': '#8dd3c7',
    'Myeloid': '#bf812d',
    'EC': '#bebada',
    'Meso': '#ffffcc',
    'Mural': '#fb8072',
    'Lymphoid': '#80b1d3',
    'CM': '#fdb462',
    'Neural': '#b3de69',
    'Adip': '#fccde5',
    'Mast': '#d9d9d9'
}

condition_colors = {
    'CTRL': '#b8e186',
    'HCM': '#fdb462',
    'ACM': '#fccde5',
    'AS': '#fee090',
    'AMI': '#d6604d',
    'ICM': '#1d91c0',
    'DCM': '#fb8072',
    'HF': '#c51b7d',
    'COVID19': '#17becf'
}

# Calculate cell type proportions
celltype_prop = pd.crosstab(
    combined_adata_filtered.obs['condition_v2'],
    combined_adata_filtered.obs['cell_type_V2'],
    normalize='index'
) * 100

# Define orders with your specified sequence
condition_order = ['CTRL', 'HCM', 'ACM', 'AS',  'AMI', 'ICM', 'DCM', 'HF', 'COVID19']
celltype_order = ['CM', 'FB', 'EC', 'Mural', 'Myeloid',  'Lymphoid', 'Neural', 'Adip', 'Meso',  'Mast']

# Filter and reorder
celltype_prop = celltype_prop.loc[condition_order, celltype_order]

# Create stacked bar plot with custom colors
plt.figure(figsize=(15, 6))
ax = celltype_prop.plot(
    kind='bar', 
    grid=False,
    stacked=True, 
    color=[celltype_colors[ct] for ct in celltype_order],
    edgecolor='black',
    width=0.8  # Adjust bar width for better appearance
)

plt.title('Cell Type Composition Across Diseases', fontsize=14, pad=20)
plt.ylabel('Proportion (%)', fontsize=10)
plt.xlabel('Disease Condition', fontsize=10)


plt.legend(
    title='Cell Type',
    bbox_to_anchor=(1.05, 1),
    loc='upper left',
    frameon=False
)


for i, (label, color) in enumerate(condition_colors.items()):
    ax.get_xticklabels()[i].set_color(color)
    ax.get_xticklabels()[i].set_fontweight('bold')
    ax.get_xticklabels()[i].set_fontsize(8) 

plt.xticks(rotation=0, ha='center')
plt.tight_layout()
plt.show()
