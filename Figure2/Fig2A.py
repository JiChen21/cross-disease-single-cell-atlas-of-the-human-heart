import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import anndata as ad

FB_adata = sc.read_h5ad("/data/chenji/.../FBs_final.h5ad")
FB_adata

v2_types = FB_adata.obs['cell_type_V2'].unique().tolist()
v3_types = FB_adata.obs['cell_type_V3'].unique().tolist()

v2_colors = FB_adata.uns['cell_type_V2_colors']

v3_colors = [v2_colors[v2_types.index(v2)] for v2 in v2_types]

FB_adata.uns['cell_type_V3_colors'] = v3_colors

print(dict(zip(v3_types, FB_adata.uns['cell_type_V3_colors'])))

sc.pl.umap(
    FB_adata,
    color='cell_type_V3',
    #palette=cm_colors,
    legend_loc='on data',
    legend_fontsize=7,
    legend_fontoutline=1,
    size=5,
    alpha=0.8,
    frameon=False,
    title='UMAP of Fibroblast Subtypes'
    
)
