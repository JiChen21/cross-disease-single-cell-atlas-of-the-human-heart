import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import anndata as ad

FB_adata = sc.read_h5ad("/data/chenji/.../FB_adata_Final.h5ad")
FB_adata

markers_dict_simplified = {
    'Quiescent': ["TCF21", "DCN", "PDGFRA"],
    'Activated': ['POSTN', 'FAP', 'FN1', 'NOX4'],
    'Inflamm': ["IL6", "OSMR", "IL6ST", "CCL2"],
    'F1': ['ACSM3', 'SCN7A', 'ACSM1'],
    'F3': ['MGP', 'GSN', 'CFD'],
    'F4': ['PLXDC2', 'FGF14', 'NOX4'],
    'F5': ['PCOLCE2', 'FBN1', 'PLCB1'],
    'F6': ['SLIT3'],
    'F7': ['KAZN', 'NAMPT', 'ELL2', 'VMP1'],
    'F8': ['ITM2B', 'MGP', 'SERPINF1'],
    'F9': ['RYR2', 'TTN', 'SORBS2'],
    'F10': ['MYL2', 'TPM1', 'MYH7'],
    'F11': ['CD36', 'FLT1', 'VWF'],
}

sc.pl.dotplot(FB_adata, 
              var_names=markers_dict_simplified, 
              groupby='cell_type_clean', 
              standard_scale='var', 
              color_map= 'YlGn',
              use_raw=False)

plt.show()
