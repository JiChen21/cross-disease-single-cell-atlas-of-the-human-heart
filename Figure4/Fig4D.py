# ===== CPDB analysis: F8_ITM2B+ to EC =====
import scanpy as sc
import pandas as pd
import os
import ktplotspy as kpy
import matplotlib.pyplot as plt

# Load data
adata = sc.read_h5ad("/data/chenji/.../normal_adata_filtered.h5ad")

import pickle
with open('/data/chenji/.../cpdb_results.pkl', 'rb') as f:
    cpdb_results = pickle.load(f)

# ===== F8_EC =====
# Extract EC cell types (including LEC)
receiver_cells = [ct for ct in adata.obs['cell_type_V10'].unique()
                  if ct.startswith("EC") or ct == "LEC"]
receiver = "|".join(receiver_cells)
print("Receiver EC cell types:", receiver)

sender = "F8_ITM2B+"

# Prepare data for outgoing signals from F8_ITM2B+ to ECs
base_cols = [c for c in cpdb_results['means'].columns if '|' not in c]
outgoing_cols = [c for c in cpdb_results['means'].columns
                 if c.startswith(f"{sender}|") and not c.endswith(f"|{sender}")]

means_out = cpdb_results['means'][base_cols + outgoing_cols]
pvals_out = cpdb_results['relevant_interactions'][base_cols + outgoing_cols]
scores_out = cpdb_results['interaction_scores'][base_cols + outgoing_cols]

# Filter out integrin interactions
mask = ~means_out['is_integrin'].astype(bool)
means_out = means_out[mask]
pvals_out = pvals_out[mask]
scores_out = scores_out[mask]

# Get interaction table to identify specific interactions to exclude
tbl = kpy.plot_cpdb(
    adata=adata,
    cell_type1=sender,
    cell_type2=receiver,
    means=means_out,
    pvals=pvals_out,
    interaction_scores=scores_out,
    celltype_key="cell_type_V10",
    degs_analysis=True,
    standard_scale=True,
    scale_alpha_by_interaction_scores=True,
    return_table=True,
)

# Create F8_EC_no_integrin_v2 plot
p = kpy.plot_cpdb(
    adata=adata,
    cell_type1=sender,
    cell_type2=receiver,
    means=means_out,
    pvals=pvals_out,
    interaction_scores=scores_out,
    celltype_key="cell_type_V10",
    max_size=4,
    highlight_size=0.75,
    degs_analysis=True,
    standard_scale=True,
    scale_alpha_by_interaction_scores=True,
    figsize=(9, 7.5),
    title="F8_ITM2B+ → ECs"
)

p.draw()

# Save in multiple formats
output_dir = "/data/chenji/.../plot"
p.save(os.path.join(output_dir, "F8_EC.pdf"),
       format="pdf", dpi=300, limitsize=False)
p.save(os.path.join(output_dir, "F8_EC.png"),
       format="png", dpi=600, limitsize=False)

# ===== F8_NC =====
# Extract NC cell types
receiver_cells = [ct for ct in adata.obs['cell_type_V10'].unique() if ct.startswith("NC")]
receiver = "|".join(receiver_cells)
print("Receiver NC cell types:", receiver)

sender = "F8_ITM2B+"

# Prepare data for outgoing signals from F8_ITM2B+ to NCs
base_cols = [c for c in cpdb_results['means'].columns if '|' not in c]
outgoing_cols = [c for c in cpdb_results['means'].columns
                 if c.startswith(f"{sender}|") and not c.endswith(f"|{sender}")]

means_out = cpdb_results['means'][base_cols + outgoing_cols]
pvals_out = cpdb_results['relevant_interactions'][base_cols + outgoing_cols]
scores_out = cpdb_results['interaction_scores'][base_cols + outgoing_cols]

# Filter out integrin interactions
mask = ~means_out['is_integrin'].astype(bool)
means_out = means_out[mask]
pvals_out = pvals_out[mask]
scores_out = scores_out[mask]

# Create F8_NC_no_integrin plot
p = kpy.plot_cpdb(
    adata=adata,
    cell_type1=sender,
    cell_type2=receiver,
    means=means_out,
    pvals=pvals_out,
    interaction_scores=scores_out,
    celltype_key="cell_type_V10",
    max_size=4,
    highlight_size=0.75,
    degs_analysis=True,
    standard_scale=True,
    scale_alpha_by_interaction_scores=True,
    figsize=(9, 7),
    title="F8_ITM2B+ → NCs",
)

p.draw()

# Save in multiple formats
p.save(os.path.join(output_dir, "F8_NC.pdf"),
       format="pdf", dpi=300, limitsize=False)
p.save(os.path.join(output_dir, "F8_NC.png"),
       format="png", dpi=600, limitsize=False)
