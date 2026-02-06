import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
from scipy.stats import mannwhitneyu
from math import log10, floor

# Load data
combined_adata = sc.read_h5ad("/data/chenji/.../combined_adata.h5ad")

# Set disease status based on condition_v2
combined_adata.obs["disease_status"] = "Diseased"
combined_adata.obs.loc[
    combined_adata.obs["condition_v2"] == "CTRL",
    "disease_status"
] = "CTRL"

# Convert to categorical and set order
combined_adata.obs["disease_status"] = combined_adata.obs["disease_status"].astype("category")
combined_adata.obs["disease_status"] = combined_adata.obs["disease_status"].cat.reorder_categories(
    ["CTRL", "Diseased"], ordered=True
)

# Prepare data for analysis
obs = combined_adata.obs

# Calculate FB proportions at batch level
mask_fb = obs["cell_type_V2"] == "FB"

n_total = obs.groupby("batch").size()
n_fb = obs.loc[mask_fb].groupby("batch").size()

batch_df = pd.DataFrame({"n_total": n_total}).join(
    n_fb.rename("n_FB"), how="left"
).fillna({"n_FB": 0})
batch_df["n_FB"] = batch_df["n_FB"].astype(int)
batch_df["FB_frac"] = batch_df["n_FB"] / batch_df["n_total"]
batch_df["FB_pct"] = batch_df["FB_frac"] * 100

# Assign disease status to each batch
ds_by_batch = obs.groupby("batch")["disease_status"].agg(lambda x: x.mode().iat[0])
batch_df["disease_status"] = ds_by_batch

# Filter and rename columns
batch_df = batch_df[batch_df["disease_status"].isin(["CTRL", "Diseased"])].copy()
batch_df = batch_df.rename(columns={
    "disease_status": "condition",
    "FB_pct": "FB_prop_pct"
})
batch_df["condition"] = pd.Categorical(
    batch_df["condition"],
    categories=["CTRL", "Diseased"],
    ordered=True
)

# Statistical test
ctrl_vals = batch_df.loc[batch_df["condition"] == "CTRL", "FB_prop_pct"].values
dis_vals = batch_df.loc[batch_df["condition"] == "Diseased", "FB_prop_pct"].values
stat, p = mannwhitneyu(ctrl_vals, dis_vals, alternative='two-sided')

# Format p-value for display
def format_p(p_value, max_decimals=2):
    if p_value == 0:
        return r"p < 1×10$^{-300}$"
    exp = int(floor(log10(p_value)))
    base = p_value / (10 ** exp)
    base_str = f"{base:.{max_decimals}g}"
    return rf"p = {base_str} × 10$^{{{exp}}}$"

p_text = format_p(p)

# Plot settings
sns.set(style='whitegrid', font_scale=1.1)
palette = {'CTRL': '#b8e186', 'Diseased': '#d6604d'}
plt.figure(figsize=(3.2, 5), dpi=150)

# Box plot
ax = sns.boxplot(
    data=batch_df,
    x='condition',
    y='FB_prop_pct',
    order=['CTRL', 'Diseased'],
    palette=palette,
    showcaps=True,
    boxprops={'linewidth': 1.2},
    whiskerprops={'linewidth': 1.2},
    medianprops={'linewidth': 1.5, 'color': 'black'},
    showfliers=False,
    width=0.4
)

# Scatter plot (individual batches)
sns.stripplot(
    data=batch_df,
    x='condition',
    y='FB_prop_pct',
    order=['CTRL', 'Diseased'],
    color='black',
    size=2,
    jitter=0.10,
    alpha=0.7
)

# Significance annotation
y_max = batch_df['FB_prop_pct'].max()
y_range = y_max - batch_df['FB_prop_pct'].min()
h = 0.05 * y_range
y_line = y_max + h
x1, x2 = 0, 1

plt.plot(
    [x1, x1, x2, x2],
    [y_line, y_line + h, y_line + h, y_line],
    lw=1.2,
    c='black'
)

plt.text(
    (x1 + x2) / 2,
    y_line + h * 1.1,
    p_text,
    ha='center',
    va='bottom',
    fontsize=10
)

# Axis labels and styling
plt.ylabel('FB proportion per sample (%)', fontsize=10)
plt.xlabel('')
ax.set_xticklabels(['CTRL', 'Diseased'], fontsize=10)
sns.despine(offset=5, trim=True)
plt.title('Sample-level FB proportion', fontsize=12, pad=15)
plt.tight_layout()

plt.show()
