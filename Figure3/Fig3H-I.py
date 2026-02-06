# Figure 3H:

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import scanpy as sc
import os

normal_vis = sc.read_h5ad("/data/chenji/.../spatial_map/adata_vis.h5ad")
MI_vis = sc.read_h5ad("/data/chenji/.../spatial_map_combined_ref/adata_vis.h5ad")

# ========= 0. Unified color scale for F8_ITM2B+ absolute abundance (normal + MI) =========
all_F8_abs = pd.concat([
    normal_vis.obs['F8_ITM2B+'],
    MI_vis.obs['F8_ITM2B+']
])

# Set vmin to 0 and vmax to 99th percentile to truncate extreme high values
vmin = 0.0
vmax = all_F8_abs.quantile(0.99)
print("vmin, vmax for F8_ITM2B+ (absolute):", vmin, vmax)

# Create output directory
out_dir = "/data/chenji/.../F8_normal_MI"
os.makedirs(out_dir, exist_ok=True)

# ========= 1. General function: Layout spatial plots by sample to PDF (absolute abundance) =========
def plot_spatial_F8_abs_to_pdf(
    adata,
    pdf_path,
    condition_label="CTRL",
    ncols=4,
    nrows=3,
    vmin=0.0,
    vmax=1.0,
    cmap="YlOrRd"
):
    """
    Generate spatial plots of F8_ITM2B+ absolute abundance organized by sample in a PDF.
    Each page contains nrows × ncols samples, automatically paginated.
    Title font size reduced (fontsize=8).
    """
    samples = adata.obs['sample'].unique().tolist()
    print(f"{condition_label}: {len(samples)} samples -> {pdf_path}")
    
    per_page = nrows * ncols
    
    with PdfPages(pdf_path) as pdf:
        for i in range(0, len(samples), per_page):
            batch = samples[i:i + per_page]
            
            fig, axes = plt.subplots(
                nrows=nrows,
                ncols=ncols,
                figsize=(ncols * 3, nrows * 3),
                dpi=300
            )
            
            axes = np.array(axes).reshape(-1)
            
            # Turn off all axes initially to avoid empty panels
            for ax in axes:
                ax.axis('off')
            
            for ax, sid in zip(axes, batch):
                ad_sub = adata[adata.obs['sample'] == sid].copy()
                
                # Plot spatial data without title in sc.pl.spatial, use ax.set_title for font control
                sc.pl.spatial(
                    ad_sub,
                    color='F8_ITM2B+',    # Absolute abundance
                    cmap=cmap,
                    vmin=vmin,
                    vmax=vmax,
                    alpha=0.7,
                    size=1.3,
                    ax=ax,
                    show=False,
                    library_id=sid     # Required parameter
                )
                ax.set_title(f"{condition_label} – {sid}", fontsize=8)
            
            plt.tight_layout()
            pdf.savefig(fig, bbox_inches="tight")
            plt.close(fig)
    
    print(f"Saved: {pdf_path}")

# ========= 2. Generate PDFs for normal and MI (absolute abundance) =========
ctrl_pdf_abs = os.path.join(out_dir, "F8_abs_spatial_CTRL.pdf")
mi_pdf_abs   = os.path.join(out_dir, "F8_abs_spatial_MI.pdf")

plot_spatial_F8_abs_to_pdf(
    normal_vis,
    pdf_path=ctrl_pdf_abs,
    condition_label="CTRL",
    ncols=4,
    nrows=3,
    vmin=vmin,
    vmax=vmax
)

plot_spatial_F8_abs_to_pdf(
    MI_vis,
    pdf_path=mi_pdf_abs,
    condition_label="MI",
    ncols=4,
    nrows=3,
    vmin=vmin,
    vmax=vmax
)

# Figure 3I:

import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu
from math import log10, floor

# ===== 1. Load normal and MI spatial datasets =====
normal_vis = sc.read_h5ad("/data/chenji/.../spatial_map/adata_vis.h5ad")
print(normal_vis)
print("Normal samples:", normal_vis.obs['sample'].unique().tolist())

MI_vis = sc.read_h5ad("/data/chenji/.../spatial_map_combined_ref/adata_vis.h5ad")
print(MI_vis)
print("MI samples:", MI_vis.obs['sample'].unique().tolist())

# Remove spots with sample names containing "control" from MI dataset
MI_vis = MI_vis[~MI_vis.obs['sample'].str.contains('control')].copy()
print("Filtered MI samples:", MI_vis.obs['sample'].unique().tolist())

# ===== 2. Calculate F8_ITM2B+ proportion relative to all fibroblasts =====
# List of fibroblast cell type columns
fb_cols = [
    'F1_Basal', 'F2_PSL', 'F3_Int', 'F4_Act', 'F5_ECM', 
    'F6_SLIT3+', 'F7_Inflam', 'F8_ITM2B+', 'F9_Mech', 
    'F10_CML', 'F11_ECL'
]

def add_F8_prop_in_FB(adata):
    """Calculate F8_ITM2B+ proportion relative to all fibroblasts for each spot."""
    # Filter for columns that exist in the dataset
    fb_cols_present = [c for c in fb_cols if c in adata.obs.columns]
    assert 'F8_ITM2B+' in fb_cols_present, "F8_ITM2B+ column not found in obs"
    
    # Calculate sum of all fibroblasts and F8_ITM2B+ proportion
    fb_mat = adata.obs[fb_cols_present].to_numpy()
    fb_sum = fb_mat.sum(axis=1)
    f8 = adata.obs['F8_ITM2B+'].to_numpy()
    
    # Avoid division by zero: set to NaN when total FB is 0
    f8_prop = np.where(fb_sum > 0, f8 / fb_sum, np.nan)
    adata.obs['F8_prop_in_FB'] = f8_prop

# Apply to both datasets
add_F8_prop_in_FB(normal_vis)
add_F8_prop_in_FB(MI_vis)

print("Normal - F8_prop_in_FB statistics:")
print(normal_vis.obs['F8_prop_in_FB'].describe())
print("\nMI - F8_prop_in_FB statistics:")
print(MI_vis.obs['F8_prop_in_FB'].describe())

# ===== 3. Aggregate statistics at sample level (median per sample) =====
def extract_F8_sample_stats(adata, condition_name, sample_key='sample'):
    """Extract sample-level statistics for F8_ITM2B+ proportion."""
    df = adata.obs.copy()
    
    # Remove spots with NaN F8_prop_in_FB
    df = df[~df['F8_prop_in_FB'].isna()].copy()
    df['condition'] = condition_name
    
    # Group by condition and sample
    group_cols = ['condition', sample_key]
    
    sample_stats = (
        df.groupby(group_cols)['F8_prop_in_FB']
          .agg(
              F8_prop_median='median',
              F8_prop_mean='mean',
              n_spots='size'
          )
          .reset_index()
    )
    return sample_stats

# Extract statistics for both conditions
normal_stats = extract_F8_sample_stats(normal_vis, 'normal', sample_key='sample')
MI_stats = extract_F8_sample_stats(MI_vis, 'MI', sample_key='sample')

# Combine results
F8_stats_all = pd.concat([normal_stats, MI_stats], ignore_index=True)

# Fix condition order: normal -> MI
F8_stats_all['condition'] = pd.Categorical(
    F8_stats_all['condition'],
    categories=['normal', 'MI'],
    ordered=True
)

print("\nCombined sample statistics:")
print(F8_stats_all.head())

# ===== 4. Boxplot with individual sample points =====
plt.figure(figsize=(4, 5))

sns.boxplot(
    data=F8_stats_all,
    x='condition',
    y='F8_prop_median',
    showfliers=False,
    linewidth=1
)

sns.stripplot(
    data=F8_stats_all,
    x='condition',
    y='F8_prop_median',
    color='black',
    size=4,
    jitter=0.15
)

plt.ylabel('F8_ITM2B+ / all FB (sample-level median)')
plt.xlabel('')
plt.tight_layout()
plt.show()

# ===== 5. Enhanced visualization with statistical test =====
# Set condition order for categorical plotting
F8_stats_all['condition'] = pd.Categorical(
    F8_stats_all['condition'],
    categories=['normal', 'MI'],
    ordered=True
)

# Perform Mann-Whitney U test
normal_vals = F8_stats_all.loc[F8_stats_all['condition'] == 'normal', 'F8_prop_median']
mi_vals = F8_stats_all.loc[F8_stats_all['condition'] == 'MI', 'F8_prop_median']

stat, p = mannwhitneyu(normal_vals, mi_vals, alternative='two-sided')
print(f"\nMann-Whitney U test: U = {stat:.3f}, p = {p:.3e}")

def format_p_scientific(p_value, max_decimals=2):
    """Format p-value in scientific notation for publication-style figures."""
    if p_value == 0:
        return r"p < 1×10$^{-300}$"
    
    exp = int(floor(log10(p_value)))
    base = p_value / (10 ** exp)
    base_str = f"{base:.{max_decimals}g}"
    
    return rf"p = {base_str} × 10$^{{{exp}}}$"

p_text = format_p_scientific(p, max_decimals=2)

# Create enhanced boxplot with significance annotation
sns.set(style='whitegrid')

palette = {
    'normal': '#b8e186',
    'MI': '#d6604d'
}

plt.figure(figsize=(3.2, 5), dpi=150)

ax = sns.boxplot(
    data=F8_stats_all,
    x='condition',
    y='F8_prop_median',
    order=['normal', 'MI'],
    palette=palette,
    showcaps=True,
    boxprops={'linewidth': 1.2},
    whiskerprops={'linewidth': 1.2},
    medianprops={'linewidth': 1.5, 'color': 'black'},
    showfliers=False,
    width=0.4
)

sns.stripplot(
    data=F8_stats_all,
    x='condition',
    y='F8_prop_median',
    order=['normal', 'MI'],
    color='black',
    size=3.5,
    jitter=0.10,
    alpha=0.7
)

# Add significance annotation
y_max = F8_stats_all['F8_prop_median'].max()
y_min = F8_stats_all['F8_prop_median'].min()
y_range = y_max - y_min

h = 0.05 * y_range  # Line height
y_line = y_max + h  # Position of horizontal line
x1, x2 = 0, 1       # X positions for normal and MI

# Draw significance bracket
plt.plot(
    [x1, x1, x2, x2],
    [y_line, y_line + h, y_line + h, y_line],
    lw=1.2,
    c='black'
)

# Add p-value text
plt.text(
    (x1 + x2) / 2,
    y_line + h * 1.1,
    p_text,
    ha='center',
    va='bottom',
    fontsize=10
)

# Axis labels and styling
plt.ylabel('F8_ITM2B+ / all FB (sample-level median)', fontsize=10)
plt.xlabel('')
ax.set_xticklabels(['Normal', 'MI'], fontsize=10)

sns.despine(offset=5, trim=True)
plt.tight_layout()
plt.show()
