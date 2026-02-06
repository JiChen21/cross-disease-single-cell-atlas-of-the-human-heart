import re
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgba
from matplotlib.lines import Line2D

# ========= Paths and output settings =========
adata_path = "/data/chenji/.../adata_vis.h5ad"
outdir = Path("/data/chenji/.../coloc_spatial")
outdir.mkdir(parents=True, exist_ok=True)

IMG_KEY = "hires"
POINT_SIZE = 8           
POINT_SIZE_COLOC = 10    
RED_ALPHA = 0.8          
LOW_ALPHA = 0.0          
GRAD_ALPHA = 1.0         

PANELS = ["F8_ITM2B+", "EC", "NC"]  

USE_Q05 = True
ab_key_candidates = ["abundance_q05_short", "abundance_short"] if USE_Q05 else ["abundance_short", "abundance_q05_short"]
fallback_posterior_key = "means_cell_abundance_w_sf"

# Color definitions for panels (used in gradients and legends)
panel_colors = {
    "F8_ITM2B+": "#fccde5",
    "EC": "#bebada",
    "NC": "#b3de69",
}

def make_white_to_color_cmap(hex_color):
    """Create a linear colormap from white to specified color."""
    c = to_rgba(hex_color, alpha=GRAD_ALPHA)
    w = to_rgba("#ffffff", alpha=1.0)
    return LinearSegmentedColormap.from_list("", [w, c])

PANEL_CMAPS = {k: make_white_to_color_cmap(v) for k, v in panel_colors.items()}

# --------- Load background image and coordinates (with scaling) ---------
def get_img_and_coords(adata_s, sample_id, img_key=IMG_KEY):
    """
    Compatible with Visium structure: uns['spatial'][library_id]['images'][img_key]
                   + uns['spatial'][library_id]['scalefactors'][f"tissue_{img_key}_scalef"]
    """
    img = None
    coords = adata_s.obsm["spatial"].astype(float).copy()
    sp = adata_s.uns.get("spatial", {})
    if sample_id in sp and "images" in sp[sample_id] and img_key in sp[sample_id]["images"]:
        img = sp[sample_id]["images"][img_key]
        sf_key = f"tissue_{img_key}_scalef"
        sf = sp[sample_id].get("scalefactors", {}).get(sf_key, None)
        if sf is not None:
            coords = coords * float(sf)
    return img, coords

# --------- Select abundance table ---------
def get_abundance_table(adata_s):
    for k in ab_key_candidates:
        if k in adata_s.obsm_keys():
            return adata_s.obsm[k].copy()
    if fallback_posterior_key in adata_s.obsm_keys():
        df = adata_s.obsm[fallback_posterior_key].copy()
        # Remove common prefixes
        df.columns = [c.replace("meanscell_abundance_w_sf_", "").strip() for c in df.columns]
        return df
    raise KeyError("No abundance_short/q05_short or means_cell_abundance_w_sf found in .obsm.")

# --------- Aggregate EC and NC cell types ---------
def make_EC_NC(ab: pd.DataFrame) -> pd.DataFrame:
    cols_ec = [c for c in ab.columns if c.startswith("EC")]
    if "LEC" in ab.columns:
        cols_ec.append("LEC")
    cols_nc = [c for c in ab.columns if c.startswith("NC")]
    out = pd.DataFrame(index=ab.index)
    out["EC"] = ab[cols_ec].sum(axis=1) if cols_ec else 0.0
    out["NC"] = ab[cols_nc].sum(axis=1) if cols_nc else 0.0
    return out

# --------- Calculate point colors (and return co-localization mask) ---------
def compute_point_colors(df_vals: pd.DataFrame):
    """
    Rules:
      - ≥3 cell types above mean → red (co-localization)
      - Exactly 1 type high → white-to-color gradient for that type (normalized by p99)
      - Otherwise transparent
    Returns:
      colors: (N,4) RGBA array
      mask_many: (N,) bool indicating co-localization points
    """
    n = df_vals.shape[0]
    means = df_vals.mean(axis=0)
    p99 = df_vals.quantile(0.99, axis=0).replace(0, np.nan)

    above = (df_vals.values > means.values)   # (N, 3)
    count = above.sum(axis=1)                 # (N,)

    mask_many = count >= 3   # ≥3 types simultaneously high 
    mask_one = count == 1
    idx_one = above.argmax(axis=1)            

    colors = np.zeros((n, 4), dtype=float)
    colors[:, 3] = LOW_ALPHA

    # Co-localization: red
    colors[mask_many, :] = to_rgba("red", alpha=RED_ALPHA)

    if mask_one.any():
        cols = df_vals.columns.to_list()  # ["F8_ITM2B+", "EC", "NC"]
        for j, ct in enumerate(cols):
            sel = mask_one & (idx_one == j)
            if not np.any(sel):
                continue
            v = df_vals.values[sel, j]
            cap = p99.loc[ct] if not np.isnan(p99.loc[ct]) else (v.max() if v.size else 1.0)
            cap = cap if cap > 0 else (v.max() if v.size else 1.0)
            norm = np.clip(v / cap, 0, 1)
            colors[sel, :] = PANEL_CMAPS[ct](norm)

    return colors, mask_many

# --------- Plot single sample ---------
def draw_one_sample(adata, sample_id: str):
    adata_s = adata[adata.obs["sample"] == sample_id].copy()
    if adata_s.n_obs == 0:
        print(f"[{sample_id}] No spots, skipping.")
        return

    ab = get_abundance_table(adata_s)

    df_vals = pd.DataFrame(index=ab.index)
    df_vals["F8_ITM2B+"] = ab["F8_ITM2B+"] if "F8_ITM2B+" in ab.columns else 0.0
    ec_nc = make_EC_NC(ab)
    df_vals["EC"] = ec_nc["EC"]
    df_vals["NC"] = ec_nc["NC"]

    img, coords = get_img_and_coords(adata_s, sample_id, IMG_KEY)

    pt_rgba, mask_many = compute_point_colors(df_vals[PANELS])

    sizes = np.full(adata_s.n_obs, POINT_SIZE, dtype=float)
    sizes[mask_many] = POINT_SIZE_COLOC

    # Create plot
    fig, ax = plt.subplots(figsize=(10, 8))
    if img is not None:
        ax.imshow(img, origin="upper")
        ax.invert_yaxis()

    ax.scatter(coords[:, 0], coords[:, 1],
               c=pt_rgba, s=sizes, edgecolor="none")

    # Legend
    legend = [
        Line2D([0], [0], marker='o', color='w', label='Co-localization (≥3 types)',
               markerfacecolor='red', alpha=RED_ALPHA, markersize=10)  
    ]
    for ct, hexc in panel_colors.items():
        legend.append(Line2D([0], [0], marker='o', color='w', label=ct,
                             markerfacecolor=hexc, alpha=0.9, markersize=8))
    legend.append(Line2D([0], [0], marker='o', color='w', label='Low abundance',
                         markerfacecolor='lightgray', alpha=0.3, markersize=8))

    ax.legend(handles=legend, loc='center left', bbox_to_anchor=(1, 0.5),
              title="Cell Type Legend", title_fontsize=10,
              facecolor='white', framealpha=1.0)

    ax.set_title(f"Cell Type Co-localization: {sample_id}", fontsize=14)
    ax.set_xlabel("spatial1", fontsize=10)
    ax.set_ylabel("spatial2", fontsize=10)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.tick_params(length=0)

    plt.tight_layout()
    out_pdf = outdir / f"{sample_id}_F8_EC_NC_colocalization.pdf"
    fig.savefig(out_pdf, format='pdf', bbox_inches='tight', dpi=300)
    plt.close(fig)
    print(f"[{sample_id}] Saved to: {out_pdf}")

# ========= Main program: iterate through all samples =========
adata_vis = sc.read_h5ad(adata_path)
all_samples = sorted(adata_vis.obs["sample"].unique().tolist())
print(f"Generating F8/EC/NC co-localization plots for {len(all_samples)} samples...")
for sid in all_samples:
    draw_one_sample(adata_vis, sid)
print("All done.")
