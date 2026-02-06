from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt

ADATA_PATH = "/data/chenji/.../adata_vis.h5ad"
OUTDIR = Path("/data/chenji/.../spatial_density")
OUTDIR.mkdir(parents=True, exist_ok=True)

USE_Q05 = True
AB_KEY_CANDIDATES = (
    ["abundance_q05_short", "abundance_short"]
    if USE_Q05
    else ["abundance_short", "abundance_q05_short"]
)
FALLBACK_POSTERIOR_KEY = "means_cell_abundance_w_sf"

PANELS = ["F8_ITM2B+", "EC", "NC"]


def has_image(adata: sc.AnnData, library_id: str, img_key: str = "hires") -> bool:
    spatial = adata.uns.get("spatial", {})
    return (
        library_id in spatial
        and "images" in spatial[library_id]
        and img_key in spatial[library_id]["images"]
    )


def get_abundance_table(adata_sample: sc.AnnData) -> tuple[pd.DataFrame, str]:
    for k in AB_KEY_CANDIDATES:
        if k in adata_sample.obsm_keys():
            return adata_sample.obsm[k].copy(), k

    if FALLBACK_POSTERIOR_KEY in adata_sample.obsm_keys():
        df = adata_sample.obsm[FALLBACK_POSTERIOR_KEY].copy()
        df.columns = [c.replace("meanscell_abundance_w_sf_", "").strip() for c in df.columns]
        return df, FALLBACK_POSTERIOR_KEY

    raise KeyError(
        f"None of {AB_KEY_CANDIDATES} found, and fallback '{FALLBACK_POSTERIOR_KEY}' is missing."
    )


def make_ec_nc_columns(ab: pd.DataFrame) -> pd.DataFrame:
    cols_ec = [c for c in ab.columns if c.startswith("EC")]
    if "LEC" in ab.columns:
        cols_ec.append("LEC")

    cols_nc = [c for c in ab.columns if c.startswith("NC")]

    out = pd.DataFrame(index=ab.index)
    out["EC"] = ab[cols_ec].sum(axis=1) if cols_ec else 0.0
    out["NC"] = ab[cols_nc].sum(axis=1) if cols_nc else 0.0
    return out


def plot_one_sample(
    adata_vis: sc.AnnData,
    sample_id: str,
    img_key: str = "hires",
    size: float = 1.5,
    alpha: float = 0.8,
    cmap: str = "magma",
    ncols: int = 3,
    vmin=0,
    vmax="p99.2",
    title_fontsize: int = 10,
    label_fontsize: int = 8,
    tick_fontsize: int = 6,
    dpi: int = 300,
) -> None:
    adata_s = adata_vis[adata_vis.obs["sample"] == sample_id].copy()
    if adata_s.n_obs == 0:
        print(f"[{sample_id}] No spots found; skipped.")
        return

    ab, used_key = get_abundance_table(adata_s)

    adata_s.obs["F8_ITM2B+"] = ab["F8_ITM2B+"].to_numpy() if "F8_ITM2B+" in ab.columns else 0.0

    ec_nc = make_ec_nc_columns(ab)
    adata_s.obs["EC"] = ec_nc["EC"].to_numpy()
    adata_s.obs["NC"] = ec_nc["NC"].to_numpy()

    titles = [f"{ct} density" for ct in PANELS]
    _img_key = img_key if has_image(adata_s, sample_id, img_key=img_key) else None

    fig = sc.pl.spatial(
        adata_s,
        color=PANELS,
        img_key=_img_key,
        library_id=sample_id,
        size=size,
        alpha=alpha,
        cmap=cmap,
        ncols=ncols,
        vmin=vmin,
        vmax=vmax,
        title=titles,
        return_fig=True,
        show=False,
    )

    for ax in fig.axes:
        ax.title.set_fontsize(title_fontsize)
        ax.set_xlabel(ax.get_xlabel(), fontsize=label_fontsize)
        ax.set_ylabel(ax.get_ylabel(), fontsize=label_fontsize)
        ax.tick_params(axis="both", labelsize=tick_fontsize)

    plt.tight_layout()
    out_pdf = OUTDIR / f"{sample_id}_F8_EC_NC_spatial_density.pdf"
    fig.savefig(out_pdf, format="pdf", bbox_inches="tight", dpi=dpi)
    plt.close(fig)
    print(f"[{sample_id}] Saved: {out_pdf} (abundance source: {used_key})")


def main() -> None:
    adata_vis = sc.read_h5ad(ADATA_PATH)

    all_samples = sorted(adata_vis.obs["sample"].unique().tolist())
    print(f"Generating spatial density plots for {len(all_samples)} samples (F8_ITM2B+ / EC / NC).")

    for sid in all_samples:
        plot_one_sample(
            adata_vis,
            sample_id=sid,
            img_key="hires",
            size=1.5,
            alpha=0.8,
            cmap="magma",
            ncols=3,
            vmin=0,
            vmax="p99.2",
            title_fontsize=10,
            label_fontsize=8,
            tick_fontsize=6,
            dpi=300,
        )

    print("Done.")


if __name__ == "__main__":
    main()
