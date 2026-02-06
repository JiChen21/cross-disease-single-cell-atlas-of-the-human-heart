import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import gaussian_kde

INDIR = Path("/data/chenji/.../Result")

FIXED_COLORS = {
    "F8_ITM2B+": "#fccde5",
    "EC": "#bebada",
    "NC": "#b3de69",
}

FIGSIZE = (4.8, 5)
KDE_BW_ADJUST = 0.8  
DOT_SIZE = 35
FONTSIZE_TEXT = 8
FONTSIZE_LABEL = 10
FONTSIZE_TICK = 9
FONTSIZE_TITLE = 11

sns.set_style("white")
plt.rcParams.update({"axes.grid": False})


def _load_json(p: Path) -> dict:
    with open(p, "r") as f:
        return json.load(f)


def _color_for_target(target: str, meta: dict) -> str:
    if target in FIXED_COLORS:
        return FIXED_COLORS[target]
    aliases = meta.get("aliases", {})
    key = aliases.get(target, target)
    cmap = meta.get("color_map", {})
    return cmap.get(key, "#000000")


def _p_label(p) -> str:
    try:
        p = float(p)
    except Exception:
        return "P = NA"
    return "P < 0.001" if p < 1e-3 else f"P = {p:.3f}"


def replot_one_sample(sample_id: str = "HCAHeartST9383353") -> plt.Figure:
    metas = list(INDIR.glob(f"{sample_id}*_meta.json"))
    if len(metas) == 0:
        raise FileNotFoundError(f"No meta.json found for pattern: {sample_id}*_meta.json")
    if len(metas) > 1:
        print("Warning: multiple meta.json files found; using the first one:")
        for m in metas:
            print(" -", m)

    meta_path = metas[0]
    meta = _load_json(meta_path)
    sample = meta.get("sample", "")
    anchor = meta.get("anchor", "")

    base = meta_path.stem.replace("_meta", "")

    csv_path = INDIR / f"{base}_KL_results.csv"
    npz_path = INDIR / f"{base}_nulls.npz"

    if not csv_path.exists():
        raise FileNotFoundError(f"Missing KL results CSV: {csv_path}")
    if not npz_path.exists():
        raise FileNotFoundError(f"Missing nulls NPZ: {npz_path}")

    res = pd.read_csv(csv_path)
    required_cols = {"KL", "target", "p_emp"}
    if not required_cols.issubset(res.columns):
        missing = required_cols - set(res.columns)
        raise ValueError(f"KL_results.csv is missing required columns: {missing}")

    npz = np.load(npz_path)
    null_pool = npz["null_pool"] if "null_pool" in npz else None
    mode = "kde" if (null_pool is not None and null_pool.size >= 5) else "nodensity"

    kl_vals = res["KL"].astype(float).to_numpy()

    if mode == "kde":
        kde_null = gaussian_kde(null_pool)
        grid = np.linspace(null_pool.min(), null_pool.max(), 512)
        dens_grid = kde_null(grid)
        dens_pts = kde_null(kl_vals)
    else:
        grid = np.linspace(kl_vals.min(), kl_vals.max(), 512)
        dens_grid = np.linspace(0, 1, 512)
        order = np.argsort(kl_vals)
        dens_pts = np.zeros_like(kl_vals, dtype=float)
        dens_pts[order] = (np.arange(len(kl_vals)) + 0.5) / len(kl_vals)

    fig, ax = plt.subplots(figsize=FIGSIZE)
    ax.grid(False)
    ax.minorticks_off()
    ax.tick_params(axis="both", which="major", length=4.5, width=0.9, direction="out", pad=3)
    ax.tick_params(bottom=True, left=True, top=False, right=False)
    ax.xaxis.set_ticks_position("bottom")
    ax.yaxis.set_ticks_position("left")
    ax.spines["bottom"].set_visible(True)
    ax.spines["left"].set_visible(True)

    if mode == "kde":
        ax.fill_betweenx(
            grid,
            0,
            dens_grid,
            color="lightgrey",
            alpha=0.8,
            zorder=1,
        )

    xs = dens_pts
    ys = kl_vals

    cols, labs = [], []
    for (_, row), x, y in zip(res.iterrows(), xs, ys):
        c = _color_for_target(str(row["target"]), meta)
        cols.append(c)
        labs.append(f"{row['target']}\n{_p_label(row['p_emp'])}")
        ax.scatter(x, y, s=DOT_SIZE, color=c, zorder=3, edgecolor="none")

    texts = []
    try:
        from adjustText import adjust_text

        for x, y, lab, c in zip(xs, ys, labs, cols):
            texts.append(
                ax.text(
                    x,
                    y,
                    lab,
                    color=c,
                    rotation=0,
                    ha="left",
                    va="center",
                    fontsize=FONTSIZE_TEXT,
                )
            )
        adjust_text(
            texts,
            only_move={"points": "x", "texts": "x"},
            arrowprops=dict(arrowstyle="-", lw=0.4, color="grey"),
            ax=ax,
        )
    except Exception as e:
        x_off = (xs.max() - xs.min() + 1e-6) * 0.06
        for x, y, lab, c in zip(xs, ys, labs, cols):
            ax.text(
                x + x_off,
                y,
                lab,
                color=c,
                rotation=0,
                ha="left",
                va="center",
                fontsize=FONTSIZE_TEXT,
            )
        print("Warning: adjustText is not available; using a simple x-offset for labels. Error:", e)

    ax.set_xlabel(
        "Null density" if mode == "kde" else "Pseudo density (layout only)",
        fontsize=FONTSIZE_LABEL,
    )
    ax.set_ylabel(f"KL divergence vs {anchor}", fontsize=FONTSIZE_LABEL)
    ax.set_title(sample, fontsize=FONTSIZE_TITLE)
    ax.tick_params(labelsize=FONTSIZE_TICK)

    sns.despine(ax=ax)
    plt.tight_layout()
    return fig


if __name__ == "__main__":
    fig = replot_one_sample("HCAHeartST9383353")
    out_pdf = INDIR / "replot" / "HCAHeartST9383353.pdf"
    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_pdf, format="pdf", bbox_inches="tight")
    plt.show()
