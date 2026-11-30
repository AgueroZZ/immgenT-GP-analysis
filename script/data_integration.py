"""Regenerate the data integration page figures from internal projection results.

From the repository root, run python3 script/data_integration.py for the three
scatter plots and Rscript script/data_integration.R for figures R2A–E. Pass
--refresh-data to Python to update the plot inputs from completed experiments.
"""
import argparse
from pathlib import Path
from shutil import copyfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors, ticker
import numpy as np
import pandas as pd

ASSETS = Path("analysis/assets/DataIntegration")
EXP = Path("experiments")
EXT = EXP / "external_query"
INPUTS = EXP / "data_integration/site_inputs"
TEST, INK = "#17756f", "#243844"


def refresh_data():
    INPUTS.mkdir(parents=True, exist_ok=True)
    experiment = EXP / "data_integration"
    tables = experiment / "tables"
    gzip = {"method": "gzip", "mtime": 0}
    keep = [
        "gene",
        "training_fit_variance",
        "projection_variance",
        "test_variance",
        "training_data_variance",
        "detection_fraction",
    ]
    genes = pd.read_csv(tables / "R2A_gene_values.csv", usecols=keep, dtype=str)
    genes.to_csv(INPUTS / "variance.csv.gz", index=False, compression=gzip)
    for name in ("projection_run", "lineage_gp_selection"):
        copyfile(experiment / "data" / (name + ".csv"), INPUTS / (name + ".csv"))
    # Keep the selected sample in display order for the structure plot.
    order = pd.read_csv(tables / "R2C_cell_order.csv", usecols=["cell", "plot_position"])
    raw = pd.read_csv(experiment / "data/lineage_gp_loadings.csv", dtype=str)
    sample = order.merge(raw, on="cell", validate="one_to_one").sort_values("plot_position")
    gps = pd.read_csv(INPUTS / "lineage_gp_selection.csv").gp.tolist()
    sample[["level1", *gps]].to_csv(
        INPUTS / "structure-sample.csv.gz", index=False, compression=gzip
    )
    moments = pd.read_csv(
        EXT / "compare/residual_sd/residual_decomposition.csv",
        dtype=str,
        usecols=["dataset", "gene", "data_var", "detect", "centred_resid_var"],
    )
    moments.to_csv(INPUTS / "reconstruction.csv.gz", index=False, compression=gzip)
    hold = pd.read_csv(
        EXP / "auc_transfer/tables/max_auc_comparison.csv", float_precision="round_trip"
    )
    hold = hold.query(
        'set == "matched" and dimension in ["lineage","cluster"] and training_max_auc >= .8'
    )
    hold[
        [
            "dimension",
            "gp",
            "training_category",
            "training_max_auc",
            "test_auc_same_category",
            "test_nonzero_fraction",
            "n_shared_categories",
        ]
    ].to_csv(INPUTS / "heldout-auc.csv", index=False)
    pooled = pd.read_csv(EXT / "compare/pooled_17/rank1_ebmf/nnls_plus_ebmf_auc.csv")
    pooled = pooled.query('min_external_cells == 20 and gene_set == "up"')
    pooled[
        ["gp", "cluster", "training_auc", "external_auc", "within_study_auc", "all_zero"]
    ].to_csv(INPUTS / "external-auc.csv", index=False)


def finish(fig, name):
    fig.savefig(ASSETS / (name + ".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def heading(ax, letter, name):
    ax.set_title((letter + "   " if letter else "") + name, loc="left", fontweight="bold", pad=13)


# --- doc:variance ---
def figure_variance():
    g = pd.read_csv(INPUTS / "variance.csv.gz")
    assert len(g) == 19805 and g.gene.is_unique
    fig, a = plt.subplots(figsize=(5.5, 4.9))
    fig.subplots_adjust(left=0.17, right=0.97, bottom=0.14, top=0.96)
    cols = ["training_fit_variance", "projection_variance"]
    logv = np.log10(g[cols])
    assert np.isfinite(logv).all().all()
    lo, hi = np.floor(logv.min().min()), np.ceil(logv.max().max())
    cmap = colors.LinearSegmentedColormap.from_list("density", ["#bedbd6", "#418e85", "#093e42"])
    a.hexbin(
        logv.iloc[:, 0],
        logv.iloc[:, 1],
        gridsize=49,
        bins="log",
        mincnt=1,
        cmap=cmap,
        extent=(lo, hi, lo, hi),
        linewidths=0,
    )
    a.plot([lo, hi], [lo, hi], ls="--", color="#49555d", lw=0.9)
    ticks = np.arange(-6, hi + 0.01, 2)
    for axis in [a.xaxis, a.yaxis]:
        axis.set_major_locator(ticker.FixedLocator(ticks))
        axis.set_major_formatter(ticker.FuncFormatter(lambda x, pos: r"$10^{%d}$" % x))
    a.set(
        xlim=(lo, hi),
        ylim=(lo, hi),
        xlabel="Training residual variance",
        ylabel="Held-out residual variance",
        aspect="equal",
    )
    finish(fig, "gene-variance")


# --- doc:auc-panel ---
def auc_panel(ax, x, y, zero, letter, title, ylabel):
    assert (
        np.isfinite(x).all()
        and np.isfinite(y).all()
        and x.between(0.8, 1).all()
        and y.between(0.35, 1).all()
    )
    ax.axhline(0.5, color="#b0b7bb", ls=":", lw=1)
    ax.plot([0.79, 1.005], [0.79, 1.005], color="#70818a", ls="--", lw=1)
    ax.scatter(
        x[~zero], y[~zero], s=31, c=TEST, alpha=0.78, linewidths=0.35, edgecolors="white", zorder=3
    )
    if zero.any():
        assert (y[zero] == 0.5).all()
        ax.scatter(x[zero], y[zero], marker="x", s=38, c=INK, lw=1.3, zorder=4)
    ax.set(xlim=(0.79, 1.008), ylim=(0.35, 1.025), xlabel="Training AUC", ylabel=ylabel)
    ax.set_xticks([0.8, 0.85, 0.9, 0.95, 1.0])
    ax.set_yticks([0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    heading(ax, letter, title)
    ax.text(
        1,
        1.055,
        f"{len(y)} GPs  ·  Median {np.median(y):.3f}",
        transform=ax.transAxes,
        fontsize=8.5,
        color=INK,
        ha="right",
        va="bottom",
    )


# --- doc:lineage ---
def figure_lineage_auc():
    h = pd.read_csv(INPUTS / "heldout-auc.csv")
    d = h[h.dimension == "lineage"]
    assert len(d) == 7 and d.gp.is_unique
    fig, ax = plt.subplots(figsize=(5.8, 4.1))
    fig.subplots_adjust(left=0.14, right=0.96, top=0.86, bottom=0.16)
    auc_panel(
        ax,
        d.training_max_auc,
        d.test_auc_same_category,
        d.test_nonzero_fraction == 0,
        "",
        "Lineage",
        "Held-out AUC",
    )
    offsets = {
        "GP22": (9, 8),
        "GP29": (-10, 10),
        "GP30": (-8, 9),
        "GP58": (9, -7),
        "GP68": (-10, -16),
        "GP80": (6, -18),
        "GP127": (-4, -26),
    }
    for row in d.itertuples():
        dx, dy = offsets[row.gp]
        ax.annotate(
            f"{row.gp} · {row.training_category}",
            (row.training_max_auc, row.test_auc_same_category),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=7.4,
            ha="left" if dx > 0 else "right",
            va="center",
            color=INK,
            arrowprops={"arrowstyle": "-", "color": "#85969d", "linewidth": 0.6, "shrinkB": 3},
        )
    finish(fig, "heldout-auc")


# --- doc:external ---
def figure_external_auc():
    e = pd.read_csv(INPUTS / "external-auc.csv")
    assert len(e) == 65 and e.gp.is_unique
    fig, axes = plt.subplots(1, 2, figsize=(10.3, 4.0))
    fig.subplots_adjust(left=0.09, right=0.98, top=0.85, bottom=0.175, wspace=0.30)
    for ax, col, letter, title in zip(
        axes,
        ["external_auc", "within_study_auc"],
        "AB",
        ["Pooled cells", "Within-study cell pairs"],
    ):
        auc_panel(ax, e.training_auc, e[col], e.all_zero, letter, title, "External AUC")
    finish(fig, "external-auc")


# --- doc:main ---
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refresh-data", action="store_true")
    ASSETS.mkdir(exist_ok=True, parents=True)
    if parser.parse_args().refresh_data:
        refresh_data()
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titlesize": 11.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#88969b",
            "axes.labelcolor": INK,
            "text.color": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "pdf.fonttype": 42,
        }
    )
    figure_variance()
    figure_lineage_auc()
    figure_external_auc()
