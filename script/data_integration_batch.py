"""Render the data integration companion figures from two aggregate CSV files."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np
import pandas as pd

ASSETS = Path("analysis/assets/DataIntegration")
INK, MUTED, GRID = "#183348", "#496477", "#dee7eb"
HELD, EXTERNAL = "#74479d", "#087d79"
BLUE, ORANGE = "#24748c", "#c45214"
COHORTS = [("Held-out", "Held-out ImmGenT", HELD, "s"), ("External", "External", EXTERNAL, "o")]
plt.rcParams.update({"pdf.fonttype": 42, "font.size": 11, "axes.labelcolor": INK,
                     "text.color": INK, "axes.titlecolor": INK, "axes.titleweight": "bold",
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#acbac2", "axes.axisbelow": True,
                     "xtick.color": MUTED, "ytick.color": MUTED, "grid.color": GRID,
                     "grid.linewidth": .7, "legend.frameon": False})


def save(fig, path):
    fig.savefig(path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


# --- doc:correction ---
def correction(batches):
    # Each batch has its own fitted gene vector. The input uses unit-norm vectors.
    fig, axes = plt.subplots(1, 2, figsize=(11, 12.4), sharey=True)
    fig.subplots_adjust(left=.224, right=.965, top=.915, bottom=.05, wspace=.14)
    cols = ["batch_mean", "batch_active"]
    if (batches[cols] <= 0).any().any():
        raise ValueError("Log axes require positive batch summaries.")
    for ax, name, lo, hi, ticks, labels in zip(
        axes, ["Mean loading", "Proportion of active cells"], [.0006, .00006], [13, 1.4],
        [[.001, .01, .1, 1, 10], [.0001, .001, .01, .1, 1]],
        [["0.001", "0.01", "0.1", "1", "10"], ["0.01%", "0.1%", "1%", "10%", "100%"]]
    ):
        ax.set_title(name, pad=34, fontsize=14)
        ax.set_xscale("log")
        ax.set_xlim(lo, hi)
        ax.set_xticks(ticks, labels)
        ax.minorticks_off()
        ax.tick_params(axis="x", labeltop=True, top=True, length=0, pad=6)
        ax.tick_params(axis="y", length=0, pad=10, labelsize=10)
        ax.spines[["bottom", "left"]].set_visible(False)
        ax.grid(axis="x")
    axes[0].text(-.54, 1.044, "Query batch", transform=axes[0].transAxes,
                 weight="bold", fontsize=14)
    positions, labels = [], []
    header = 0
    for key, title, color, marker in COHORTS:
        group = batches[batches.cohort == key].sort_values("batch_mean", ascending=False)
        y = header + 1.35 + np.arange(len(group))
        positions.extend(y)
        labels.extend(group.label)
        axes[0].text(-.54, header, f"{title} ({len(group)})", color=color,
                     transform=axes[0].get_yaxis_transform(), va="center", weight="bold")
        for ax, col in zip(axes, cols):
            median = group[col].median()
            value = f"{median:.3g}" if col == "batch_mean" else f"{median*100:.3g}%"
            ax.axhspan(header-.62, header+.62, xmin=-.56 if ax is axes[0] else -.07,
                       xmax=1.07 if ax is axes[0] else 1, clip_on=False,
                       facecolor=color, edgecolor="none", alpha=.085)
            ax.text(.5, header, f"Median  {value}", transform=ax.get_yaxis_transform(),
                    va="center", ha="center", color=color, weight="bold")
            ax.hlines(y, *ax.get_xlim(), color=GRID, lw=.55)
            ax.vlines(median, y[0]-.45, y[-1]+.45, color=color, lw=1.2, ls="--")
            ax.scatter(group[col], y, s=46, color=color, marker=marker, zorder=3,
                       edgecolor="white", linewidth=.65)
        header = y[-1] + 1.6
    axes[0].set_yticks(positions, labels)
    axes[0].set_ylim(positions[-1]+.75, -.7)
    fig.text(.5, .009, "Logarithmic axes    ·    Dashed lines mark cohort medians    ·    TM = Tabula Muris",
             ha="center", color=MUTED, fontsize=10)
    return fig


# --- doc:composition ---
def composition(batches):
    pairs = [("GP26", "activated", "Effector / activated cells"),
             ("GP30", "Tz", "Tz cells"),
             ("GP58", "CD8", "CD8 T cells"),
             ("GP68", "Treg", "Regulatory T cells")]
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 8.7))
    fig.subplots_adjust(left=.09, right=.975, bottom=.085, top=.84, hspace=.68, wspace=.3)
    groups = [batches[batches.cohort == key] for key, *_ in COHORTS]
    for ax, letter, (gp, x, label) in zip(axes.flat, "abcd", pairs):
        ax.set_title(f"({letter})  {gp}", loc="left", fontsize=14, pad=27)
        # Correlations use one observation per batch, including groups from the same study.
        for pos, align, group, name, color in [
            (0, "left", batches, "All", INK),
            (.455, "center", groups[0], "Held-out", HELD),
            (1, "right", groups[1], "External", EXTERNAL)
        ]:
            r = group[x].corr(group[gp])
            ax.text(pos, 1.043, f"{name}  r = {r:.3f}", transform=ax.transAxes,
                    color=color, ha=align, fontsize=10.5)
        for (_, name, color, marker), group in zip(COHORTS, groups):
            ax.scatter(group[x], group[gp], s=59, color=color, marker=marker, alpha=.88,
                       linewidth=.75, edgecolor="white", label=f"{name}  (n = {len(group)})",
                       zorder=4 if color == HELD else 3)
        # Pooled ordinary least squares with an intercept, over the observed range.
        slope, intercept = np.polyfit(batches[x], batches[gp], deg=1)
        xs = np.array([batches[x].min(), batches[x].max()])
        ax.plot(xs, intercept + slope * xs, color="#505e68", lw=1.7, zorder=2,
                label=f"Linear fit (all {len(batches)} batches)")
        ax.grid()
        ax.tick_params(labelsize=10.5)
        ax.set_ylabel("Mean loading", labelpad=6)
        ax.set_xlabel(label, labelpad=7)
        ax.set_xticks(np.arange(0, 1.01, .2))
        ax.set_xlim(-.035, .73 if x == "Tz" else 1.035)
        ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]))
    fig.legend(*axes[0, 0].get_legend_handles_labels(), ncol=3, loc="upper center",
               bbox_to_anchor=(.52, .996), handletextpad=.55, columnspacing=1.8, fontsize=11.5)
    return fig


# --- doc:matched ---
def matched(profiles):
    # The reference ranking comes from standard-spleen cells in ImmGenT (Fig. S1c).
    assert profiles.index.is_unique and set(profiles.index) == {f"GP{k}" for k in range(1, 201)}
    assert (profiles.IGT_rank == profiles.IGT_eta2.rank(ascending=False)).all()
    top = profiles.IGT_rank <= 12
    assert top.sum() == 12
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 10.6))
    fig.subplots_adjust(left=.096, right=.978, top=.855, bottom=.078, hspace=.26, wspace=.23)
    # Point labels are for orientation only. All observations enter each panel's r.
    labels = [
        dict(GP49=(0, 10), GP166=(-23, 7), GP4=(17, -12), GP9=(-16, 8),
             GP43=(0, 10), GP32=(0, 9), GP51=(-10, 9), GP41=(11, 8), GP80=(14, 7), GP58=(17, -11)),
        dict(GP4=(0, 10), GP166=(0, 10), GP49=(13, 8), GP43=(-17, 9),
             GP58=(12, -17), GP80=(9, -16), GP41=(1, -15)),
        dict(GP41=(-3, 10), GP58=(8, -15), GP80=(0, 9), GP25=(-12, 10), GP15=(10, -15)),
        dict(GP58=(-6, 10), GP41=(0, 9), GP80=(11, -15), GP2=(-3, 10), GP30=(12, -15))]
    for col, (metric, title, scales) in enumerate([
        ("active", "Proportion of active cells", [(1., .2), (.6, .1)]),
        ("mean", "Mean loading", [(.4, .1), (.22, .05)])
    ]):
        x, y = profiles[metric + "_atlas"], profiles[metric + "_query"]
        mice = profiles.filter(regex=f"^{metric}_I")
        assert mice.shape[1] == 4 and np.allclose(x, mice.mean(axis=1))
        # Use tighter limits for the 188-GP panels. Within each panel, one unit
        # has the same physical length on both axes and y = x is at 45 degrees.
        for row, subset in enumerate([profiles.index, profiles.index[~top]]):
            limit, step = scales[row]
            assert x.loc[subset].between(0, limit).all() and y.loc[subset].between(0, limit).all()
            ax = axes[row, col]
            panel = 2*row + col
            name = "All 200 GPs" if row == 0 else "Remaining 188 GPs"
            ax.set_title(f"({'abcd'[panel]})  {name}", loc="left", fontsize=12, pad=10)
            r = x.loc[subset].corr(y.loc[subset])
            ax.set_title(f"r = {r:.3f}", loc="right", fontsize=12, pad=10)
            ax.set_aspect("equal")
            ticks = np.arange(0, limit + step * .1, step)
            ax.set(xticks=ticks, yticks=ticks, xlim=(-.023*limit, 1.035*limit),
                   ylim=(-.023*limit, 1.035*limit))
            if metric == "active":
                for axis in (ax.xaxis, ax.yaxis):
                    axis.set_major_formatter(PercentFormatter(1, decimals=0))
            ax.tick_params(labelsize=10.5)
            ax.grid()
            ax.plot([0, limit], [0, limit], ls=(0, (5, 3)), color="#566571", lw=1.4,
                    label="y = x", zorder=2)
            for mask, color, shape, size, label in [
                (top, ORANGE, "D", 46, "12 GPs with highest batch association"),
                (~top, BLUE, "o", 40, "Other 188 GPs")
            ]:
                ids = subset[mask.loc[subset]]
                if ids.empty:
                    continue
                ax.scatter(x.loc[ids], y.loc[ids], s=size, color=color, marker=shape, label=label,
                           linewidth=.7, edgecolor="white", zorder=4 if shape == "D" else 3)
            for gp, offset in labels[panel].items():
                assert gp in subset
                ax.annotate(gp, (x[gp], y[gp]), xytext=offset, textcoords="offset points",
                            ha="center", fontsize=10.5, color="#a7440f" if top[gp] else INK,
                            zorder=5, bbox=dict(facecolor="white", edgecolor="none", pad=.25, alpha=.9))
            if col == 0:
                ax.set_ylabel("GSM3691934 (M2)", labelpad=7, fontsize=12)
            if row == 1:
                ax.set_xlabel("ImmGenT (four-mouse mean)", labelpad=9, fontsize=12)
        axes[0, col].text(.5, 1.175, title, transform=axes[0, col].transAxes, fontsize=15,
                          weight="bold", ha="center")
    handles, titles = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles[1:] + handles[:1], titles[1:] + titles[:1], loc="upper center", ncol=3,
               bbox_to_anchor=(.535, .998), handletextpad=.5, columnspacing=2, fontsize=11)
    return fig


# --- doc:render ---
if __name__ == "__main__":
    batches = pd.read_csv(ASSETS / "projection-batches.csv")
    profiles = pd.read_csv(ASSETS / "matched-spleen.csv", index_col="GP")
    assert batches.label.is_unique and not batches.isna().any().any()
    assert batches.cohort.value_counts().to_dict() == {"Held-out": 8, "External": 44}
    save(correction(batches), ASSETS / "batch-correction.pdf")
    save(composition(batches), ASSETS / "reference-loadings.pdf")
    save(matched(profiles), ASSETS / "matched-spleen.pdf")
