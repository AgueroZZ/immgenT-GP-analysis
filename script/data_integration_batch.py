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
BLUE, ORANGE = "#186394", "#df681b"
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
    # Five queries from one projection, with a common ImmGenT batch ranking.
    samples = ["GSM3691934", "GSM3691937", "GSM3691938", "GSM3691935", "GSM4849476"]
    mice = ["I11H2", "I12H2", "I30H1", "I55H18"]
    assert set(profiles.GSM) == set(samples)
    assert profiles.groupby("GP")[["IGT_eta2", "IGT_rank", "cutoff"]].nunique().eq(1).all().all()
    fig, axes = plt.subplots(len(samples), 2, figsize=(9, 13.8))
    fig.subplots_adjust(left=.29, right=.985, bottom=.065, top=.848, hspace=.43, wspace=.06)
    fig.text(.045, .969, "GSE129030    /    M2    /    POOLED CELLS", color=BLUE, weight="bold")
    fig.text(.045, .936, "Matched spleen T cells", weight="bold", fontsize=19)
    metrics = [("active", "Active-cell fraction", 1.), ("mean", "Mean loading", .5)]
    for i, gsm in enumerate(samples):
        data = profiles[profiles.GSM == gsm].set_index("GP")
        assert data.index.is_unique and set(data.index) == {f"GP{k}" for k in range(1, 201)}
        assert (data.IGT_rank == data.IGT_eta2.rank(ascending=False)).all()
        top = data.IGT_rank <= 12
        counts = data[["n_" + m for m in mice]]
        assert top.sum() == 12 and (counts.sum(axis=1) == data.n_atlas).all()
        assert data[["population", "n_query", "n_atlas"]].nunique().eq(1).all()
        info = data.iloc[0]
        mid = np.mean(axes[i, 0].get_position().intervaly)
        for dy, text, size, color in [
            (.032, info.population, 14, INK), (.010, gsm, 11, BLUE),
            (-.017, f"External   {info.n_query:,}", 10.5, MUTED),
            (-.037, f"ImmGenT   {info.n_atlas:,}", 10.5, MUTED)
        ]:
            fig.text(.045, mid + dy, text, va="center", fontsize=size, color=color,
                     weight="bold" if dy > 0 else "normal")
        for j, (metric, title, limit) in enumerate(metrics):
            ax = axes[i, j]
            x, y = data[metric + "_atlas"], data[metric + "_query"]
            # Each mouse contributes in proportion to its number of matched cells.
            per_mouse = data[[metric + "_" + m for m in mice]]
            assert np.allclose(x, np.average(per_mouse, axis=1, weights=counts))
            assert x.between(0, limit).all() and y.between(0, limit).all()
            ticks = np.linspace(0, limit, 5 if j == 0 else 6)
            ax.set(xticks=ticks, yticks=ticks, aspect="equal",
                   xlim=(-.035*limit, 1.045*limit), ylim=(-.035*limit, 1.045*limit))
            ax.tick_params(length=2, pad=3, labelsize=8.5)
            ax.grid(color="#e9eff4")
            ax.plot([0, limit], [0, limit], ls="--", color="#8293a1", lw=1)
            ax.scatter(x[~top], y[~top], s=19, color=BLUE, alpha=.8, edgecolors="white",
                       linewidth=.35, zorder=3, label="Other 188 GPs")
            ax.scatter(x[top], y[top], s=11, color=ORANGE, edgecolors="white",
                       linewidth=.28, zorder=4, label="12 most batch-associated GPs")
            ax.text(.44, 1.045, f"r₁₈₈ = {x[~top].corr(y[~top]):.3f}", color=BLUE,
                    ha="right", fontsize=9.8, weight="bold", transform=ax.transAxes)
            ax.text(.56, 1.045, f"r₂₀₀ = {x.corr(y):.3f}", color=INK,
                    ha="left", fontsize=9.8, weight="bold", transform=ax.transAxes)
            if i == 0:
                ax.text(.5, 1.20, title, ha="center", transform=ax.transAxes,
                        weight="bold", fontsize=12)
            if j == 0:
                ax.set_ylabel("External", fontsize=10)
            if i == len(samples) - 1:
                ax.set_xlabel("ImmGenT  ·  pooled cells", fontsize=10)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="center left", bbox_to_anchor=(.024, .914),
               ncol=2, handletextpad=.15, columnspacing=1.2, markerscale=1.5, fontsize=10.5)
    fig.text(.045, .015, "Pearson r₁₈₈ uses the blue points. Pearson r₂₀₀ uses all points. "
             "The dashed line marks y = x.", fontsize=9.5, color=MUTED)
    return fig


# --- doc:render ---
if __name__ == "__main__":
    batches = pd.read_csv(ASSETS / "projection-batches.csv")
    profiles = pd.read_csv(ASSETS / "matched-spleen.csv")
    assert batches.label.is_unique and not batches.isna().any().any()
    assert batches.cohort.value_counts().to_dict() == {"Held-out": 8, "External": 44}
    save(correction(batches), ASSETS / "batch-correction.pdf")
    save(composition(batches), ASSETS / "reference-loadings.pdf")
    save(matched(profiles), ASSETS / "matched-spleen.pdf")
