"""Render the data integration companion figures from per-batch and per-GP summaries."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np
import pandas as pd

ASSETS = Path("analysis/assets/DataIntegration")
INK, MUTED, GRID = "#183348", "#496477", "#dee7eb"
HELD, EXTERNAL = "#74479d", "#087d79"
BLUE = "#186394"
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


batches = pd.read_csv(ASSETS / "projection-batches.csv")
assert batches.label.is_unique and not batches.isna().any().any()
assert batches.cohort.value_counts().to_dict() == {"Held-out": 8, "External": 44}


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


if __name__ == "__main__":
    save(correction(batches), ASSETS / "batch-correction.pdf")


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


if __name__ == "__main__":
    save(composition(batches), ASSETS / "reference-loadings.pdf")


# --- doc:callouts ---
# Label centers in axes coordinates. Point locations always come from the CSV.
LABELS = {
    ("GSM3691934", "active"): {
        "GP41": (0.58372, 0.50001), "GP1": (0.92289, 0.97300), "GP4": (0.43126, 0.75876),
        "GP32": (0.47543, 0.66562), "GP51": (0.50519, 0.56929), "GP58": (0.47381, 0.41056),
        "GP74": (0.34439, 0.11004), "GP80": (0.36699, 0.20125), "GP171": (0.94657, 0.87777),
        "GP43": (0.75073, 0.81426), "GP49": (0.85970, 0.14547), "GP166": (0.22723, 0.91755),
    },
    ("GSM3691934", "mean"): {
        "GP1": (0.71641, 0.59393),
    },
    ("GSM3691935", "active"): {
        "GP32": (0.82549, 0.88515), "GP80": (0.89093, 0.79043), "GP58": (0.73323, 0.85177),
        "GP1": (0.92289, 0.97444), "GP9": (0.28586, 0.05270), "GP25": (0.28222, 0.20584),
        "GP43": (0.71998, 0.79152), "GP127": (0.32280, 0.14064), "GP171": (0.91528, 0.71791),
        "GP22": (0.48512, 0.38694), "GP29": (0.55005, 0.33516), "GP41": (0.67180, 0.57936),
        "GP51": (0.56629, 0.48356), "GP4": (0.35526, 0.59110), "GP30": (0.45266, 0.13122),
        "GP35": (0.11989, 0.73342), "GP49": (0.78542, 0.12325), "GP166": (0.25787, 0.95163),
    },
    ("GSM3691935", "mean"): {
        "GP1": (0.76600, 0.62554), "GP32": (0.46673, 0.53364), "GP80": (0.60635, 0.44093),
        "GP166": (0.17744, 0.61374),
    },
    ("GSM3691937", "active"): {
        "GP32": (0.43109, 0.61020), "GP51": (0.51871, 0.59693), "GP1": (0.92289, 0.97414),
        "GP4": (0.44257, 0.72314), "GP41": (0.60790, 0.51303), "GP74": (0.37598, 0.10594),
        "GP80": (0.32163, 0.18446), "GP171": (0.94775, 0.87007), "GP43": (0.79517, 0.87488),
        "GP49": (0.87070, 0.14035), "GP166": (0.22647, 0.93154),
    },
    ("GSM3691937", "mean"): {
        "GP1": (0.71824, 0.58983), "GP49": (0.51419, 0.25965), "GP166": (0.17369, 0.55625),
    },
    ("GSM3691938", "active"): {
        "GP1": (0.92289, 0.97392), "GP51": (0.46204, 0.40236), "GP58": (0.89265, 0.92077),
        "GP171": (0.94609, 0.87229), "GP4": (0.42585, 0.58200), "GP41": (0.54555, 0.42728),
        "GP32": (0.52236, 0.74687), "GP43": (0.71621, 0.89610), "GP49": (0.84834, 0.14505),
        "GP74": (0.31028, 0.08008), "GP80": (0.40638, 0.19581), "GP166": (0.23034, 0.93367),
    },
    ("GSM3691938", "mean"): {
        "GP1": (0.70497, 0.55764), "GP58": (0.86776, 0.70593), "GP166": (0.17572, 0.56161),
    },
    ("GSM4849476", "active"): {
        "GP25": (0.28222, 0.20977), "GP32": (0.79994, 0.87427), "GP4": (0.35526, 0.19270),
        "GP127": (0.32280, 0.10472), "GP1": (0.92359, 0.97654), "GP9": (0.27410, 0.03153),
        "GP80": (0.83812, 0.94348), "GP171": (0.92674, 0.91323), "GP15": (0.24975, 0.34579),
        "GP30": (0.45266, 0.18477), "GP43": (0.73339, 0.82185), "GP58": (0.83583, 0.81933),
        "GP101": (0.25787, 0.26697), "GP22": (0.48512, 0.38361), "GP23": (0.09554, 0.34091),
        "GP29": (0.55005, 0.62881), "GP35": (0.11989, 0.96246), "GP41": (0.67180, 0.58781),
        "GP51": (0.56629, 0.36287), "GP63": (0.06308, 0.47876), "GP166": (0.25787, 0.91413),
        "GP11": (0.05496, 0.65382), "GP49": (0.78542, 0.07985),
    },
    ("GSM4849476", "mean"): {
        "GP1": (0.76600, 0.69596), "GP35": (0.13174, 0.61327), "GP80": (0.60635, 0.52987),
    },
    ("GSM4859308", "active"): {
        "GP23": (0.18620, 0.34996), "GP79": (0.27182, 0.34663), "GP152": (0.24106, 0.21530),
        "GP93": (0.06068, 0.37323), "GP95": (0.05486, 0.31255), "GP148": (0.05569, 0.25187),
        "GP90": (0.18121, 0.26600), "GP19": (0.19618, 0.16791), "GP27": (0.40701, 0.34386),
        "GP26": (0.29246, 0.40813), "GP72": (0.38123, 0.46592), "GP80": (0.42028, 0.27528),
        "GP6": (0.49922, 0.43273), "GP170": (0.38313, 0.18784), "GP32": (0.42056, 0.60086),
        "GP41": (0.53939, 0.60337), "GP43": (0.66665, 0.38106), "GP58": (0.29374, 0.45201),
        "GP63": (0.49213, 0.34409), "GP49": (0.67845, 0.29226), "GP166": (0.78293, 0.32315),
        "GP1": (0.95179, 0.90337), "GP4": (0.66244, 0.89233), "GP11": (0.73098, 0.54719),
        "GP35": (0.62732, 0.68405), "GP51": (0.75121, 0.82761), "GP171": (0.94224, 0.77344),
        "GP25": (0.43685, 0.75738),
    },
    ("GSM4859308", "mean"): {
        "GP49": (0.35014, 0.43816), "GP108": (0.05929, 0.60828), "GP1": (0.49056, 0.43278),
        "GP4": (0.41120, 0.49411), "GP51": (0.35986, 0.55149), "GP70": (0.10173, 0.52874),
        "GP113": (0.16603, 0.58577), "GP78": (0.05860, 0.67545), "GP19": (0.04686, 0.45376),
        "GP25": (0.26204, 0.46299), "GP11": (0.46063, 0.37237), "GP186": (0.05860, 0.96800),
    },
    ("GSM4859313", "active"): {
        "GP27": (0.37140, 0.29726), "GP80": (0.47310, 0.29524), "GP26": (0.26380, 0.32632),
        "GP58": (0.34415, 0.25321), "GP170": (0.37168, 0.16256), "GP25": (0.46101, 0.40538),
        "GP135": (0.29611, 0.39240), "GP152": (0.25425, 0.28094), "GP6": (0.54420, 0.35818),
        "GP35": (0.65148, 0.56944), "GP43": (0.66665, 0.72250), "GP72": (0.38123, 0.08265),
        "GP4": (0.70742, 0.64728), "GP41": (0.53939, 0.46527), "GP51": (0.75121, 0.55954),
        "GP1": (0.96324, 0.90490), "GP11": (0.73098, 0.35216), "GP23": (0.17728, 0.34145),
        "GP32": (0.42056, 0.59767), "GP63": (0.48068, 0.12472), "GP166": (0.72227, 0.83819),
        "GP171": (0.94224, 0.82067), "GP49": (0.67845, 0.24093),
    },
    ("GSM4859313", "mean"): {
        "GP1": (0.50231, 0.45089), "GP11": (0.46063, 0.30148),
    },
    ("GSM5024050", "active"): {
        "GP5": (0.12138, 0.36662), "GP15": (0.16649, 0.48734), "GP21": (0.10635, 0.43437),
        "GP118": (0.22396, 0.40028), "GP1": (0.92289, 0.97737), "GP32": (0.87659, 0.92306),
        "GP51": (0.12138, 0.74647), "GP171": (0.94775, 0.87861), "GP181": (0.69147, 0.57143),
        "GP9": (0.29724, 0.03339), "GP23": (0.11942, 0.62506), "GP41": (0.58817, 0.48644),
        "GP49": (0.31359, 0.12621), "GP58": (0.81307, 0.64171), "GP166": (0.26390, 0.75931),
        "GP4": (0.39073, 0.51648), "GP10": (0.78496, 0.72095), "GP25": (0.77711, 0.97751),
        "GP26": (0.51887, 0.39229), "GP43": (0.45807, 0.16507), "GP80": (0.69343, 0.38431),
    },
    ("GSM5024050", "mean"): {
        "GP1": (0.71957, 0.61455), "GP10": (0.54728, 0.32008), "GP25": (0.41134, 0.70771),
        "GP32": (0.82595, 0.76469),
    },
}


# --- doc:matched ---
SNR_CUTOFF = .05
THRESHOLD = f"{SNR_CUTOFF:.0%}"
PASS, LOW = "#286a98", "#c54b11"


def matched_panel(ax, t, metric, colon):
    x = t[metric + "_atlas"].to_numpy()
    y = t[metric + "_query"].to_numpy()
    keep = t.passes_snr.to_numpy()
    low = ~keep
    assert len(t) == 200 and t.GP.is_unique
    # Identical transforms on the two axes keep the equality line diagonal.
    if metric == "active":
        ticks = np.linspace(0, 1, 5)
    elif colon:
        ticks = np.array([0, .05, .1, .25, .5, 1., 2., 4.])
    else:
        ticks = np.arange(7 if t.study.iloc[0] == "GSE164978" else 6) / 10
    assert min(x.min(), y.min()) >= 0 and max(x.max(), y.max()) <= ticks[-1]

    def scale(z):
        if metric == "mean" and colon:
            return np.arcsinh(z / .065) / np.arcsinh(ticks[-1] / .065)
        return z / ticks[-1]

    left = -.145 if metric == "active" and colon else -.052
    ax.set_aspect("equal")
    ax.set_xlim(left, 1.058)
    ax.set_ylim(-.052, 1.006 - left)
    labels = [f"{v:g}" if metric == "mean" else f"{v:.2f}" for v in ticks]
    ax.set_xticks(scale(ticks), labels)
    ax.set_yticks(scale(ticks), labels)
    ax.tick_params(length=2.7, pad=3, labelsize=9.15)
    ax.grid(True, color="#e7eff4", lw=.78)
    ax.plot([0, 1], [0, 1], ls=(0, (4, 2.6)), color="#8399ab", lw=1.1, zorder=1)
    ax.set_ylabel("External", labelpad=5, fontsize=10.5)
    ax.set_xlabel("ImmGenT  ·  pooled cells", labelpad=5, fontsize=10.5)
    # Draw flagged GPs last so that their color remains visible near the origin.
    for subset, color in [(keep, PASS), (low, LOW)]:
        ax.scatter(scale(x[subset]), scale(y[subset]), s=27, marker="o", color=color,
                   edgecolors="white", lw=.45, zorder=4 if color == PASS else 5)
    positions = LABELS[t.GSM.iloc[0], metric]
    selected = (x > .25) | (y > .25)
    assert set(t.GP[selected]) == set(positions)
    for i in np.flatnonzero(selected):
        gp = t.GP.iloc[i]
        color = LOW if low[i] else PASS
        ax.annotate(gp, (scale(x[i]), scale(y[i])), xytext=positions[gp], textcoords="axes fraction",
                    fontsize=8.5 if len(positions) <= 21 else 8,
                    ha="center", va="center", color=color, zorder=6,
                    bbox=dict(fc="white", ec="none", pad=.14, alpha=.96),
                    arrowprops=dict(arrowstyle="-", color=color, lw=.52, alpha=.78,
                                    shrinkA=1, shrinkB=2.9))
    # Use the original summaries and the same sample-specific subset for both metrics.
    assert keep.sum() > 2
    return np.corrcoef(x, y)[0, 1], np.corrcoef(x[keep], y[keep])[0, 1]


def matched(name, title):
    data = pd.read_csv(ASSETS / f"matched-{name}.csv")
    assert np.all(np.isfinite(data.snr) & (data.snr > 0))
    np.testing.assert_allclose(data.snr, data.training_sd / data.query_se, rtol=1e-11)
    assert data.passes_snr.equals(data.snr > SNR_CUTOFF)
    study, = data.study.unique()
    batch = batches.loc[batches.study == study].squeeze()
    samples = data.GSM.unique()
    colon = name == "colon"
    width, row, side, top = 11.65, 5.78, 4.51, 1.27
    height = top + len(samples) * row + .53
    fig = plt.figure(figsize=(width, height), dpi=110)

    def text(x, y, string, size=10, color=INK, bold=False, **kw):
        fig.text(x / width, 1 - y / height, string, fontsize=size, color=color,
                 weight="bold" if bold else "normal", va="center", **kw)

    def rule(y):
        fig.add_artist(Line2D([.03, .97], [1 - y / height] * 2, color=GRID, lw=.8,
                              transform=fig.transFigure))

    text(.36, .22, title, 15.5, INK, True)
    text(width - .36, .22, f"{study}    /    M2    /    {batch.n_cells:,} cells", 11.3,
         BLUE, True, ha="right")
    symbols = [Line2D([], [], marker="o", ms=np.sqrt(27), color=c, ls="none", label=l)
               for c, l in [(PASS, f"SNR > {THRESHOLD}"), (LOW, f"SNR ≤ {THRESHOLD}")]]
    symbols.append(Line2D([], [], ls=(0, (4, 3)), lw=1.1, color="#8399ab", label="y = x"))
    fig.legend(handles=symbols, ncol=3, loc="center left", bbox_to_anchor=(.024, 1 - .645 / height),
               borderaxespad=0, columnspacing=1.45, handlelength=1.6, handletextpad=.4, fontsize=10.6)
    text(width - .36, .645, "SNR = training loading SD / query SE", 10.4, MUTED, ha="right")
    rule(.965)
    centers = [3.18, 8.74]
    for cx, label in zip(centers, ["Active-cell fraction", "Mean loading"]):
        text(cx, top, label, 13.2, INK, True, ha="center")
    for i, gsm in enumerate(samples):
        t = data[data.GSM == gsm]
        info = t.iloc[0]
        y = top + .37 + i * row
        if i:
            rule(y - .25)
        text(.37, y, gsm, 11.2, BLUE, True)
        text(1.95, y, info.population, 10.7, INK, True)
        text(4.20, y, f"External  {info.n_query:,}     ·     ImmGenT  {info.n_atlas:,}", 10.4, MUTED)
        text(width - .36, y, f"{int(t.passes_snr.sum())} / 200 GPs with SNR > {THRESHOLD}", 10.4,
             PASS, True, ha="right")
        for cx, metric in zip(centers, ["active", "mean"]):
            ax = fig.add_axes([(cx - side / 2) / width, 1 - (y + .46 + side) / height,
                               side / width, side / height])
            r_all, r_pass = matched_panel(ax, t, metric, colon)
            text(cx - .23, y + .295, f"All GPs   r = {r_all:.3f}", 10.5, MUTED, ha="right")
            text(cx + .07, y + .295, f"SNR > {THRESHOLD}   r = {r_pass:.3f}", 10.8, PASS, True)
    note = f"Pearson r uses all 200 GPs or only the blue GPs with SNR > {THRESHOLD} in each sample."
    text(.36, height - .41, note, 10, MUTED)
    note = "Labels mark values above 0.25 on either axis."
    if colon:
        note += " Mean axes use asinh scaling. Correlations use raw values."
    text(.36, height - .19, note, 10, MUTED)
    save(fig, ASSETS / f"matched-{name}.pdf")


# --- doc:plot-spleen ---
if __name__ == "__main__":
    matched("spleen", "Baseline spleen T cells")

# --- doc:plot-colon ---
if __name__ == "__main__":
    matched("colon", "Colon lamina propria  ·  CD4 and regulatory T cells")

# --- doc:plot-armstrong ---
if __name__ == "__main__":
    matched("armstrong", "Splenic CD8 T cells  ·  LCMV Armstrong, day 7")
