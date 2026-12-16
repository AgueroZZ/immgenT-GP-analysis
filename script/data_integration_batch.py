"""Render the data integration companion figures from per-batch and per-GP summaries."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.legend_handler import HandlerLine2D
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
# Label centers in half-points from each panel's lower left. Data determine which GPs to label.
LABELS = {
    ("GSM3691934", "TCRαβ+ T cells", "active"): {
        "GP1": (602, 630), "GP4": (280, 496), "GP32": (309, 427), "GP41": (379, 330),
        "GP43": (489, 532), "GP49": (558, 93), "GP51": (329, 376), "GP58": (308, 271),
        "GP74": (224, 68), "GP80": (238, 132), "GP166": (148, 595), "GP171": (615, 572),
    },
    ("GSM3691934", "TCRαβ+ T cells", "mean"): {
        "GP1": (465, 389), "GP4": (118, 211), "GP32": (185, 221), "GP41": (248, 139),
        "GP43": (248, 245), "GP49": (354, 156), "GP51": (196, 149), "GP58": (315, 216),
        "GP80": (183, 88), "GP166": (113, 338), "GP171": (320, 182),
    },
    ("GSM3691937", "CD4 + Treg", "active"): {
        "GP1": (602, 631), "GP4": (287, 473), "GP32": (280, 400), "GP41": (395, 338),
        "GP43": (516, 568), "GP49": (565, 89), "GP51": (338, 387), "GP74": (244, 65),
        "GP80": (209, 120), "GP166": (147, 602), "GP171": (616, 570),
    },
    ("GSM3691937", "CD4 + Treg", "mean"): {
        "GP1": (466, 386), "GP4": (154, 240), "GP32": (118, 180), "GP41": (256, 146),
        "GP43": (261, 273), "GP49": (334, 172), "GP51": (204, 157), "GP166": (113, 365),
        "GP171": (306, 202),
    },
    ("GSM3691937", "Treg only", "active"): {
        "GP1": (600, 633), "GP4": (214, 414), "GP12": (279, 143), "GP15": (140, 128),
        "GP25": (286, 216), "GP32": (284, 481), "GP41": (386, 341), "GP43": (531, 441),
        "GP49": (577, 68), "GP51": (403, 479), "GP58": (160, 32), "GP68": (547, 538),
        "GP74": (280, 32), "GP80": (421, 163), "GP166": (180, 585), "GP171": (580, 591),
        "GP174": (171, 159),
    },
    ("GSM3691937", "Treg only", "mean"): {
        "GP1": (498, 407), "GP4": (100, 189), "GP25": (134, 137), "GP32": (138, 245),
        "GP41": (228, 142), "GP43": (246, 247), "GP49": (349, 110), "GP51": (194, 246),
        "GP68": (331, 171), "GP80": (236, 81), "GP166": (140, 387), "GP171": (294, 215),
    },
    ("GSM3691937", "CD4 only", "active"): {
        "GP1": (602, 631), "GP4": (288, 475), "GP32": (279, 397), "GP41": (396, 338),
        "GP43": (517, 573), "GP49": (566, 90), "GP51": (341, 387), "GP74": (244, 65),
        "GP80": (205, 118), "GP166": (147, 602), "GP171": (616, 570),
    },
    ("GSM3691937", "CD4 only", "mean"): {
        "GP1": (466, 385), "GP4": (155, 242), "GP32": (116, 180), "GP41": (257, 146),
        "GP43": (261, 273), "GP49": (338, 174), "GP51": (205, 156), "GP166": (113, 364),
        "GP171": (306, 202),
    },
    ("GSM3691938", "CD8 T cells", "active"): {
        "GP1": (602, 632), "GP4": (277, 383), "GP32": (339, 488), "GP41": (354, 282),
        "GP43": (465, 581), "GP49": (551, 93), "GP51": (299, 255), "GP58": (581, 601),
        "GP74": (202, 48), "GP80": (264, 128), "GP166": (150, 604), "GP171": (614, 568),
    },
    ("GSM3691938", "CD8 T cells", "mean"): {
        "GP1": (458, 366), "GP4": (113, 167), "GP32": (166, 227), "GP41": (231, 120),
        "GP43": (249, 257), "GP49": (343, 142), "GP51": (179, 127), "GP58": (564, 462),
        "GP80": (192, 85), "GP166": (114, 368), "GP171": (304, 187),
    },
    ("GSM3691935", "DN 1", "active"): {
        "GP1": (602, 631), "GP4": (231, 394), "GP9": (184, 33), "GP22": (315, 261),
        "GP25": (183, 149), "GP29": (357, 207), "GP30": (294, 86), "GP32": (539, 580),
        "GP35": (78, 468), "GP41": (436, 387), "GP43": (470, 506), "GP49": (510, 80),
        "GP51": (368, 302), "GP58": (473, 560), "GP80": (564, 508), "GP127": (246, 128),
        "GP166": (167, 616), "GP171": (594, 458),
    },
    ("GSM3691935", "DN 1", "mean"): {
        "GP1": (509, 400), "GP4": (156, 256), "GP17": (47, 115), "GP22": (359, 173),
        "GP23": (48, 192), "GP29": (234, 58), "GP30": (161, 12), "GP32": (359, 325),
        "GP35": (48, 248), "GP41": (344, 101), "GP43": (245, 289), "GP49": (363, 133),
        "GP51": (210, 313), "GP58": (359, 225), "GP80": (443, 269), "GP108": (40, 148),
        "GP166": (163, 373), "GP171": (322, 64),
    },
    ("GSM4849476", "DN 2", "active"): {
        "GP1": (603, 633), "GP4": (231, 132), "GP9": (178, 15), "GP11": (36, 438),
        "GP15": (162, 237), "GP22": (315, 262), "GP23": (62, 234), "GP25": (195, 164),
        "GP29": (357, 422), "GP30": (294, 126), "GP32": (524, 575), "GP35": (70, 623),
        "GP41": (436, 367), "GP43": (455, 531), "GP49": (510, 48), "GP51": (368, 248),
        "GP58": (537, 497), "GP63": (41, 325), "GP80": (548, 628), "GP101": (118, 177),
        "GP127": (224, 62), "GP166": (167, 596), "GP171": (601, 594),
    },
    ("GSM4849476", "DN 2", "mean"): {
        "GP1": (497, 499), "GP11": (102, 210), "GP22": (308, 148), "GP29": (154, 215),
        "GP30": (197, 75), "GP32": (303, 318), "GP35": (86, 402), "GP41": (256, 168),
        "GP43": (252, 288), "GP49": (315, 33), "GP51": (153, 164), "GP58": (332, 238),
        "GP80": (394, 391), "GP166": (149, 337), "GP171": (194, 259),
    },
    ("GSM4859308", "CD4 + Treg", "active"): {
        "GP1": (618, 583), "GP4": (430, 576), "GP6": (324, 269), "GP11": (475, 367),
        "GP19": (47, 120), "GP23": (120, 229), "GP25": (284, 499), "GP26": (177, 264),
        "GP27": (263, 211), "GP32": (273, 401), "GP35": (410, 456), "GP41": (350, 403),
        "GP43": (412, 235), "GP49": (440, 178), "GP51": (488, 541), "GP58": (192, 293),
        "GP63": (318, 234), "GP72": (248, 314), "GP79": (177, 221), "GP80": (273, 187),
        "GP90": (143, 174), "GP93": (46, 235), "GP95": (43, 202), "GP148": (42, 166),
        "GP152": (174, 58), "GP166": (513, 210), "GP170": (254, 113), "GP171": (612, 509),
    },
    ("GSM4859308", "CD4 + Treg", "mean"): {
        "GP1": (379, 266), "GP4": (299, 289), "GP6": (281, 103), "GP11": (366, 151),
        "GP19": (83, 269), "GP23": (147, 184), "GP25": (237, 262), "GP26": (187, 54),
        "GP27": (237, 94), "GP32": (188, 246), "GP35": (353, 197), "GP38": (34, 269),
        "GP41": (242, 285), "GP42": (47, 126), "GP43": (313, 258), "GP45": (154, 222),
        "GP49": (338, 225), "GP51": (263, 312), "GP58": (207, 223), "GP64": (47, 49),
        "GP70": (151, 276), "GP71": (47, 292), "GP72": (196, 189), "GP78": (158, 359),
        "GP90": (47, 195), "GP95": (47, 172), "GP108": (163, 324), "GP113": (160, 299),
        "GP114": (47, 149), "GP143": (47, 241), "GP148": (47, 77), "GP152": (241, 71),
        "GP166": (314, 80), "GP171": (312, 159), "GP172": (47, 103), "GP186": (152, 509),
        "GP196": (47, 218),
    },
    ("GSM4859313", "CD4 + Treg", "active"): {
        "GP1": (624, 585), "GP4": (465, 420), "GP6": (359, 233), "GP11": (475, 222),
        "GP23": (115, 215), "GP25": (296, 254), "GP26": (167, 206), "GP27": (246, 238),
        "GP32": (273, 394), "GP35": (423, 364), "GP41": (350, 308), "GP43": (433, 473),
        "GP49": (441, 160), "GP51": (488, 369), "GP58": (224, 168), "GP63": (312, 79),
        "GP72": (249, 53), "GP80": (313, 192), "GP135": (192, 260), "GP152": (147, 181),
        "GP166": (469, 544), "GP170": (247, 102), "GP171": (612, 536),
    },
    ("GSM4859313", "CD4 + Treg", "mean"): {
        "GP1": (373, 270), "GP4": (339, 168), "GP6": (275, 105), "GP11": (363, 134),
        "GP25": (215, 197), "GP32": (206, 222), "GP35": (340, 194), "GP41": (261, 81),
        "GP43": (287, 275), "GP49": (339, 227), "GP51": (300, 251), "GP80": (148, 122),
        "GP135": (158, 192), "GP152": (156, 161), "GP166": (243, 248), "GP171": (327, 110),
    },
    ("GSM5024050", "CD8", "active"): {
        "GP1": (602, 633), "GP4": (254, 344), "GP5": (102, 234), "GP9": (193, 24),
        "GP10": (510, 461), "GP15": (108, 325), "GP21": (61, 291), "GP23": (78, 414),
        "GP25": (505, 631), "GP26": (337, 263), "GP32": (571, 599), "GP41": (382, 306),
        "GP43": (297, 109), "GP49": (204, 81), "GP51": (79, 492), "GP58": (528, 425),
        "GP80": (450, 258), "GP118": (141, 263), "GP166": (171, 500), "GP171": (616, 575),
        "GP181": (449, 362),
    },
    ("GSM5024050", "CD8", "mean"): {
        "GP1": (467, 403), "GP4": (123, 108), "GP10": (355, 211), "GP23": (113, 146),
        "GP25": (267, 463), "GP26": (172, 97), "GP32": (529, 543), "GP41": (182, 158),
        "GP43": (150, 49), "GP51": (51, 210), "GP58": (286, 146), "GP80": (242, 92),
        "GP118": (39, 167), "GP166": (125, 207), "GP171": (204, 198), "GP181": (271, 208),
    },
}


# --- doc:matched ---
SNR_CUTOFF = .05
THRESHOLD = f"{SNR_CUTOFF:.0%}"
PASS, LOW = "#286a98", "#c54b11"
PANEL_INCHES = 4.51
LABEL_CUTOFF = {"active": .25, "mean": .1}


def sampling_bounds(t, metric, side):
    """Estimate each pooled statistic and its ±3 SE endpoints on the original scale."""
    n = t["n_" + side].to_numpy()
    assert (n > 1).all()
    if metric == "active":
        value = t["n_active_" + side].to_numpy() / n
        np.testing.assert_allclose(value, t["active_" + side], atol=1e-14)
        se = np.sqrt(value * (1 - value) / n)
        upper = 1.
    else:
        value = t["mean_" + side].to_numpy()
        se = t["sd_loading_" + side].to_numpy() / np.sqrt(n)
        upper = np.inf
    assert np.isfinite(se).all() and (se >= 0).all()
    return value, np.column_stack((np.maximum(0, value - 3*se), np.minimum(upper, value + 3*se)))


def whiskers(ax, x, y, xends, yends, color, size):
    """Draw each bar in transformed coordinates, with caps in physical units."""
    lines = []
    caps = []
    half = 1.35 / (PANEL_INCHES * 72) * size
    for xx, yy, (xl, xh), (yl, yh) in zip(x, y, xends, yends):
        if xh > xl:
            lines.append([(xl, yy), (xh, yy)])
            caps.extend([[(b, yy-half), (b, yy+half)] for b in (xl, xh)])
        if yh > yl:
            lines.append([(xx, yl), (xx, yh)])
            caps.extend([[(xx-half, b), (xx+half, b)] for b in (yl, yh)])
    for segs, w in [(lines, .83), (caps, .74)]:
        ax.add_collection(LineCollection(segs, colors=color, lw=w, alpha=.74, zorder=2))


def matched_panel(ax, t, metric, colon):
    gsm, population = t.GSM.iloc[0], t.population.iloc[0]
    x, xends = sampling_bounds(t, metric, "atlas")
    y, yends = sampling_bounds(t, metric, "query")
    keep = t.passes_snr.to_numpy()
    low = ~keep
    assert len(t) == 200 and t.GP.is_unique
    if metric == "active":
        ticks = np.linspace(0, 1, 5)
    elif colon:
        ticks = np.array([0, .05, .1, .25, .5, 1., 2., 4., 6.])
    else:
        ticks = np.arange(7 if t.study.iloc[0] == "GSE164978" else 6) / 10

    def scale(z):
        if metric == "mean" and colon:
            return np.arcsinh(z / .065) / np.arcsinh(ticks[-1] / .065)
        return z / ticks[-1]

    # The colon mean-loading scale is nonlinear. Transform each endpoint separately.
    assert max(xends.max(), yends.max()) <= ticks[-1]
    xe, ye = scale(xends), scale(yends)
    left = -.052
    if colon:
        left = -.225 if metric == "mean" else -.145
    elif gsm == "GSM3691935" and metric == "mean":
        left = -.145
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
    for subset, color in [(keep, PASS), (low, LOW)]:
        xx, yy = scale(x[subset]), scale(y[subset])
        whiskers(ax, xx, yy, xe[subset], ye[subset], color, 1.058-left)
        ax.scatter(xx, yy, s=19, color=color, edgecolors="white", lw=.4,
                   zorder=4 if color == PASS else 5)
    centers = LABELS[gsm, population, metric]
    positions = {gp: np.asarray(xy) / (PANEL_INCHES * 144) for gp, xy in centers.items()}
    selected = np.maximum(x, y) > LABEL_CUTOFF[metric]
    assert set(t.GP[selected]) == set(positions)
    for i in np.flatnonzero(selected):
        gp = t.GP.iloc[i]
        color = LOW if low[i] else PASS
        relpos = (1., .5) if metric == "mean" and positions[gp][0] < .1 and scale(x[i]) < .10 else (.5, .5)
        ax.annotate(gp, (scale(x[i]), scale(y[i])), xytext=positions[gp], textcoords="axes fraction",
                    fontsize=8.5 if len(positions) <= 21 else 8,
                    ha="center", va="center", color=color, zorder=6,
                    bbox=dict(fc="white", ec="none", pad=.14, alpha=.96),
                    arrowprops=dict(arrowstyle="-", color=color, lw=.52, alpha=.78,
                                    relpos=relpos, shrinkA=1, shrinkB=2.9))
    assert keep.sum() > 2
    return np.corrcoef(x, y)[0, 1], np.corrcoef(x[keep], y[keep])[0, 1]


def matched(number, name, title):
    data = pd.read_csv(ASSETS / f"matched-{name}.csv")
    assert np.all(np.isfinite(data.snr) & (data.snr > 0))
    np.testing.assert_allclose(data.snr, data.training_sd / data.query_se, rtol=1e-11)
    assert data.passes_snr.equals(data.snr > SNR_CUTOFF)
    study, = data.study.unique()
    batch = batches.loc[batches.study == study].squeeze()
    samples = data.groupby(["GSM", "population"], sort=False)
    colon = name == "colon"
    width, row, side, top = 11.65, 5.78, PANEL_INCHES, 1.27
    height = top + len(samples) * row + .62
    fig = plt.figure(figsize=(width, height), dpi=110)

    def text(x, y, string, size=10, color=INK, bold=False, **kw):
        fig.text(x / width, 1 - y / height, string, fontsize=size, color=color,
                 weight="bold" if bold else "normal", va="center", **kw)

    def rule(y):
        fig.add_artist(Line2D([.03, .97], [1 - y / height] * 2, color=GRID, lw=.8,
                              transform=fig.transFigure))

    text(.36, .24, f"Fig. {number}   {title}", 15, INK, True)
    text(width - .36, .24, f"{study}    /    M2    /    {batch.n_cells:,} cells", 11.3,
         BLUE, True, ha="right")
    symbols = [Line2D([], [], marker="o", ms=4.8, color=c, ls="none", label=l)
               for c, l in [(PASS, f"SNR > {THRESHOLD}"), (LOW, f"SNR ≤ {THRESHOLD}")]]
    symbols.append(Line2D([], [], ls=(0, (4, 3)), lw=1.1, color="#8399ab", label="y = x"))
    symbols.append(Line2D([], [], marker="|", ms=6, lw=1., color=MUTED, label="±3 SE"))
    fig.legend(handles=symbols, ncol=4, loc="center left", bbox_to_anchor=(.024, 1 - .645 / height),
               borderaxespad=0, columnspacing=1.45, handlelength=1.6, handletextpad=.4, fontsize=10.6,
               numpoints=1, handler_map={symbols[-1]: HandlerLine2D(numpoints=2)})
    text(width - .36, .645, "SNR = training loading SD / query SE", 10.4, MUTED, ha="right")
    rule(.965)
    centers = [3.18, 8.74]
    for cx, label in zip(centers, ["Active-cell fraction", "Mean loading"]):
        text(cx, top, label, 13.2, INK, True, ha="center")
    for i, ((gsm, population), t) in enumerate(samples):
        info = t.iloc[0]
        y = top + .37 + i * row
        if i:
            rule(y - .25)
        text(.37, y, gsm, 11.2, BLUE, True)
        text(1.95, y, population, 10.7, INK, True)
        text(4.20, y, f"External  {info.n_query:,}     ·     ImmGenT  {info.n_atlas:,}", 10.4, MUTED)
        text(width - .36, y, f"{int(t.passes_snr.sum())} / 200 GPs with SNR > {THRESHOLD}", 10.4,
             PASS, True, ha="right")
        for cx, metric in zip(centers, ["active", "mean"]):
            ax = fig.add_axes([(cx - side / 2) / width, 1 - (y + .46 + side) / height,
                               side / width, side / height])
            r_all, r_pass = matched_panel(ax, t, metric, colon)
            text(cx - .23, y + .295, f"All GPs   r = {r_all:.3f}", 10.5, MUTED, ha="right")
            text(cx + .07, y + .295, f"SNR > {THRESHOLD}   r = {r_pass:.3f}", 10.8, PASS, True)
    text(.36, height - .47, "Bars show ±3 SE for independent pooled cells with fixed loadings. Bars stop at 0 and, for fractions, 1.", 10, MUTED)
    note = (f"GP labels use either axis (fraction > {LABEL_CUTOFF['active']:g}, "
            f"mean > {LABEL_CUTOFF['mean']:g}).")
    if colon:
        note += " Mean axes use asinh scaling. Pearson r uses raw values."
    text(.36, height - .24, note, 10, MUTED)
    save(fig, ASSETS / f"matched-{name}.pdf")


# --- doc:plot-spleen ---
if __name__ == "__main__":
    matched(3, "spleen", "Baseline spleen T cells")

# --- doc:plot-colon ---
if __name__ == "__main__":
    matched(4, "colon", "Colon lamina propria  ·  CD4 and regulatory T cells")

# --- doc:plot-armstrong ---
if __name__ == "__main__":
    matched(5, "armstrong", "Splenic CD8 T cells  ·  LCMV Armstrong, day 7")
