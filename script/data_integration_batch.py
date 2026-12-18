"""Render the data integration companion figures from batch summaries, matched profiles and ordered cell loadings."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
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
        "GP1": (351, 251), "GP4": (260, 227), "GP6": (339, 137), "GP11": (351, 170),
        "GP19": (47, 307), "GP23": (146, 207), "GP25": (208, 235), "GP26": (230, 81),
        "GP27": (288, 132), "GP32": (195, 210), "GP35": (324, 195), "GP38": (47, 241),
        "GP41": (236, 258), "GP42": (47, 109), "GP43": (396, 243), "GP45": (47, 285),
        "GP49": (304, 252), "GP51": (272, 282), "GP58": (286, 82), "GP64": (47, 43),
        "GP70": (47, 329), "GP71": (47, 263), "GP72": (191, 184), "GP78": (47, 395),
        "GP90": (47, 175), "GP95": (47, 153), "GP108": (42, 373), "GP113": (42, 351),
        "GP114": (42, 131), "GP143": (42, 219), "GP148": (42, 65), "GP152": (200, 49),
        "GP166": (263, 55), "GP171": (391, 146), "GP172": (42, 87), "GP186": (152, 468),
        "GP196": (42, 197),
    },
    ("GSM4859308", "Treg only", "active"): {
        "GP1": (623, 583), "GP4": (513, 585), "GP6": (544, 437), "GP11": (305, 200),
        "GP19": (40, 172), "GP23": (172, 283), "GP25": (425, 477), "GP26": (224, 222),
        "GP27": (533, 476), "GP32": (360, 376), "GP35": (527, 395), "GP41": (429, 436),
        "GP43": (463, 339), "GP49": (454, 203), "GP51": (488, 504), "GP58": (362, 343),
        "GP63": (260, 264), "GP68": (342, 131), "GP72": (354, 191), "GP79": (195, 199),
        "GP80": (415, 150), "GP90": (45, 150), "GP93": (45, 224), "GP95": (112, 201),
        "GP108": (40, 196), "GP135": (192, 102), "GP148": (119, 175), "GP152": (384, 298),
        "GP166": (459, 261), "GP170": (282, 66), "GP171": (613, 538), "GP174": (211, 126),
        "GP177": (324, 89),
    },
    ("GSM4859308", "Treg only", "mean"): {
        "GP1": (396, 243), "GP4": (300, 312), "GP6": (344, 194), "GP11": (260, 83),
        "GP19": (47, 397), "GP23": (152, 190), "GP25": (237, 281), "GP26": (147, 156),
        "GP27": (372, 217), "GP32": (173, 254), "GP33": (47, 23), "GP35": (344, 167),
        "GP38": (47, 155), "GP41": (293, 158), "GP42": (47, 265), "GP43": (223, 249),
        "GP45": (47, 375), "GP49": (326, 286), "GP51": (255, 311), "GP58": (192, 18),
        "GP64": (47, 45), "GP70": (47, 419), "GP71": (47, 353), "GP72": (228, 40),
        "GP78": (47, 485), "GP80": (283, 109), "GP90": (47, 331), "GP93": (47, 67),
        "GP94": (47, 89), "GP95": (47, 287), "GP108": (42, 463), "GP113": (42, 441),
        "GP114": (42, 309), "GP143": (42, 177), "GP148": (42, 199), "GP152": (347, 260),
        "GP166": (297, 135), "GP167": (42, 111), "GP168": (42, 133), "GP171": (176, 220),
        "GP172": (42, 221), "GP186": (152, 483), "GP196": (42, 243),
    },
    ("GSM4859308", "CD4 only", "active"): {
        "GP1": (623, 586), "GP4": (393, 533), "GP6": (217, 242), "GP11": (577, 380),
        "GP25": (239, 463), "GP26": (142, 295), "GP32": (271, 371), "GP35": (412, 452),
        "GP41": (352, 359), "GP43": (461, 253), "GP49": (478, 222), "GP51": (495, 472),
        "GP58": (135, 267), "GP63": (354, 194), "GP72": (214, 323), "GP79": (136, 216),
        "GP90": (47, 168), "GP93": (45, 194), "GP95": (83, 233), "GP148": (117, 193),
        "GP166": (500, 200), "GP170": (232, 200), "GP171": (619, 435),
    },
    ("GSM4859308", "CD4 only", "mean"): {
        "GP1": (333, 212), "GP4": (228, 250), "GP11": (347, 169), "GP19": (47, 307),
        "GP25": (173, 212), "GP26": (153, 147), "GP32": (224, 227), "GP35": (254, 204),
        "GP38": (47, 263), "GP41": (288, 103), "GP42": (47, 131), "GP43": (293, 174),
        "GP45": (47, 285), "GP49": (301, 249), "GP51": (271, 275), "GP58": (230, 93),
        "GP64": (47, 65), "GP70": (47, 373), "GP71": (47, 153), "GP72": (180, 189),
        "GP78": (47, 395), "GP79": (205, 62), "GP90": (47, 175), "GP95": (47, 197),
        "GP108": (42, 329), "GP113": (42, 351), "GP114": (42, 109), "GP143": (42, 241),
        "GP148": (42, 43), "GP166": (261, 66), "GP171": (299, 142), "GP172": (42, 87),
        "GP186": (152, 456), "GP196": (42, 219),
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
        "GP1": (351, 260), "GP4": (328, 165), "GP6": (282, 145), "GP11": (322, 116),
        "GP25": (174, 180), "GP32": (191, 205), "GP35": (328, 192), "GP41": (260, 108),
        "GP43": (300, 246), "GP49": (323, 218), "GP51": (383, 177), "GP80": (243, 51),
        "GP135": (150, 155), "GP152": (181, 34), "GP166": (239, 255), "GP171": (209, 231),
    },
    ("GSM4859313", "Treg only", "active"): {
        "GP1": (623, 587), "GP4": (485, 394), "GP6": (592, 456), "GP11": (367, 134),
        "GP23": (172, 336), "GP25": (392, 360), "GP26": (282, 183), "GP27": (557, 511),
        "GP32": (360, 384), "GP35": (503, 494), "GP41": (429, 269), "GP43": (439, 462),
        "GP49": (430, 107), "GP51": (512, 336), "GP58": (305, 209), "GP63": (318, 105),
        "GP68": (342, 273), "GP72": (369, 38), "GP79": (195, 143), "GP80": (415, 192),
        "GP135": (192, 200), "GP152": (317, 316), "GP166": (425, 548), "GP170": (272, 132),
        "GP171": (613, 524), "GP174": (230, 75), "GP177": (296, 30),
    },
    ("GSM4859313", "Treg only", "mean"): {
        "GP1": (343, 266), "GP4": (367, 155), "GP6": (353, 204), "GP11": (255, 92),
        "GP23": (142, 167), "GP25": (290, 144), "GP27": (358, 228), "GP32": (149, 194),
        "GP35": (301, 230), "GP41": (279, 118), "GP43": (204, 205), "GP49": (355, 179),
        "GP51": (370, 131), "GP58": (197, 27), "GP72": (252, 36), "GP80": (76, 102),
        "GP135": (138, 139), "GP152": (265, 259), "GP166": (234, 232), "GP171": (200, 170),
    },
    ("GSM4859313", "CD4 only", "active"): {
        "GP1": (623, 586), "GP4": (364, 444), "GP11": (553, 280), "GP23": (105, 228),
        "GP25": (215, 252), "GP26": (166, 185), "GP30": (93, 161), "GP32": (247, 335),
        "GP35": (388, 311), "GP41": (328, 268), "GP43": (437, 490), "GP49": (454, 161),
        "GP51": (495, 300), "GP63": (330, 19), "GP80": (246, 198), "GP135": (179, 302),
        "GP166": (500, 502), "GP170": (232, 113), "GP171": (609, 539),
    },
    ("GSM4859313", "CD4 only", "mean"): {
        "GP1": (333, 256), "GP4": (281, 230), "GP11": (347, 129), "GP25": (168, 207),
        "GP26": (201, 39), "GP32": (253, 123), "GP35": (302, 153), "GP41": (220, 189),
        "GP43": (230, 218), "GP49": (325, 205), "GP51": (324, 181), "GP80": (235, 93),
        "GP135": (104, 223), "GP166": (261, 255), "GP171": (304, 97),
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
    ("GSM5639645", "Control IEL 1", "active"): {
        "GP1": (620, 635), "GP3": (499, 595), "GP4": (419, 273), "GP9": (159, 306),
        "GP25": (229, 139), "GP26": (155, 261), "GP29": (527, 422), "GP32": (238, 354),
        "GP41": (204, 58), "GP43": (315, 547), "GP49": (367, 297), "GP51": (337, 54),
        "GP58": (239, 169), "GP62": (400, 473), "GP80": (271, 299), "GP100": (309, 122),
        "GP166": (266, 585), "GP170": (244, 248), "GP171": (457, 383),
    },
    ("GSM5639645", "Control IEL 1", "mean"): {
        "GP1": (493, 493), "GP3": (302, 304), "GP4": (220, 151), "GP9": (56, 125),
        "GP29": (358, 264), "GP32": (128, 177), "GP43": (156, 262), "GP49": (182, 99),
        "GP51": (128, 58), "GP62": (331, 395), "GP80": (91, 152), "GP100": (188, 73),
        "GP166": (126, 204), "GP171": (161, 138),
    },
    ("GSM5639648", "Control IEL 2", "active"): {
        "GP1": (620, 635), "GP3": (499, 539), "GP4": (448, 350), "GP23": (42, 243),
        "GP25": (229, 99), "GP26": (155, 298), "GP29": (527, 515), "GP32": (238, 393),
        "GP41": (195, 273), "GP43": (315, 527), "GP49": (367, 87), "GP51": (327, 44),
        "GP58": (239, 203), "GP62": (400, 541), "GP80": (194, 152), "GP100": (309, 188),
        "GP166": (256, 533), "GP170": (244, 335), "GP171": (457, 442), "GP181": (75, 187),
    },
    ("GSM5639648", "Control IEL 2", "mean"): {
        "GP1": (493, 496), "GP3": (302, 315), "GP4": (244, 179), "GP23": (33, 170),
        "GP26": (109, 46), "GP29": (358, 236), "GP32": (157, 189), "GP43": (156, 236),
        "GP49": (211, 71), "GP51": (162, 45), "GP62": (331, 417), "GP100": (178, 105),
        "GP166": (87, 239), "GP170": (163, 162), "GP171": (165, 136),
    },
    ("GSM5702452", "Liver MAIT cells", "active"): {
        "GP1": (623, 587), "GP4": (478, 428), "GP9": (353, 47), "GP13": (165, 208),
        "GP15": (261, 117), "GP23": (203, 285), "GP25": (377, 392), "GP26": (358, 334),
        "GP29": (372, 134), "GP30": (570, 433), "GP32": (454, 392), "GP35": (127, 311),
        "GP41": (338, 254), "GP43": (203, 356), "GP49": (546, 39), "GP51": (589, 202),
        "GP58": (570, 137), "GP80": (396, 209), "GP151": (107, 207), "GP163": (324, 82),
        "GP166": (392, 521), "GP170": (228, 206), "GP171": (613, 527),
    },
    ("GSM5702452", "Liver MAIT cells", "mean"): {
        "GP1": (406, 379), "GP4": (383, 276), "GP9": (256, 83), "GP23": (139, 240),
        "GP25": (280, 295), "GP26": (342, 207), "GP30": (371, 319), "GP32": (387, 240),
        "GP35": (193, 248), "GP41": (175, 195), "GP43": (224, 290), "GP49": (394, 74),
        "GP51": (375, 160), "GP58": (319, 152), "GP78": (40, 210), "GP80": (301, 123),
        "GP166": (261, 405), "GP171": (310, 322), "GP186": (112, 269),
    },
    ("GSM5702451", "Lung MAIT cells", "active"): {
        "GP1": (623, 587), "GP4": (357, 277), "GP6": (481, 367), "GP9": (385, 51),
        "GP11": (527, 354), "GP13": (436, 375), "GP15": (299, 57), "GP23": (237, 374),
        "GP25": (472, 409), "GP26": (217, 197), "GP30": (407, 116), "GP32": (539, 211),
        "GP35": (340, 370), "GP41": (433, 210), "GP43": (453, 277), "GP49": (580, 97),
        "GP51": (361, 395), "GP58": (244, 161), "GP63": (157, 334), "GP72": (299, 265),
        "GP79": (517, 272), "GP80": (354, 119), "GP151": (405, 353), "GP163": (508, 122),
        "GP166": (407, 533), "GP170": (282, 115), "GP171": (613, 527), "GP177": (244, 48),
    },
    ("GSM5702451", "Lung MAIT cells", "mean"): {
        "GP1": (421, 374), "GP4": (321, 151), "GP6": (384, 242), "GP9": (239, 51),
        "GP11": (395, 274), "GP13": (213, 257), "GP23": (162, 251), "GP25": (314, 329),
        "GP30": (145, 144), "GP32": (370, 167), "GP35": (307, 262), "GP41": (176, 170),
        "GP43": (226, 283), "GP49": (392, 80), "GP51": (244, 306), "GP63": (126, 172),
        "GP78": (107, 232), "GP79": (380, 191), "GP80": (306, 114), "GP108": (35, 213),
        "GP151": (379, 341), "GP163": (281, 75), "GP166": (258, 428), "GP170": (130, 108),
        "GP171": (377, 218), "GP186": (112, 516),
    },
    ("GSM5702450", "Spleen MAIT cells", "active"): {
        "GP1": (623, 587), "GP4": (476, 496), "GP6": (182, 13), "GP9": (303, 88),
        "GP13": (280, 253), "GP15": (348, 108), "GP23": (206, 338), "GP25": (480, 328),
        "GP26": (108, 140), "GP30": (227, 254), "GP32": (427, 317), "GP35": (83, 251),
        "GP41": (333, 267), "GP43": (451, 400), "GP49": (500, 40), "GP51": (402, 107),
        "GP58": (386, 257), "GP79": (255, 94), "GP80": (431, 138), "GP151": (187, 141),
        "GP163": (236, 15), "GP166": (304, 570), "GP170": (192, 106), "GP171": (613, 538),
    },
    ("GSM5702450", "Spleen MAIT cells", "mean"): {
        "GP1": (415, 369), "GP4": (380, 293), "GP15": (341, 126), "GP23": (209, 254),
        "GP25": (297, 335), "GP30": (362, 201), "GP32": (273, 307), "GP35": (121, 228),
        "GP41": (217, 307), "GP43": (331, 308), "GP49": (352, 85), "GP51": (342, 152),
        "GP58": (385, 228), "GP79": (285, 89), "GP80": (364, 176), "GP113": (35, 206),
        "GP163": (243, 54), "GP166": (261, 418), "GP171": (399, 256), "GP186": (112, 365),
    },
    ("GSM5872770", "Batch 1 · Mouse 1", "active"): {
        "GP1": (623, 587), "GP4": (504, 581), "GP6": (592, 474), "GP11": (367, 307),
        "GP12": (109, 148), "GP15": (190, 183), "GP23": (172, 214), "GP25": (449, 505),
        "GP26": (282, 241), "GP27": (567, 566), "GP32": (302, 489), "GP35": (527, 491),
        "GP41": (429, 365), "GP43": (439, 571), "GP49": (454, 93), "GP51": (512, 417),
        "GP58": (362, 378), "GP63": (318, 405), "GP68": (342, 202), "GP72": (393, 129),
        "GP79": (253, 172), "GP80": (357, 66), "GP135": (231, 28), "GP152": (384, 417),
        "GP166": (387, 487), "GP170": (301, 132), "GP171": (613, 533), "GP174": (202, 321),
        "GP177": (324, 96),
    },
    ("GSM5872770", "Batch 1 · Mouse 1", "mean"): {
        "GP1": (416, 404), "GP4": (295, 316), "GP6": (358, 216), "GP11": (234, 114),
        "GP17": (242, 164), "GP23": (45, 312), "GP25": (259, 205), "GP26": (48, 193),
        "GP27": (349, 302), "GP32": (151, 351), "GP35": (312, 191), "GP41": (44, 281),
        "GP43": (154, 387), "GP49": (270, 52), "GP51": (302, 370), "GP58": (202, 36),
        "GP63": (45, 51), "GP72": (152, 16), "GP79": (44, 239), "GP80": (219, 90),
        "GP90": (48, 114), "GP108": (37, 217), "GP152": (355, 264), "GP155": (37, 169),
        "GP166": (235, 140), "GP171": (300, 165), "GP174": (37, 138),
    },
    ("GSM5872770", "Batch 1 · Mouse 2", "active"): {
        "GP1": (623, 587), "GP4": (513, 572), "GP6": (592, 463), "GP11": (367, 320),
        "GP25": (392, 502), "GP26": (282, 209), "GP27": (557, 545), "GP32": (336, 525),
        "GP35": (527, 477), "GP41": (429, 386), "GP43": (439, 557), "GP49": (430, 123),
        "GP51": (512, 395), "GP58": (305, 382), "GP63": (260, 356), "GP68": (342, 204),
        "GP72": (369, 145), "GP79": (195, 192), "GP80": (391, 63), "GP135": (231, 82),
        "GP152": (356, 452), "GP166": (454, 488), "GP170": (301, 144), "GP171": (613, 535),
        "GP174": (202, 306), "GP177": (296, 64),
    },
    ("GSM5872770", "Batch 1 · Mouse 2", "mean"): {
        "GP1": (416, 393), "GP4": (295, 309), "GP6": (339, 217), "GP11": (224, 128),
        "GP23": (45, 143), "GP25": (264, 240), "GP26": (139, 35), "GP27": (349, 295),
        "GP32": (155, 299), "GP35": (312, 186), "GP41": (232, 154), "GP43": (178, 337),
        "GP49": (270, 56), "GP51": (259, 200), "GP58": (174, 198), "GP63": (223, 102),
        "GP72": (190, 39), "GP79": (92, 194), "GP80": (219, 71), "GP152": (235, 325),
        "GP166": (288, 162), "GP171": (190, 222), "GP174": (128, 224),
    },
    ("GSM5872770", "Batch 1 · Mouse 3", "active"): {
        "GP1": (623, 587), "GP4": (513, 522), "GP6": (592, 505), "GP11": (367, 383),
        "GP23": (115, 189), "GP25": (425, 504), "GP26": (282, 248), "GP27": (557, 563),
        "GP32": (336, 523), "GP35": (527, 397), "GP41": (429, 357), "GP43": (439, 561),
        "GP49": (430, 49), "GP51": (454, 402), "GP58": (362, 306), "GP63": (260, 388),
        "GP68": (342, 202), "GP72": (369, 136), "GP79": (253, 182), "GP80": (376, 60),
        "GP135": (231, 54), "GP152": (317, 443), "GP166": (425, 435), "GP170": (234, 153),
        "GP171": (613, 545), "GP174": (202, 327), "GP177": (296, 58),
    },
    ("GSM5872770", "Batch 1 · Mouse 3", "mean"): {
        "GP1": (416, 395), "GP4": (295, 353), "GP6": (358, 228), "GP11": (229, 111),
        "GP17": (45, 190), "GP23": (79, 272), "GP25": (154, 278), "GP26": (48, 167),
        "GP27": (358, 284), "GP32": (155, 358), "GP35": (326, 166), "GP41": (260, 168),
        "GP43": (154, 323), "GP49": (294, 104), "GP51": (311, 326), "GP58": (159, 31),
        "GP63": (45, 117), "GP72": (209, 38), "GP79": (154, 255), "GP80": (229, 68),
        "GP152": (370, 311), "GP166": (264, 139), "GP171": (305, 217), "GP174": (42, 142),
    },
    ("GSM5872770", "Batch 2 · Mouse 1", "active"): {
        "GP1": (623, 587), "GP4": (513, 578), "GP6": (544, 478), "GP11": (300, 386),
        "GP25": (425, 483), "GP26": (224, 279), "GP27": (567, 566), "GP32": (297, 432),
        "GP35": (527, 432), "GP41": (429, 412), "GP43": (439, 582), "GP49": (454, 142),
        "GP51": (488, 488), "GP58": (367, 332), "GP63": (260, 309), "GP68": (342, 268),
        "GP72": (393, 76), "GP79": (195, 115), "GP80": (415, 175), "GP135": (231, 72),
        "GP152": (317, 464), "GP163": (128, 185), "GP166": (454, 75), "GP170": (301, 138),
        "GP171": (613, 537), "GP174": (202, 211), "GP177": (296, 45),
    },
    ("GSM5872770", "Batch 2 · Mouse 1", "mean"): {
        "GP1": (416, 312), "GP4": (295, 288), "GP6": (339, 199), "GP11": (296, 128),
        "GP25": (183, 287), "GP27": (353, 271), "GP32": (179, 258), "GP35": (331, 171),
        "GP41": (260, 231), "GP43": (183, 396), "GP49": (299, 77), "GP51": (187, 315),
        "GP58": (44, 180), "GP63": (228, 115), "GP72": (214, 46), "GP79": (44, 145),
        "GP80": (234, 78), "GP152": (269, 313), "GP166": (38, 78), "GP171": (267, 154),
        "GP174": (37, 115),
    },
    ("GSM5872770", "Batch 2 · Mouse 2", "active"): {
        "GP1": (623, 587), "GP4": (513, 580), "GP6": (544, 486), "GP11": (367, 297),
        "GP25": (392, 532), "GP26": (224, 217), "GP27": (567, 567), "GP32": (302, 481),
        "GP35": (527, 432), "GP41": (429, 413), "GP43": (439, 579), "GP49": (454, 173),
        "GP51": (512, 524), "GP58": (362, 360), "GP63": (260, 171), "GP68": (342, 206),
        "GP72": (369, 56), "GP79": (195, 115), "GP80": (357, 157), "GP135": (245, 49),
        "GP152": (389, 468), "GP166": (425, 67), "GP170": (301, 131), "GP171": (613, 535),
        "GP174": (202, 282), "GP177": (305, 34),
    },
    ("GSM5872770", "Batch 2 · Mouse 2", "mean"): {
        "GP1": (416, 309), "GP4": (295, 325), "GP6": (358, 254), "GP11": (224, 126),
        "GP23": (45, 133), "GP25": (154, 292), "GP26": (91, 207), "GP27": (325, 287),
        "GP32": (155, 269), "GP35": (312, 187), "GP41": (155, 210), "GP43": (221, 396),
        "GP49": (275, 72), "GP51": (259, 241), "GP58": (226, 149), "GP72": (185, 33),
        "GP79": (44, 109), "GP80": (224, 100), "GP152": (197, 318), "GP166": (220, 60),
        "GP171": (257, 173), "GP174": (32, 159),
    },
    ("GSM5872770", "Batch 2 · Mouse 3", "active"): {
        "GP1": (623, 587), "GP4": (504, 583), "GP6": (592, 490), "GP11": (367, 308),
        "GP25": (392, 523), "GP26": (282, 233), "GP27": (557, 573), "GP32": (302, 468),
        "GP35": (527, 439), "GP41": (429, 431), "GP43": (439, 578), "GP49": (454, 163),
        "GP51": (512, 503), "GP58": (362, 366), "GP63": (318, 138), "GP68": (342, 232),
        "GP72": (393, 70), "GP79": (195, 183), "GP80": (357, 164), "GP135": (221, 99),
        "GP152": (384, 464), "GP166": (454, 69), "GP170": (258, 74), "GP171": (613, 524),
        "GP174": (202, 269), "GP177": (324, 73),
    },
    ("GSM5872770", "Batch 2 · Mouse 3", "mean"): {
        "GP1": (416, 357), "GP4": (276, 242), "GP6": (339, 208), "GP11": (224, 115),
        "GP25": (183, 275), "GP27": (325, 282), "GP32": (179, 245), "GP35": (317, 170),
        "GP41": (222, 140), "GP43": (221, 364), "GP49": (280, 115), "GP51": (254, 193),
        "GP58": (159, 168), "GP72": (176, 18), "GP80": (234, 75), "GP152": (226, 300),
        "GP166": (225, 45), "GP171": (257, 168), "GP174": (104, 136),
    },
    ("GSM6124210", "Day 7", "active"): {
        "GP1": (626.65, 606.66), "GP4": (339.71, 271.31), "GP11": (414.22, 262.5),
        "GP15": (254.32, 358.27), "GP23": (70.13, 422.8), "GP25": (507.15, 496.52),
        "GP26": (579.27, 569.68), "GP30": (410.88, 64.73), "GP32": (578.65, 595.45),
        "GP35": (406.69, 336.33), "GP41": (317.95, 194.49), "GP43": (620.18, 337.34),
        "GP49": (253.48, 173.62), "GP51": (363.99, 137.48), "GP58": (585.46, 391.26),
        "GP63": (394.97, 583.76), "GP80": (494.6, 259.14), "GP163": (87.71, 201.17),
        "GP166": (119.53, 588.72), "GP171": (609.74, 534.79), "GP174": (402.5, 507.2),
    },
    ("GSM6124210", "Day 7", "mean"): {
        "GP1": (350.59, 349.42), "GP4": (173.97, 167.07), "GP11": (182.61, 79.45),
        "GP15": (120.57, 165.57), "GP17": (28.89, 121.67), "GP23": (52.18, 205.27),
        "GP25": (191.98, 277.78), "GP26": (319.07, 382.91), "GP30": (173.08, 38.43),
        "GP32": (449.08, 511.07), "GP35": (223.17, 174.99), "GP41": (240.86, 75.92),
        "GP43": (328.69, 169.71), "GP51": (119.85, 34.01), "GP58": (283.55, 122.87),
        "GP63": (145.76, 221.38), "GP80": (229.04, 105.48), "GP166": (104.55, 291.16),
        "GP171": (233.2, 147.49), "GP174": (204.64, 211.22),
    },
    ("GSM6124212", "Day 21", "active"): {
        "GP1": (621.85, 606.66), "GP4": (310.91, 311.52), "GP11": (423.82, 435.18),
        "GP15": (244.72, 229.75), "GP23": (70.13, 333.86), "GP25": (507.15, 232.92),
        "GP26": (579.27, 570.4), "GP30": (410.88, 143.64), "GP32": (578.65, 544.57),
        "GP35": (406.69, 341.98), "GP41": (317.95, 226.26), "GP43": (620.18, 459.38),
        "GP49": (253.48, 118.25), "GP51": (354.39, 145.04), "GP58": (595.06, 389.44),
        "GP63": (370.97, 439.97), "GP80": (494.6, 314.92), "GP135": (66.78, 202.49),
        "GP166": (119.53, 523.43), "GP171": (609.74, 516.21), "GP174": (402.5, 243.49),
    },
    ("GSM6124212", "Day 21", "mean"): {
        "GP1": (350.59, 326.1), "GP4": (250.77, 84.35), "GP11": (149.01, 202.01),
        "GP15": (62.97, 137.94), "GP23": (95.38, 97.24), "GP25": (225.58, 115.75),
        "GP26": (319.07, 354.39), "GP30": (120.28, 37.81), "GP32": (415.48, 266.09),
        "GP35": (175.17, 253.55), "GP41": (116.06, 142.24), "GP43": (328.69, 192.78),
        "GP51": (172.65, 52.04), "GP58": (249.95, 170.44), "GP63": (126.56, 166.42),
        "GP80": (229.04, 194.36), "GP135": (35.65, 86.96), "GP166": (90.15, 204.57),
        "GP171": (209.2, 225.51), "GP174": (195.04, 78.31),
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


def matched_panel(ax, t, metric, name):
    nonlinear = metric == "mean" and name in ("colon", "mait")
    gsm, population = t.GSM.iloc[0], t.population.iloc[0]
    x, xends = sampling_bounds(t, metric, "atlas")
    y, yends = sampling_bounds(t, metric, "query")
    keep = t.passes_snr.to_numpy()
    low = ~keep
    assert len(t) == 200 and t.GP.is_unique
    if metric == "active":
        ticks = np.linspace(0, 1, 5)
    elif name == "b16":
        ticks = np.arange(8) / 10
    elif name == "mait":
        ticks = np.array([0, .05, .1, .2, .4, .8, 1.5])
    elif name == "colon":
        ticks = np.array([0, .05, .1, .25, .5, 1., 2., 4., 8.])
    else:
        ticks = np.arange(7 if name in ("armstrong", "iel", "injury") else 6) / 10

    def scale(z):
        if nonlinear:
            return np.arcsinh(z / .065) / np.arcsinh(ticks[-1] / .065)
        return z / ticks[-1]

    # Transform sampling endpoints individually on nonlinear mean-loading axes.
    assert max(xends.max(), yends.max()) <= ticks[-1]
    xe, ye = scale(xends), scale(yends)
    left = -.105 if name == "b16" else -.052
    if name == "mait":
        left = -.135 if metric == "mean" else -.145
    elif name == "injury":
        left = -.14 if metric == "mean" else -.145
    elif name == "colon":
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
    ax.set_ylabel("External  ·  T-RBI CD8" if name == "b16" else "External", labelpad=5, fontsize=10.5)
    ax.set_xlabel("ImmGenT  ·  CD8 pmel" if name == "b16" else "ImmGenT  ·  pooled cells", labelpad=5, fontsize=10.5)
    for subset, color in [(keep, PASS), (low, LOW)]:
        xx, yy = scale(x[subset]), scale(y[subset])
        whiskers(ax, xx, yy, xe[subset], ye[subset], color, 1.058-left)
        ax.scatter(xx, yy, s=15 if name == "mait" and nonlinear else 19, color=color, edgecolors="white", lw=.4,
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


GP_COLORS = {
    1: "#385F8B",
    49: "#EA8D3E",
    58: "#0A988A",
    43: "#CC5066",
    171: "#8467B9",
    41: "#E3BE42",
    166: "#48ACD5",
    32: "#AF7144",
    80: "#9D5BB1",
    35: "#79A43D",
    186: "#CC4627",
    78: "#A44E8D",
    51: "#54814B",
    11: "#007B77",
    4: "#699FDB",
    25: "#126044",
    10: "#C7477A",
    181: "#CE6822",
    62: "#E5A332",
    29: "#118986",
    3: "#82569F",
    68: "#099880",
    30: "#CF8F22",
    151: "#9663A5",
    6: "#C54A71",
    27: "#BD7621",
    152: "#8767B0",
    2: "#147566",
    26: "#6B6978",
    63: "#9F6438",
    100: "#9F4366",
    174: "#8657A2",
}

STRUCTURE = Path("experiments/data_integration/structure")


def ordered_cells(t):
    info = t.iloc[0]
    suffix = {"CD4 only": "-cd4", "Treg only": "-treg"}.get(info.population, "")
    if info.GSM == "GSM5872770":
        suffix = "-" + "".join(c for c in info.population if c.isdigit())
    path = STRUCTURE / f"{info.GSM}{suffix}.csv"
    if not path.is_file():
        raise FileNotFoundError(
            f"{path} is missing. Run script/data_integration_batch_inputs.R first."
        )
    bars = pd.read_csv(path, float_precision="round_trip")
    src = bars.pop("source").to_numpy()
    n = len(bars)
    assert len(t) == 200 and t.GP.is_unique and t.passes_snr.equals(t.snr > SNR_CUTOFF)
    assert (
        n == info.n_atlas + info.n_query
        and (src == "atlas").sum() == info.n_atlas
        and (src == "query").sum() == info.n_query
    )
    pooled = (t.mean_atlas * info.n_atlas + t.mean_query * info.n_query) / n
    top = pooled[t.passes_snr].nlargest(10).index
    assert len(top) == 10 and t.loc[top, "passes_snr"].all()
    assert list(bars) == t.GP[top].tolist()
    L = bars.to_numpy()
    assert np.all(np.isfinite(L)) and (L >= 0).all() and (L.sum(1) > 0).all()
    np.testing.assert_allclose(L.mean(0), pooled[top], atol=1e-12)
    for group in ["atlas", "query"]:
        sub = L[src == group]
        assert (t["n_" + group] == len(sub)).all()
        np.testing.assert_allclose(sub.mean(0), t.loc[top, "mean_" + group], atol=1e-12)
        np.testing.assert_allclose(sub.std(0, ddof=1), t.loc[top, "sd_loading_" + group], atol=1e-12)
        np.testing.assert_array_equal(
            (sub > t.loc[top, "cutoff"].to_numpy()).sum(0), t.loc[top, "n_active_" + group]
        )
    return L, src, list(bars)


def structure(ax, L, keep, colors, limit):
    # The two masks are complementary. Every retained cell keeps its pooled rank.
    n = len(L)
    compressed = limit > 3
    ymax = 3.85 if compressed else 3.0

    def scale(z):
        return np.minimum(z, 3) + np.maximum(z - 3, 0) * 0.85 / (limit - 3) if compressed else z

    y = np.cumsum(L, axis=1)
    y[~keep] = 0
    heights = scale(y)
    assert heights.max() <= ymax and np.all(np.diff(heights, axis=1) >= 0)
    if compressed:
        raw = np.where(heights > 3, 3 + (heights - 3) * (limit - 3) / 0.85, heights)
        np.testing.assert_allclose(raw, y, atol=1e-12)
    xx = np.arange(n + 1)
    for j in reversed(range(L.shape[1])):
        h = heights[:, j]
        ax.fill_between(
            xx,
            np.r_[h, h[-1]],
            0,
            step="post",
            lw=0,
            facecolor=colors[j],
            edgecolor="none",
            antialiased=False,
            zorder=1,
        )
    ax.set_xlim(0, n)
    ax.set_ylim(0, ymax)
    ticks = np.arange(4)
    if compressed:
        ticks = np.r_[ticks, limit]
        ax.axhspan(3, ymax, color="#59788E", alpha=0.065, zorder=2, lw=0)
        ax.axhline(3, color=MUTED, lw=0.75, ls=(0, (4, 3)), alpha=0.65, zorder=3)
    ax.set_yticks(scale(ticks), [f"{v:g}" for v in ticks])
    ax.tick_params(axis="both", length=0, labelsize=9.1, pad=5)
    for mark in [1, 2, 3]:
        ax.axhline(mark, color=MUTED, lw=0.55, alpha=0.15, zorder=2)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.axhline(0, color="#92AAB9", lw=0.8, clip_on=False, zorder=3)
    return y


def matched_page(number, name, title, t, num, count):
    info = t.iloc[0]
    L, src, gps = ordered_cells(t)
    n = len(L)
    palette = {**GP_COLORS, 63: "#B25A70"} if name == "b16" else GP_COLORS
    colors = [palette[int(g[2:])] for g in gps]
    total = L.sum(1)
    limit = next(
        k for k in (3, 5, 10, 20, 30, 50, 100, 150, 200, 250, 300, 500, 1000) if k >= total.max()
    )
    if name == "b16":
        # Use the same compressed range for both tumor samples.
        assert total.max() <= 150
        limit = 150
    w, h, side = 11.65, 12.54 if name == "b16" else 11.94, PANEL_INCHES
    fig = plt.figure(figsize=(w, h), facecolor="white")

    def txt(x, y, s, sz=10, c=INK, bold=False, ha="left"):
        return fig.text(
            x / w,
            1 - y / h,
            s,
            fontsize=sz,
            color=c,
            fontweight="bold" if bold else "normal",
            ha=ha,
            va="center",
        )

    def rule(y):
        fig.add_artist(
            Line2D(
                [0.36 / w, 1 - 0.36 / w],
                [1 - y / h] * 2,
                transform=fig.transFigure,
                lw=0.9,
                color=GRID,
            )
        )

    if name not in ["armstrong", "mait"]:
        title += "   ·   " + info.population
    if name == "mait":
        title = info.population
    txt(
        0.36,
        0.255,
        f"FIGURE {number}     /     {t.study.iloc[0]}     /     {info.GSM}     /     M2",
        10.6,
        BLUE,
        True,
    )
    txt(w - 0.36, 0.255, f"COMPARISON     {num:02d} / {count:02d}", 9.7, MUTED, True, "right")
    txt(0.36, 0.635, title, 15.6, INK, True)
    txt(
        w - 0.36,
        0.635,
        f"ImmGenT   {info.n_atlas:,}     ·     External   {info.n_query:,} cells",
        11.5,
        INK,
        True,
        "right",
    )
    k = int(t.passes_snr.sum())
    keys = [
        Line2D([], [], marker="o", ms=5.2, color=c, ls="none", label=l)
        for c, l in [(PASS, f"SNR > 5%  ({k})"), (LOW, f"SNR ≤ 5%  ({200-k})")]
    ]
    keys.extend(
        [
            Line2D([], [], ls=(0, (4, 3)), lw=1.1, color="#8399ab", label="y = x"),
            Line2D([], [], marker="|", ms=6, lw=1, color=MUTED, label="±3 SE"),
        ]
    )
    fig.legend(
        handles=keys,
        ncol=4,
        loc="center left",
        bbox_to_anchor=(0.023, 1 - 1.01 / h),
        borderaxespad=0,
        columnspacing=1.15,
        handlelength=1.6,
        handletextpad=0.38,
        fontsize=10.1,
        numpoints=1,
        handler_map={keys[-1]: HandlerLine2D(numpoints=2)},
    )
    txt(w - 0.36, 1.01, "SNR = training loading SD / query SE", 10.2, MUTED, False, "right")
    rule(1.24)
    for x, metric, label in [
        (3.175, "active", "Active-cell fraction"),
        (8.735, "mean", "Mean loading"),
    ]:
        txt(x, 1.51, label, 13, INK, True, "center")
        ax = fig.add_axes([(x - side / 2) / w, 1 - (2.00 + side) / h, side / w, side / h])
        r1, r2 = matched_panel(ax, t, metric, name)
        txt(x - 0.2, 1.80, f"All GPs   r = {r1:.3f}", 10.4, MUTED, False, "right")
        txt(x + 0.075, 1.80, f"SNR > 5%   r = {r2:.3f}", 10.6, PASS, True)
    rule(7.115)
    txt(0.36, 7.41, "Cell-level structure", 13, INK, True)
    txt(
        w - 0.36,
        7.41,
        f"Top 10 GPs by pooled mean loading  ·  SNR > {THRESHOLD}",
        10,
        MUTED,
        False,
        "right",
    )
    left, right = 1.58, w - 0.36
    txt(0.36, 7.685, "GP", 10, INK, True)
    txt(0.36, 7.895, "Pooled mean", 9.6, MUTED)
    for j, (gp, avg, color) in enumerate(zip(gps, L.mean(0), colors)):
        x = left + j * (right - left) / len(gps)
        fig.add_artist(
            Rectangle(
                (x / w, 1 - 7.757 / h),
                0.144 / w,
                0.144 / h,
                transform=fig.transFigure,
                color=color,
                lw=0,
            )
        )
        txt(x + 0.19, 7.685, gp, 10.1, INK, True)
        txt(x + 0.19, 7.895, f"{avg:.3f}", 9.7, MUTED)
    height = 1.215
    both = []
    for j, (group, title, ng) in enumerate(
        [("atlas", "ImmGenT", info.n_atlas), ("query", "External", info.n_query)]
    ):
        top = 8.105 + j * (height + 0.205)
        txt(0.36, top + height / 2 - 0.12, title, 10.5, INK, True)
        txt(0.36, top + height / 2 + 0.12, f"{ng:,} cells", 9.4, MUTED)
        ax = fig.add_axes([left / w, 1 - (top + height) / h, (right - left) / w, height / h])
        both.append(structure(ax, L, src == group, colors, limit))
        if j == 0:
            ax.set_xticks([])
        else:
            step = next(k for k in (100, 200, 250, 500, 1000, 1500, 2000, 2500) if n / k < 6.8)
            ticks = [1, *range(step, n - round(0.60 * step), step), n]
            ax.set_xticks(np.array(ticks) - 0.5, [f"{x:,}" for x in ticks])
            ax.set_xlabel("Cell rank in the pooled 1D t-SNE order", fontsize=10.2, labelpad=5)
    np.testing.assert_array_equal(both[0] + both[1], np.cumsum(L, axis=1))
    assert not np.any((both[0][:, -1] > 0) & (both[1][:, -1] > 0))
    rule(11.285)
    txt(
        0.36,
        11.48,
        "Each column stacks one cell’s ten loadings. Blank positions belong to the other group. Both rows use the same scale.",
        9.65,
        MUTED,
    )
    notes = []
    if limit > 3:

        notes.append(f"Shading marks the compressed scale above 3 (maximum {total.max():.2f}).")
    if name in ("mait", "colon"):
        notes.append("Mean loading uses asinh axes. Pearson r uses raw values.")
    if not notes:
        notes.append(
            "Bars on the scatterplots show ±3 sampling SE with fixed loadings and independent cells."
        )
    if name == "b16":
        notes.append("Error bars show ±3 sampling SE with fixed loadings.")
        rule(11.895)
        txt(0.36, 12.082, f"External  ·  T-RBI CD8 cells from a CAR T-cell sort ({info.n_query:,} of {info.n_projected:,} projected)."
            f"     ImmGenT  ·  CD8 pmel cells from I35H2 ({info.n_I35H2}) and I35H4 ({info.n_I35H4}).", 9.35, INK)
        txt(0.36, 12.312, "The ImmGenT samples were taken one day after treatment. Receptors and timing differ."
            " I35H4 also received anti-PD-1 and anti-4-1BB.", 9.15, MUTED)
    txt(0.36, 11.715, "  ".join(notes), 9.2, MUTED)
    return fig


def matched(number, name, title):
    data = pd.read_csv(ASSETS / f"matched-{name}.csv")
    np.testing.assert_allclose(data.snr, data.training_sd / data.query_se, rtol=1e-11)
    assert data.passes_snr.equals(data.snr > SNR_CUTOFF)
    groups = data.groupby(["GSM", "population"], sort=False)
    metadata = {"Title": title, "CreationDate": None, "ModDate": None}
    with plt.rc_context({"path.simplify": False}), PdfPages(
        ASSETS / f"matched-{name}.pdf", metadata=metadata
    ) as pdf:
        for num, (_, t) in enumerate(groups, 1):
            fig = matched_page(number, name, title, t.reset_index(drop=True), num, len(groups))
            pdf.savefig(fig)
            plt.close(fig)
        assert pdf.get_pagecount() == len(groups)


# --- doc:plot-spleen ---
if __name__ == "__main__":
    matched(3, "spleen", "Baseline spleen")

# --- doc:plot-colon ---
if __name__ == "__main__":
    matched(4, "colon", "Colon lamina propria  ·  SPF")

# --- doc:plot-armstrong ---
if __name__ == "__main__":
    matched(5, "armstrong", "Splenic CD8 T cells  ·  LCMV Armstrong, day 7")

# --- doc:plot-iel ---
if __name__ == "__main__":
    matched(6, "iel", "Intestinal IELs  ·  CD8αα + γδ T cells")

# --- doc:plot-mait ---
if __name__ == "__main__":
    matched(7, "mait", "MAIT cells in liver, lung and spleen")

# --- doc:plot-injury ---
if __name__ == "__main__":
    matched(8, "injury", "Colon Tregs after muscle injury")

# --- doc:plot-b16 ---
if __name__ == "__main__":
    matched(9, "b16", "B16 tumor CAR T cells")
