"""Match seeded training sample positions to the corresponding vector bars in the published Figure 3B."""
import re
import sys
import zlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

pdf = Path("figures/final-selected/Figure 3/3B.pdf").read_bytes()
for start in re.finditer(rb"stream\r?\n", pdf):
    try:
        contents = zlib.decompress(pdf[start.end() :])
    except zlib.error:
        continue
    if contents.count(b" re\n f\n") >= 60000:
        break
else:
    raise ValueError("Could not find the vector bars of manuscript Figure 3B")
parts = re.split(rb"([\d.]+ [\d.]+ [\d.]+) scn\n", contents)
topic_colors = {
    "1.000 0.078 0.576": "GP68",
    "0.000 0.749 1.000": "GP22",
    "0.400 0.804 0.000": "GP3",
    "1.000 0.725 0.059": "GP30",
    "0.600 0.196 0.800": "GP29",
    "0.933 0.463 0.000": "GP58",
}
sample = pd.read_csv(sys.argv[1])
parts_by_gp = {gp: [] for gp in topic_colors.values()}
group_sizes = set(sample.lineage.value_counts())
for col, part in zip(parts[1::2], parts[2::2]):
    matches = re.findall(rb"([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+) re\n f\n", part)
    if len(matches) in group_sizes:
        parts_by_gp[topic_colors[col.decode()]].append(np.array(matches, float))
lineages = ["CD8", "CD4", "Treg", "gdT", "CD8aa", "Tz", "DN"]
assert all(len(groups) == 7 for groups in parts_by_gp.values())
matched = []
for j, name in enumerate(lineages):
    original = np.column_stack([rects[j][:, 3] for rects in parts_by_gp.values()])
    group = sample.loc[sample.lineage == name]
    raw = group[list(parts_by_gp)].to_numpy()
    assert len(group) == len(original)
    # The PDF records rectangle heights in points rounded to two decimals.
    # Within each lineage, match the six heights jointly, once per cell.
    scale = original.sum() / raw.sum()
    _, cells = linear_sum_assignment(cdist(original, raw * scale, metric="sqeuclidean"))
    scale = np.sum(original * raw[cells]) / np.sum(raw[cells] ** 2)
    error = np.abs(original - raw[cells] * scale).max()
    assert error < 0.006, "Published bars disagree beyond PDF coordinate rounding"
    matched.extend(group.index[cells] + 1)
assert sorted(matched) == list(range(1, 10001))
np.savetxt(sys.stdout, matched, fmt="%d")
