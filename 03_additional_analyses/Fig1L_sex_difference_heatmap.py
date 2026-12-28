"""Fig 1L: sex difference in the number of SPNs per section, for every spinal segment x SPN subtype.

Usage : python 03_additional_analyses/Fig1L_sex_difference_heatmap.py        (from the repository root)
Input : data/SPN_metadata.csv.gz
Output: results/Fig1L.pdf, results/stats_Fig1L.csv, results/SourceData_Fig1L.csv

The animal is the unit (9 males, 9 females; Ctrl, Cold and 2-DG pooled).
Per animal, segment and subtype: cells / that animal's sections of the segment that contain at least one SPN.
Tested: combinations with at least 30 cells in total and at least 3 animals of each sex (46 combinations).
Two-sided Welch's t-test; Holm correction over all tested combinations.
"""
import pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from scipy import stats

OUT = pathlib.Path("results"); OUT.mkdir(exist_ok=True)
MIN_CELLS, MIN_ANIMALS = 30, 3
SEGMENTS = ["T1-4", "T5-7", "T8-10", "T11-13", "L1-3", "L45", "L6S1", "S2-4"]
LABELS = ["T1–4", "T5–7", "T8–10", "T11–13", "L1–3", "L4, 5", "L6, S1", "S2–4"]
CLUSTERS = list(range(1, 19))
COL_M, COL_F, COL_NOT_TESTED = "#1169AB", "#B92463", "#E3E3E3"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "pdf.fonttype": 42})

# ---- cells per section, per animal
m = pd.read_csv("data/SPN_metadata.csv.gz", low_memory=False).dropna(subset=["sections"])
n_sections = m.groupby(["animal_id", "Sex", "Condition", "segments"]).sections.nunique().rename("n_sections").reset_index()
n_cells = m.groupby(["animal_id", "segments", "SPN_subtype"]).size().rename("n_cells").reset_index()
per = n_sections.merge(pd.DataFrame({"SPN_subtype": CLUSTERS}), how="cross").merge(n_cells, how="left").fillna({"n_cells": 0})
per["cells_per_section"] = per.n_cells / per.n_sections
per = per.rename(columns={"segments": "segment", "SPN_subtype": "cluster"})
per.to_csv(OUT / "SourceData_Fig1L.csv", index=False)

# ---- tests
def holm(p):
    p = np.asarray(p); order = np.argsort(p); n = len(p); adjusted = np.empty(n)
    adjusted[order] = np.minimum(1, np.maximum.accumulate((n - np.arange(n)) * p[order]))
    return adjusted

rows = []
for (segment, cluster), g in per.groupby(["segment", "cluster"]):
    male, female = (g[g.Sex == s].cells_per_section.values for s in ("Male", "Female"))
    tested = g.n_cells.sum() >= MIN_CELLS and min(len(male), len(female)) >= MIN_ANIMALS
    rows.append(dict(segment=segment, cluster=cluster, n_cells=int(g.n_cells.sum()), n_animals_M=len(male), n_animals_F=len(female),
                     mean_M=male.mean(), mean_F=female.mean(), tested=tested,
                     p=stats.ttest_ind(male, female, equal_var=False).pvalue if tested else np.nan))
res = pd.DataFrame(rows)
res.loc[res.tested, "p_holm"] = holm(res.p[res.tested])
res["segment"] = pd.Categorical(res.segment, SEGMENTS, ordered=True)
res = res.sort_values(["segment", "cluster"])
res.to_csv(OUT / "stats_Fig1L.csv", index=False)
print("tested combinations:", int(res.tested.sum()))
print(res[res.p_holm < 0.5].to_string(index=False))

# ---- heatmap: colour = -log10(adjusted p), full colour at p <= 0.001, blue = male-biased, magenta = female-biased
VMAX = 3
res["z"] = np.minimum(-np.log10(res.p_holm), VMAX) * np.sign(res.mean_M - res.mean_F)
Z = res.pivot(index="segment", columns="cluster", values="z").reindex(index=SEGMENTS, columns=CLUSTERS).values
cmap = LinearSegmentedColormap.from_list("sex", [COL_F, "#FFFFFF", COL_M]); cmap.set_bad(COL_NOT_TESTED)
fig, ax = plt.subplots(figsize=(7, 4))
im = ax.pcolormesh(np.arange(19) + 0.5, np.arange(9) - 0.5, np.ma.masked_invalid(Z), cmap=cmap, vmin=-VMAX, vmax=VMAX,
                   edgecolors="white", linewidth=1)
ax.set(xticks=CLUSTERS, yticks=range(8), yticklabels=LABELS, ylim=(7.5, -0.5), xlabel="SPN subtype")
ax.tick_params(length=0)
for side in ax.spines.values(): side.set_visible(False)
ticks = np.log10([0.001, 0.01, 0.05]).tolist() + [0] + (-np.log10([0.05, 0.01, 0.001])).tolist()
bar = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.05, pad=0.16, ticks=ticks)
bar.ax.set_xticklabels(["0.001", "0.01", "0.05", "1", "0.05", "0.01", "0.001"], rotation=45, ha="right")
bar.set_label("Female-biased  -  Holm-adjusted p  -  Male-biased  (grey: not tested)")
fig.savefig(OUT / "Fig1L.pdf", bbox_inches="tight")
