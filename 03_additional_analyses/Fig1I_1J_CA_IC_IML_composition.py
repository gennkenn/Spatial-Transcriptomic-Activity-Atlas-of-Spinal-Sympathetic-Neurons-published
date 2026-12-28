"""Fig 1I: share of CA / IC / IML cells in each SPN subtype.  Fig 1J: the same for clusters 4 and 7, by spinal segment.

Usage : python 03_additional_analyses/Fig1I_1J_CA_IC_IML_composition.py        (from the repository root)
Input : data/SPN_metadata.csv.gz (column "region"; how it was made: IML_IC_CA_assignment.py)
Output: results/Fig1I.pdf, results/Fig1J.pdf, results/SourceData_Fig1I.csv, results/SourceData_Fig1J.csv
"""
import pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

OUT = pathlib.Path("results"); OUT.mkdir(exist_ok=True)
REGIONS = ["CA", "IC", "IML"]
COLOR = {"CA": "#595959", "IC": "#969696", "IML": "#DEDEDE"}
SEGMENTS = ["T1-4", "T5-7", "T8-10", "T11-13", "L1-3"]
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                     "font.size": 10, "pdf.fonttype": 42, "axes.spines.right": False, "axes.spines.top": False})

d = pd.read_csv("data/SPN_metadata.csv.gz", low_memory=False).dropna(subset=["region"])

def composition(rows):
    n = rows.reindex(columns=REGIONS, fill_value=0)
    pct = n.div(n.sum(axis=1), axis=0) * 100
    return pct, pct.add_suffix("_pct").join(n.add_suffix("_n")).assign(n=n.sum(axis=1))

# ---- Fig 1I
pct, source = composition(pd.crosstab(d.SPN_subtype, d.region))
source.round(3).to_csv(OUT / "SourceData_Fig1I.csv")
fig, ax = plt.subplots(figsize=(3, 4.8))
left = 0
for r in REGIONS:
    ax.barh(pct.index, pct[r], left=left, height=0.8, color=COLOR[r], label=r)
    left = left + pct[r]
ax.set(ylim=(18.6, 0.4), yticks=range(1, 19), xlim=(0, 100), xticks=[0, 50, 100], xlabel="% of SPNs")
ax.xaxis.tick_top(); ax.xaxis.set_label_position("top")
ax.spines["top"].set_visible(True); ax.spines["bottom"].set_visible(False)
ax.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.01), frameon=False, handlelength=1)
fig.savefig(OUT / "Fig1I.pdf", bbox_inches="tight")

# ---- Fig 1J
tables = {}
fig, axes = plt.subplots(2, 1, figsize=(3, 4.8), sharex=True)
for ax, cluster in zip(axes, [4, 7]):
    sub = d[(d.SPN_subtype == cluster) & d.segments.isin(SEGMENTS)]
    pct, tables[cluster] = composition(pd.crosstab(sub.segments, sub.region).reindex(SEGMENTS))
    bottom = 0
    for r in REGIONS:
        ax.bar(range(5), pct[r], bottom=bottom, width=0.62, color=COLOR[r])
        bottom = bottom + pct[r]
    for i, n in enumerate(tables[cluster].n):
        ax.text(i, 101, int(n), ha="center", va="bottom")
    ax.set(ylim=(0, 100), yticks=[0, 50, 100], ylabel=f"% of cluster {cluster}")
axes[1].set_xticks(range(5), [s.replace("-", "–") for s in SEGMENTS], rotation=45, ha="right")
fig.savefig(OUT / "Fig1J.pdf", bbox_inches="tight")
table = pd.concat(tables, names=["cluster", "segment"])
table.round(3).to_csv(OUT / "SourceData_Fig1J.csv")
print(source.round(1).to_string()); print(table.round(1).to_string())
