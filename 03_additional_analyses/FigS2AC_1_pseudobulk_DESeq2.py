"""Fig S2A and S2C, step 1: animal-level (pseudobulk) differential expression with PyDESeq2.

Usage : python 03_additional_analyses/FigS2AC_1_pseudobulk_DESeq2.py        (from the repository root)
Input : data/SPN_xenium_counts.csv.gz (raw transcript counts, genes x cells), data/SPN_metadata.csv.gz
Output: results/FigS2AC_pseudobulk_DESeq2.csv.gz (the version used in the paper: data/FigS2AC_pseudobulk_DESeq2.csv.gz, PyDESeq2 0.5.4)

Counts are summed per animal, over all SPNs and within clusters 6, 7 and 8. Cells without an animal ID are left out.
Animals with fewer than 10 cells of a cluster are not used; each group needs at least 4 animals.
Design ~ Sex + Condition; Cold vs Ctrl and 2-DG vs Ctrl; adjusted p = Benjamini-Hochberg (DESeq2 default).
"""
import pathlib
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

OUT = pathlib.Path("results"); OUT.mkdir(exist_ok=True)
MIN_CELLS, MIN_ANIMALS = 10, 4
inference = DefaultInference(n_cpus=1)

meta = pd.read_csv("data/SPN_metadata.csv.gz", index_col="cell", low_memory=False).dropna(subset=["animal_id"])
counts = pd.read_csv("data/SPN_xenium_counts.csv.gz", index_col=0)[meta.index]
animals = meta.groupby("animal_id")[["Condition", "Sex"]].first()

def compare(cells, group, stressor):
    pb = counts[cells].T.groupby(meta.loc[cells, "animal_id"]).sum()          # animals x genes
    n = meta.loc[cells].groupby("animal_id").size()
    info = animals.loc[n.index[n >= MIN_CELLS]]
    info = info[info.Condition.isin(["Ctrl", stressor])].copy()
    assert info.Condition.value_counts().min() >= MIN_ANIMALS and info.Sex.nunique() == 2
    info["Condition"] = pd.Categorical(info.Condition, categories=["Ctrl", stressor])
    pb = pb.loc[info.index]
    dds = DeseqDataSet(counts=pb.loc[:, pb.sum() > 0].astype(int), metadata=info, design="~Sex + Condition", inference=inference, quiet=True)
    dds.deseq2()
    test = DeseqStats(dds, contrast=["Condition", stressor, "Ctrl"], inference=inference, quiet=True)
    test.summary()
    return test.results_df.rename_axis("gene").reset_index().assign(group=group, contrast=f"{stressor} vs Ctrl")

results = []
for group in ["panSPN", 6, 7, 8]:
    cells = meta.index if group == "panSPN" else meta.index[meta.SPN_subtype == group]
    results += [compare(cells, group, s) for s in ("Cold", "2DG")]
res = pd.concat(results)
res.to_csv(OUT / "FigS2AC_pseudobulk_DESeq2.csv.gz", index=False)

paper = pd.read_csv("data/FigS2AC_pseudobulk_DESeq2.csv.gz")
both = paper.astype({"group": str}).merge(res.astype({"group": str}), on=["group", "contrast", "gene"], suffixes=("_paper", ""))
is_deg = lambda lfc, padj: (padj < 0.05) & (lfc.abs() > 0.5)
a, b = is_deg(both.log2FoldChange_paper, both.padj_paper), is_deg(both.log2FoldChange, both.padj)
print(f"{len(both)} gene x comparison rows; largest log2FC difference from the paper {(both.log2FoldChange_paper - both.log2FoldChange).abs().max():.2g}; "
      f"DEGs: paper {a.sum()}, this run {b.sum()}, shared {(a & b).sum()}")
