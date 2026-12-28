"""Fig S1H, step 3: % of cells per published cluster (RCTD) and Spearman correlation of the cluster means.

Usage : python 03_additional_analyses/FigS1H_3_summarise.py        (from the repository root, after steps 1 and 2)
Input : rctd_in/, rctd_out/, data/SPN_metadata.csv.gz, data/SPN_sct_data.csv.gz
Output: results/FigS1H_STx18_vs_published.csv (the version used in the paper: data/FigS1H_STx18_vs_published.csv)

Correlation: cluster means (Xenium: SCT data; references: log1p of counts per 10,000), z-scored per gene across the clusters of
each data set, over the panel genes that are present and variable in all three data sets (324 genes).
"""
import pathlib
import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp
from scipy.stats import spearmanr

OUT = pathlib.Path("results"); OUT.mkdir(exist_ok=True)
subtype = pd.read_csv("data/SPN_metadata.csv.gz", index_col="cell", low_memory=False).SPN_subtype
means = {"STx": pd.read_csv("data/SPN_sct_data.csv.gz", index_col=0).T.groupby(subtype).mean().T}
types = {"blum": [f"B{i}" for i in range(16)], "alk": [f"V{i}" for i in range(1, 11)]}
for tag in types:
    genes = pd.read_csv(f"rctd_in/{tag}_genes.txt", header=None)[0]
    label = pd.read_csv(f"rctd_in/{tag}_cells.csv").label
    m = sp.csr_matrix(sio.mmread(f"rctd_in/{tag}_counts.mtx"))
    total = np.asarray(m.sum(axis=0)).ravel()
    use = genes.isin(means["STx"].index) & ~genes.duplicated()
    norm = pd.DataFrame(np.log1p(m[use.values].toarray() / total * 1e4), index=genes[use])
    means[tag] = norm.T.groupby(label.values).mean().T[types[tag]]

shared = [g for g in means["STx"].index if all(g in d.index and d.loc[g].std() > 0 for d in means.values())]
print("genes in the correlation:", len(shared))
z = {k: d.loc[shared].sub(d.loc[shared].mean(axis=1), axis=0).div(d.loc[shared].std(axis=1, ddof=0), axis=0) for k, d in means.items()}

rows = []
for tag, name in (("blum", "Blum"), ("alk", "Alkaslasi")):
    first = pd.read_csv(f"rctd_out/{tag}_results_df.csv", index_col=0).first_type
    n = pd.crosstab(subtype[first.index], first).reindex(columns=types[tag], fill_value=0)
    pct = n.div(n.sum(axis=1), axis=0) * 100
    rho = pd.DataFrame({c: [spearmanr(z["STx"][s], z[tag][c])[0] for s in n.index] for c in types[tag]}, index=n.index)
    order = sorted(types[tag], key=lambda c: (pct[c].values.argmax(), -pct[c].max()))      # diagonal order of the columns
    for s in n.index:
        for k, c in enumerate(order, 1):
            rows.append(dict(reference=name, STx_subtype=s, cluster=c, col_order=k, n_cells=n.loc[s, c],
                             n_cells_subtype_classified=n.loc[s].sum(), pct=round(pct.loc[s, c], 3),
                             spearman_rho=round(rho.loc[s, c], 3), is_rho_top=rho.loc[s].idxmax() == c))
new = pd.DataFrame(rows)
new.to_csv(OUT / "FigS1H_STx18_vs_published.csv", index=False)

both = pd.read_csv("data/FigS1H_STx18_vs_published.csv").merge(new, on=["reference", "STx_subtype", "cluster"], suffixes=("_paper", ""))
print("largest difference from the paper: % of cells", (both.pct_paper - both.pct).abs().max(),
      " rho", (both.spearman_rho_paper - both.spearman_rho).abs().max(),
      " black frames that differ:", int((both.is_rho_top_paper != both.is_rho_top).sum()))
