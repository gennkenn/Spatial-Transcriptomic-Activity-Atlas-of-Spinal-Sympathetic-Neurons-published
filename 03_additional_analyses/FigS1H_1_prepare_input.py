"""Fig S1H, step 1: write the two published references and the Xenium counts in the format read by step 2.

Usage : python 03_additional_analyses/FigS1H_1_prepare_input.py        (from the repository root)
Input : external/visceralmns.h5ad                                   Blum et al. 2021, http://spinalcordatlas.org (16 clusters, 0-15)
        external/GSE167597_allMN_countsmatrix.csv.gz                Alkaslasi et al. 2021, GEO GSE167597
        external/GSE167597_all_AlkaslasiPiccus_annotations.csv.gz   (visceral motor neuron types V1-V10)
        data/SPN_xenium_counts.csv.gz
Output: rctd_in/
"""
import pathlib
import anndata
import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp

OUT = pathlib.Path("rctd_in"); OUT.mkdir(exist_ok=True)

# ---- Blum et al.: X is log1p(counts per 10,000); the raw counts are recovered with the total count of each cell
A = anndata.read_h5ad("external/visceralmns.h5ad")
counts = sp.csr_matrix(A.X, dtype=float).copy()
counts.data = np.expm1(counts.data)
counts = (sp.diags(A.obs["nCount_RNA"].astype(float).values / 1e4) @ counts).tocsr()
assert np.abs(counts.data - np.round(counts.data)).max() < 0.05, "recovered counts are not whole numbers"
counts.data = np.round(counts.data)
sio.mmwrite(OUT / "blum_counts.mtx", sp.csc_matrix(counts.T).astype(np.int32))
pd.Series(A.var_names).to_csv(OUT / "blum_genes.txt", index=False, header=False)
pd.DataFrame({"cell": A.obs_names, "label": "B" + A.obs["seurat_clusters"].astype(str).values}).to_csv(OUT / "blum_cells.csv", index=False)

# ---- Alkaslasi et al.
ann = pd.read_csv("external/GSE167597_all_AlkaslasiPiccus_annotations.csv.gz")
ann = ann[ann.newnames.astype(str).str.match(r"^V\d+$")].set_index("barcodes")
alk = pd.read_csv("external/GSE167597_allMN_countsmatrix.csv.gz", index_col=0)[ann.index]
sio.mmwrite(OUT / "alk_counts.mtx", sp.csc_matrix(alk.values.astype(np.int32)))
pd.Series(alk.index).to_csv(OUT / "alk_genes.txt", index=False, header=False)
pd.DataFrame({"cell": ann.index, "label": ann.newnames.values}).to_csv(OUT / "alk_cells.csv", index=False)
print("Blum", A.shape, " Alkaslasi", alk.shape)
