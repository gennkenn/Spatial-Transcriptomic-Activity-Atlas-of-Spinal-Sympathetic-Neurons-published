"""Assign every SPN to IML, IC or CA (used for Fig 1I and 1J).

Usage : python 03_additional_analyses/IML_IC_CA_assignment.py        (from the repository root)
Input : data/SPN_metadata.csv.gz, data/SPN_centroids_um.csv.gz, data/IML_IC_CA_corrections.csv
Output: results/SPN_IML_IC_CA.csv.gz

1. Central canal of a section: point whose distances to the SPNs equal the measured distances (least squares; sections with >= 4 SPNs).
2. Mediolateral axis of a section: first principal axis of the SPN positions about the canal.
3. |ML| = distance from the canal along that axis. Segment reference = mean |ML| of the SPNs above the segment median.
4. CA: |ML| < 0.25 x reference; IC: < 0.65 x reference; IML: the rest.
5. The result was checked by eye on the section images in Xenium Explorer. IML_IC_CA_corrections.csv lists the cells that were
   changed there, and the cells of small sections, which were assigned from their distance to the canal and then checked.
"""
import pathlib
import numpy as np
import pandas as pd

CA_CUT, IC_CUT, MIN_CELLS_SECTION, MIN_CELLS_SEGMENT = 0.25, 0.65, 4, 40
OUT = pathlib.Path("results"); OUT.mkdir(exist_ok=True)

meta = pd.read_csv("data/SPN_metadata.csv.gz", index_col="cell", low_memory=False)
xy = pd.read_csv("data/SPN_centroids_um.csv.gz", index_col="cell")
d = meta.join(xy, how="inner").dropna(subset=["sections", "distance"])
d["section_id"] = d.ConditionSex + "_" + d.sections

parts = []
for _, g in d.groupby("section_id"):
    if len(g) < MIN_CELLS_SECTION:
        continue
    x, y, r = g.x.values, g.y.values, g.distance.values
    cx, cy, _ = np.linalg.lstsq(np.c_[-2 * x, -2 * y, np.ones(len(x))], r**2 - x**2 - y**2, rcond=None)[0]
    P = np.c_[x - cx, y - cy]
    axis = np.linalg.eigh(P.T @ P / len(P))[1][:, -1]
    parts.append(pd.Series(np.abs(P @ axis), index=g.index))
d["abs_ml"] = pd.concat(parts)

ref = (d.dropna(subset=["abs_ml"]).groupby("segments").abs_ml
        .apply(lambda v: v[v > v.median()].mean() if len(v) >= MIN_CELLS_SEGMENT else np.nan))
print("segment reference (um):", ref.round(0).to_dict())

ratio = d.abs_ml / d.segments.map(ref)
auto = pd.Series(np.select([ratio < CA_CUT, ratio < IC_CUT, ratio.notna()], ["CA", "IC", "IML"], default=""), index=d.index)
out = pd.DataFrame(index=meta.index)
out["abs_ml_um"] = d.abs_ml
out["region_rule"] = auto.where(auto != "")
fix = pd.read_csv("data/IML_IC_CA_corrections.csv", index_col="cell").region_manual
out["region"] = fix.reindex(out.index).fillna(out.region_rule)
out.to_csv(OUT / "SPN_IML_IC_CA.csv.gz")
print("by the rule :", out.region_rule.value_counts(dropna=False).to_dict())
print("final       :", out.region.value_counts(dropna=False).to_dict())
print("cells that differ from the published table (data/SPN_metadata.csv.gz):",
      int((out.region.fillna("") != meta.region.fillna("")).sum()))
