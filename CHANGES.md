# Changes from the code of the first submission

This repository started as a copy of
https://github.com/gennkenn/Spatial-Transcriptomic-Activity-Atlas-of-Spinal-Sympathetic-Neurons.

## Files

| First submission | Now |
|---|---|
| `2021Blumetal_reanalysis_forXeniumProbe.R` | `01_snRNAseq_reference/Blum2021_reanalysis_FigS1A_S1B.R`, `export_reference.R` |
| `20260620_Xenium_SpinalCord.R` | `02_xenium/01_load_and_cluster.R`, `04_final_clustering_and_annotation.R`, `08_figures_Fig1_Fig2_FigS1_FigS2.R` |
| `20260525_Fig1fhi_Step0_...R` | `02_xenium/02_load_section_polygons.R` |
| `20260525_Fig1fhi_Step1_...R` | `02_xenium/03_assign_sections_segments.R` |
| `20260616_Fig1hi_Step2_...R` | `02_xenium/05_load_central_canal_points.R` |
| `200260616_Fig1hi_Step3_...R` | `02_xenium/06_distance_to_central_canal_Fig1G_1H.R` |
| `2025111_RCTD_EDFig1f.Rmd` | `02_xenium/07_RCTD_FigS1E_S1F.Rmd` |
| `StatisticalTest.Rmd` | `02_xenium/09_statistics_Fig2E_2H_S2E.Rmd` |

## Figure numbers

| Label in the old code | Panel now | | Label in the old code | Panel now |
|---|---|---|---|---|
| Fig1c | 1B | | ED Fig1c | S1C |
| Fig1e | 1D | | ED Fig1d | S1D |
| Fig1f | 1E | | ED Fig1e | S1E |
| Fig1g | 1F | | ED Fig1f | S1F |
| Fig1h, Fig1i | 1G, 1H | | ED Fig1g | S1I |
| Fig1j (UMAP by sex) | removed | | ED Fig1h | S1J |
| Fig1k (cell-level test) | replaced by 1K-1M | | EDFig2a (cell-level volcano) | replaced by S2A |
| Fig2b | 2C | | EDFig2b | S2B |
| Fig2c | 2D | | EDFig2c (cell-level volcano) | replaced by S2C |
| Fig2d | 2E | | ED Fig2d | S2D |
| Fig2e | S2E | | EDFig2e | S2G |
| Fig2f | 2G | | EDFig2f (cluster 6 fraction) | removed |
| Fig2g | 2H | | EDFig1a, EDFig1b | S1A, S1B |

New in the revision: 1I, 1J, 1K, 1L, 1M, 2F, S1G, S1H, S2A and S2C (animal-level), S2F, S2G (c-Fos half), S2H.

## Corrections in the copied code

* `01`: the merge of the cholinergic neurons left out the Cold males; Cold males are now in the call, as in the object used for the paper.
* `03`/`04`: section IDs are written with the group name and read without it; the missing conversion step was added. One section ID with a full-width digit is normalised.
* `04`: the step that names the 18 SPN subtypes, the four rostrocaudal patterns and the sex x condition groups was missing; it was added from the metadata of the object used for the paper. The IEG score is now calculated before it is used.
* `05`: the central canal files of the third male control animal are read correctly with both the first and the corrected GEO file.
* `07`: the Sankey plot used an object that did not exist (`links`).
* `08`: segments are looked up by name instead of by position; the 5% rule for grey tiles in 2G and S2G was added.
* `09`: Fig S2E uses Holm's correction, as stated in the legend (it was Bonferroni; no significance call changes).
* snRNA-seq: SPN clustering resolution is 1.0, as in the Methods and in the command log of the object used for the paper (the file said 0.9); label `ns7` is `sn7`; undefined object names were corrected.
* Unused packages (including EnhancedVolcano) and duplicated code were removed.
