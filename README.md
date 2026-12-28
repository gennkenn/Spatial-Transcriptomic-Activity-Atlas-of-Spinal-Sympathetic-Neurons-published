# Spatial transcriptomic activity atlas of spinal sympathetic neurons

Analysis code for Yamada, Sato et al., "Stressor-Selective Sympathetic Preganglionic Modules for Organ-Biased Control" (revised version).
The code covers the spatial transcriptomics (Xenium) and snRNA-seq panels: Figures 1, 2, S1 and S2.
Figure letters follow the revised manuscript. `CHANGES.md` lists what differs from the code of the first submission.

## Data

| Data | Where |
|---|---|
| Xenium output of 18 mice, central canal positions, custom probe panel | GEO [GSE336196](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE336196) |
| snRNA-seq, Blum et al. 2021 (re-analysed for Fig S1A, B) | GEO [GSE161621](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161621) |
| Published clusters of Blum et al. 2021 (Fig S1H) | `visceralmns.h5ad` from https://www.spinalcordatlas.org |
| snRNA-seq and annotations, Alkaslasi et al. 2021 (Fig S1H) | GEO [GSE167597](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167597) |
| Per-cell tables of the 6,456 SPNs and small result tables | `data/` in this repository |

`data/SPN_metadata.csv.gz` has one row per SPN: animal, sex, condition, section, segment, SPN subtype (1-18), rostrocaudal pattern, distance to the central canal, region (IML / IC / CA), normalised and raw *Fos*, and IEG score.
Most panels added in the revision need only this table, so they can be redrawn without the Xenium files.

## Which script makes which panel

| Panel | Script |
|---|---|
| 1B, 1D, 1E, 1F | `02_xenium/08_figures_Fig1_Fig2_FigS1_FigS2.R` (1B left: `02_xenium/01_load_and_cluster.R`) |
| 1G, 1H | `02_xenium/06_distance_to_central_canal_Fig1G_1H.R` |
| 1I, 1J | `03_additional_analyses/IML_IC_CA_assignment.py`, then `Fig1I_1J_CA_IC_IML_composition.py` |
| 1L, then 1K and 1M | `03_additional_analyses/Fig1L_sex_difference_heatmap.py`, then `Fig1K_1M_SPN_per_section.R` |
| 2C, 2D, 2E, 2G, 2H | `02_xenium/08_...R`; statistics of 2E and 2H: `02_xenium/09_statistics_Fig2E_2H_S2E.Rmd` |
| 2F | `03_additional_analyses/Fig2F_perAnimal_activated_fraction.R` |
| S1A, S1B | `01_snRNAseq_reference/Blum2021_reanalysis_FigS1A_S1B.R` |
| S1C, S1D, S1E, S1J | `02_xenium/08_...R` (S1E needs `07_RCTD_FigS1E_S1F.Rmd` first) |
| S1F | `02_xenium/07_RCTD_FigS1E_S1F.Rmd` |
| S1G | `03_additional_analyses/FigS1G_1_...R`, `FigS1G_2_...R` |
| S1H | `03_additional_analyses/FigS1H_1_...py`, `_2_...R`, `_3_...py`, `_4_...R` |
| S1I | `03_additional_analyses/FigS1I_kmeans_rostrocaudal.R` |
| S2A, S2C | `03_additional_analyses/FigS2AC_1_...py`, `FigS2AC_2_volcano.R` |
| S2B, S2D, S2G | `02_xenium/08_...R` |
| S2E | `02_xenium/08_...R`; statistics: `02_xenium/09_...Rmd` |
| S2F | `03_additional_analyses/FigS2F_1_...R`, `FigS2F_2_heatmap.R` |
| S2H | `03_additional_analyses/FigS2H_cFos_composition_by_segment.R` |

1A, 1C, 2A and 2B are schemes and images without code. Final panels were arranged and labelled by hand in a drawing program, so colours, order and labels can differ from the script output.

## How to run

Run everything from the top folder of the repository.

* **Panels from `data/` only** (1I-1M, 2F, S1G, S1H, S1I, S2A, S2C, S2F, S2H):
  `python 03_additional_analyses/<script>.py` or `Rscript 03_additional_analyses/<script>.R`. Output goes to `results/`. For S1G and S1H this means the last step only.
  Use a UTF-8 locale.
* **From the raw data**: run `01_snRNAseq_reference/`, then the scripts of `02_xenium/` in the order of their numbers, in one R session.
  Set the paths of the Xenium folders in `01_load_and_cluster.R`. The scripts expect the original Xenium output folders; section outlines (step 02) are read from `Xenium_SC/ROI_geojson/`.
  Clustering is not bit-identical between computers or package versions. Cluster numbers written in the scripts belong to the original run; `04_final_clustering_and_annotation.R` compares the result with `data/SPN_metadata.csv.gz`.

## Software

| | Version |
|---|---|
| Xenium Onboard Analysis | 3.2.0.7 (male Ctrl and Cold), 3.3.1.1 (other groups) |
| R | 4.3 or later |
| Seurat | 5.3.0 |
| spacexr (RCTD) | 2.2.1 |
| ggplot2 | 3.5.0 or later |
| Python | 3.10 or later, packages in `requirements.txt` |
| PyDESeq2 | 0.5.4 |

Other R packages: cluster, cowplot, data.table, dplyr, geojsonsf, ggalluvial, ggrepel, openxlsx, patchwork, purrr, ragg, scCustomize, sf, stringi, svglite, systemfonts, tibble, tidyr.
