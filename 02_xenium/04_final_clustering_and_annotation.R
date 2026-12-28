# 04  Final SPN clustering (6,456 SPNs) and annotation: condition/sex, segment, 18 subtypes, IEG score
# Run after 03_assign_sections_segments.R.

library(Seurat)
library(ggplot2)
library(dplyr)

merged.obj_SPN_woQIHLPS_afterQC3 <- subset(merged.obj_SPN_woQIHLPS_afterQC2,idents = c(26), invert = T)
DimPlot(merged.obj_SPN_woQIHLPS_afterQC3)
merged.obj_SPN_woQIHLPS_afterQC3 <- SCTransform(merged.obj_SPN_woQIHLPS_afterQC3, assay = "Xenium")
merged.obj_SPN_woQIHLPS_afterQC3 <- RunPCA(merged.obj_SPN_woQIHLPS_afterQC3, npcs = 50, features = rownames(merged.obj_SPN_woQIHLPS_afterQC3))
merged.obj_SPN_woQIHLPS_afterQC3 <- IntegrateLayers(object = merged.obj_SPN_woQIHLPS_afterQC3, method = CCAIntegration, normalization.method = "SCT", orig.reduction = "pca", new.reduction = "integrated.dr", verbose = FALSE)
merged.obj_SPN_woQIHLPS_afterQC3 <- RunUMAP(merged.obj_SPN_woQIHLPS_afterQC3, reduction = "integrated.dr", dims = 1:50)
merged.obj_SPN_woQIHLPS_afterQC3 <- FindNeighbors(merged.obj_SPN_woQIHLPS_afterQC3, reduction = "integrated.dr", dims = 1:50)
merged.obj_SPN_woQIHLPS_afterQC3 <- FindClusters(merged.obj_SPN_woQIHLPS_afterQC3, resolution =1.2)
saveRDS(merged.obj_SPN_woQIHLPS_afterQC3,"merged.obj_SPN_woQIHLPS_afterQC3.rds")


# ---------------------------------------------------------------------------------------------
# Annotation used by every later script
# ---------------------------------------------------------------------------------------------
obj <- merged.obj_SPN_woQIHLPS_afterQC3

# Condition x sex, e.g. "CtrlM", "ColdF", "2DGM"
obj$ConditionSex <- paste0(obj$Condition, ifelse(obj$Sex == "Male", "M", "F"))

# 03_assign_sections_segments.R writes "ColdM_1_1_1"; from here on the section ID is "1_1_1"
# (animal _ segment group _ section) and the group is read from ConditionSex.
# NFKC turns a full-width digit typed in one 2DGM section ID ("3_3_\uFF13") into "3_3_3".
obj$sections <- stringi::stri_trans_nfkc(sub("^(Ctrl|Cold|2DG)[MF]_", "", obj$sections))

segment_levels_all <- c("T1-4", "T5-7", "T8-10", "T11-13", "L1-3", "L45", "L6S1", "S2-4")
obj$segments <- factor(obj$segments, levels = segment_levels_all)

# Clusters at resolution 1.2 (0-25) -> the 18 SPN subtypes of the paper.
# Subtypes are numbered from rostral to caudal; clusters with the same marker profile were merged.
# This table is read back from the metadata of the object used in the paper. Cluster numbers can change
# when the clustering is re-run, so compare with data/SPN_metadata.csv.gz (check below) before using it.
cluster_to_subtype <- c(
  "0" = 4,  "1" = 5,  "2" = 6,  "3" = 7,  "4" = 8,  "5" = 9,  "6" = 5,  "7" = 10, "8" = 6,
  "9" = 1,  "10" = 6, "11" = 2, "12" = 12, "13" = 7, "14" = 15, "15" = 18, "16" = 7, "17" = 17,
  "18" = 11, "19" = 2, "20" = 13, "21" = 3, "22" = 14, "23" = 16, "24" = 8, "25" = 9
)
obj$SPN_subtype <- factor(unname(cluster_to_subtype[as.character(obj$seurat_clusters)]), levels = 1:18)

# Four rostrocaudal patterns (Fig 1E, 1F); k-means gives the same groups (Fig S1I, 03_additional_analyses)
obj$population <- cut(as.integer(as.character(obj$SPN_subtype)), breaks = c(0, 3, 11, 15, 18),
                      labels = c("UpperThoracic", "Broad", "Lumbar", "Sacral"))
Idents(obj) <- "SPN_subtype"

# Check against the published per-cell table
published <- read.csv(gzfile("data/SPN_metadata.csv.gz"), row.names = 1)
common <- intersect(colnames(obj), rownames(published))
message(length(common), " of ", nrow(published), " published SPNs found; subtype agrees in ",
        sum(as.character(obj$SPN_subtype[common]) == published[common, "SPN_subtype"]))

# IEG module score (Fig 2E-G, Fig S2B, S2E-G)
DefaultAssay(obj) <- "SCT"
obj <- AddModuleScore(obj, features = list(c("Fos", "Fosb", "Npas4", "Nr4a1", "Egr1")),
                      name = "IEG_score", ctrl = 5)

merged.obj_SPN_woQIHLPS_afterQC3 <- obj
saveRDS(merged.obj_SPN_woQIHLPS_afterQC3, "merged.obj_SPN_woQIHLPS_afterQC3.rds")
