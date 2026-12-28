# 10  Export the tables in data/ (also deposited in GEO) from the annotated SPN object
#     The IML/IC/CA column ("region") of data/SPN_metadata.csv.gz is added by 03_additional_analyses/IML_IC_CA_assignment.py.
# Run after 04, 06 and 07.

library(Seurat)

obj <- readRDS("merged.obj_SPN_woQIHLPS_afterQC3.rds")
dir.create("export", showWarnings = FALSE)
write_gz <- function(x, name) write.csv(x, gzfile(file.path("export", name)))

obj <- JoinLayers(obj, assay = "Xenium")
write_gz(as.matrix(GetAssayData(obj, assay = "Xenium", layer = "counts")), "SPN_xenium_counts.csv.gz")
write_gz(as.matrix(GetAssayData(obj, assay = "SCT", layer = "data")), "SPN_sct_data.csv.gz")

meta <- obj@meta.data
meta$animal_id <- ifelse(is.na(meta$sections), NA, paste0(meta$ConditionSex, "_", sub("_.*", "", meta$sections)))
meta$Fos_SCT <- GetAssayData(obj, assay = "SCT", layer = "data")["Fos", rownames(meta)]
meta$Fos_raw <- GetAssayData(obj, assay = "Xenium", layer = "counts")["Fos", rownames(meta)]
write_gz(meta[, c("orig.ident", "Condition", "Sex", "ConditionSex", "animal_id", "segments", "sections", "distance",
                  "seurat_clusters", "SPN_subtype", "population", "predicted.celltype", "nCount_Xenium", "nFeature_Xenium",
                  "Fos_SCT", "Fos_raw", "IEG_score1")], "SPN_metadata.csv.gz")

centroids <- do.call(rbind, lapply(names(obj@images), function(f) {
  b <- obj@images[[f]]@boundaries[["centroids"]]
  data.frame(b@coords, row.names = b@cells)
}))
write_gz(centroids, "SPN_centroids_um.csv.gz")
