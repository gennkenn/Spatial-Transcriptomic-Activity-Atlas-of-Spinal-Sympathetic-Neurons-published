# 01  Load the 10 Xenium output bundles, cluster each sex x condition, and extract SPNs (QC rounds 1-2)
#
# Next: 02_load_section_polygons.R -> 03_assign_sections_segments.R -> 04_final_clustering_and_annotation.R
# Cluster numbers passed to subset(idents = ...) were read from the QC violin plots of the original run.
# If a re-run numbers the clusters differently, choose them again from those plots.
# Object names ending in "_woQIHLPS" are the names used in the original analysis; they hold the 18 mice of the paper.

library(Seurat)
library(future)
library(ggplot2)
library(dplyr)
library(patchwork)
library(data.table)
plan("multisession", workers = 8)
options(future.globals.maxSize = 256 * 1024^3)

## Redefine ReadXenium()→for 5K panel
ReadXenium <- function (data.dir, outs = c("matrix", "microns"), type = "centroids", 
                        mols.qv.threshold = 20) 
{
  type <- match.arg(arg = type, choices = c("centroids", "segmentations"), 
                    several.ok = TRUE)
  outs <- match.arg(arg = outs, choices = c("matrix", "microns"), 
                    several.ok = TRUE)
  outs <- c(outs, type)
  has_dt <- requireNamespace("data.table", quietly = TRUE) && 
    requireNamespace("R.utils", quietly = TRUE)
  data <- sapply(outs, function(otype) {
    switch(EXPR = otype, matrix = {
      matrix <- suppressWarnings(Read10X(data.dir = file.path(data.dir, 
                                                              "cell_feature_matrix/")))
      matrix
    }, centroids = {
      if (has_dt) {
        cell_info <- as.data.frame(data.table::fread(file.path(data.dir, 
                                                               "cells.csv.gz")))
      } else {
        cell_info <- read.csv(file.path(data.dir, "cells.csv.gz"))
      }
      cell_centroid_df <- data.frame(x = cell_info$x_centroid, 
                                     y = cell_info$y_centroid, cell = cell_info$cell_id, 
                                     stringsAsFactors = FALSE)
      cell_centroid_df
    }, segmentations = {
      if (has_dt) {
        cell_boundaries_df <- as.data.frame(data.table::fread(file.path(data.dir, 
                                                                        "cell_boundaries.csv.gz")))
      } else {
        cell_boundaries_df <- read.csv(file.path(data.dir, 
                                                 "cell_boundaries.csv.gz"), stringsAsFactors = FALSE)
      }
      names(cell_boundaries_df) <- c("cell", "x", "y")
      cell_boundaries_df
    }, microns = {
      
      transcripts <- arrow::read_parquet(file.path(data.dir, "transcripts.parquet"))
      transcripts <- subset(transcripts, qv >= mols.qv.threshold)
      
      df <- data.frame(x = transcripts$x_location, y = transcripts$y_location, 
                       gene = transcripts$feature_name, stringsAsFactors = FALSE)
      df
    }, stop("Unknown Xenium input type: ", otype))
  }, USE.NAMES = TRUE)
  return(data)
}


## Load Xenium Data
data.ctrl1 <- ReadXenium(data.dir = "~/output-XETG00312__0043214__XP009_R03_Ctrl_1__20250319__064312", outs = c("matrix", "microns"), type = c("centroids", "segmentations"))
data.ctrl2 <- ReadXenium(data.dir = "~/output-XETG00312__0043214__XP009_R01_Ctrl_2__20250319__064312", outs = c("matrix", "microns"), type = c("centroids", "segmentations"))
data.ctrl3 <- ReadXenium(data.dir = "~/output-XETG00312__0043214__XP009_R02_Ctrl_3__20250319__064312", outs = c("matrix", "microns"), type = c("centroids", "segmentations"))
data.cold1<- ReadXenium(data.dir = "~/output-XETG00312__0043206__XP009_L01_Cold_1__20250319__064312", outs = c("matrix", "microns"), type = c("centroids", "segmentations"))
data.cold2<- ReadXenium(data.dir = "~/output-XETG00312__0043206__XP009_L02_Cold_2__20250319__064312", outs = c("matrix", "microns"), type = c("centroids", "segmentations"))
data.cold3 <- ReadXenium(data.dir = "~/output-XETG00312__0043206__XP009_L03_Cold_3__20250319__064312", outs = c("matrix", "microns"), type = c("centroids", "segmentations"))
data.coldF <-ReadXenium(data.dir = "~/output-XETG00312__0094296__XP015_R01_female_cold__20260220__080935", outs = c("matrix", "microns"), type = c("centroids", "segmentations"))
data.ctrlF <-ReadXenium(data.dir = "~/output-XETG00312__0094293__XP015_L01_female_RT__20260220__080935", outs = c("matrix", "microns"), type = c("centroids", "segmentations"))
data.2DGF <- ReadXenium(data.dir="~/output-XETG00312__0094756__XP016_L01_2DG_female__20260424__073501", outs = c("matrix", "microns"), type = c("centroids", "segmentations"))
data.2DGM <- ReadXenium(data.dir="~/output-XETG00312__0094768__XP016_R01_2DG_male__20260424__073502", outs = c("matrix", "microns"), type = c("centroids", "segmentations"))


# 
segmentations.data.ctrl1 <- list(
  centroids = CreateCentroids(data.ctrl1$centroids),
  segmentation = CreateSegmentation(data.ctrl1$segmentations))
coords.ctrl1 <- CreateFOV(
  coords = segmentations.data.ctrl1, 
  type = c("segmentation", "centroids"), 
  molecules = data.ctrl1$microns, 
  assay = "Xenium")
xenium.obj.ctrl1 <- CreateSeuratObject(
  counts = data.ctrl1$matrix[["Gene Expression"]], 
  assay = "Xenium", project = "Ctrl1")
xenium.obj.ctrl1[["BlankCodeword"]] <- CreateAssayObject(counts = data.ctrl1$matrix[["Unassigned Codeword"]])
xenium.obj.ctrl1[["ControlCodeword"]] <- CreateAssayObject(counts = data.ctrl1$matrix[["Negative Control Codeword"]])
xenium.obj.ctrl1[["ControlProbe"]] <- CreateAssayObject(counts = data.ctrl1$matrix[["Negative Control Probe"]])
xenium.obj.ctrl1[["fov"]] <- coords.ctrl1
xenium.obj.ctrl1$Condition <- 'Ctrl'

xenium.obj.ctrl1 <- subset(xenium.obj.ctrl1, subset = nCount_Xenium > 0)

print(xenium.obj.ctrl1)

# 
segmentations.data.ctrl2 <- list(
  centroids = CreateCentroids(data.ctrl2$centroids),
  segmentation = CreateSegmentation(data.ctrl2$segmentations))
coords.ctrl2 <- CreateFOV(
  coords = segmentations.data.ctrl2, 
  type = c("segmentation", "centroids"), 
  molecules = data.ctrl2$microns, 
  assay = "Xenium")
xenium.obj.ctrl2 <- CreateSeuratObject(
  counts = data.ctrl2$matrix[["Gene Expression"]], 
  assay = "Xenium", project = "Ctrl2")
xenium.obj.ctrl2[["BlankCodeword"]] <- CreateAssayObject(counts = data.ctrl2$matrix[["Unassigned Codeword"]])
xenium.obj.ctrl2[["ControlCodeword"]] <- CreateAssayObject(counts = data.ctrl2$matrix[["Negative Control Codeword"]])
xenium.obj.ctrl2[["ControlProbe"]] <- CreateAssayObject(counts = data.ctrl2$matrix[["Negative Control Probe"]])
xenium.obj.ctrl2[["fov"]] <- coords.ctrl2
xenium.obj.ctrl2$Condition <- 'Ctrl'
xenium.obj.ctrl2 <- subset(xenium.obj.ctrl2, subset = nCount_Xenium > 0)

print(xenium.obj.ctrl2)


# 
segmentations.data.ctrl3 <- list(
  centroids = CreateCentroids(data.ctrl3$centroids),
  segmentation = CreateSegmentation(data.ctrl3$segmentations))
coords.ctrl3 <- CreateFOV(
  coords = segmentations.data.ctrl3, 
  type = c("segmentation", "centroids"), 
  molecules = data.ctrl3$microns, 
  assay = "Xenium")
xenium.obj.ctrl3 <- CreateSeuratObject(
  counts = data.ctrl3$matrix[["Gene Expression"]], 
  assay = "Xenium", project = "Ctrl3")
xenium.obj.ctrl3[["BlankCodeword"]] <- CreateAssayObject(counts = data.ctrl3$matrix[["Unassigned Codeword"]])
xenium.obj.ctrl3[["ControlCodeword"]] <- CreateAssayObject(counts = data.ctrl3$matrix[["Negative Control Codeword"]])
xenium.obj.ctrl3[["ControlProbe"]] <- CreateAssayObject(counts = data.ctrl3$matrix[["Negative Control Probe"]])
xenium.obj.ctrl3[["fov"]] <- coords.ctrl3
xenium.obj.ctrl3$Condition <- 'Ctrl'
xenium.obj.ctrl3 <- subset(xenium.obj.ctrl3, subset = nCount_Xenium > 0)

print(xenium.obj.ctrl3)


# 
segmentations.data.cold1 <- list(
  centroids = CreateCentroids(data.cold1$centroids),
  segmentation = CreateSegmentation(data.cold1$segmentations))
coords.cold1 <- CreateFOV(
  coords = segmentations.data.cold1, 
  type = c("segmentation", "centroids"), 
  molecules = data.cold1$microns, 
  assay = "Xenium")
xenium.obj.cold1 <- CreateSeuratObject(
  counts = data.cold1$matrix[["Gene Expression"]], 
  assay = "Xenium", project = "Cold1")
xenium.obj.cold1[["BlankCodeword"]] <- CreateAssayObject(counts = data.cold1$matrix[["Unassigned Codeword"]])
xenium.obj.cold1[["ControlCodeword"]] <- CreateAssayObject(counts = data.cold1$matrix[["Negative Control Codeword"]])
xenium.obj.cold1[["ControlProbe"]] <- CreateAssayObject(counts = data.cold1$matrix[["Negative Control Probe"]])
xenium.obj.cold1[["fov"]] <- coords.cold1
xenium.obj.cold1$Condition <- 'Cold'
xenium.obj.cold1 <- subset(xenium.obj.cold1, subset = nCount_Xenium > 0)

print(xenium.obj.cold1)

# 
segmentations.data.cold2 <- list(
  centroids = CreateCentroids(data.cold2$centroids),
  segmentation = CreateSegmentation(data.cold2$segmentations))
coords.cold2 <- CreateFOV(
  coords = segmentations.data.cold2, 
  type = c("segmentation", "centroids"), 
  molecules = data.cold2$microns, 
  assay = "Xenium")
xenium.obj.cold2 <- CreateSeuratObject(
  counts = data.cold2$matrix[["Gene Expression"]], 
  assay = "Xenium", project = "Cold2")
xenium.obj.cold2[["BlankCodeword"]] <- CreateAssayObject(counts = data.cold2$matrix[["Unassigned Codeword"]])
xenium.obj.cold2[["ControlCodeword"]] <- CreateAssayObject(counts = data.cold2$matrix[["Negative Control Codeword"]])
xenium.obj.cold2[["ControlProbe"]] <- CreateAssayObject(counts = data.cold2$matrix[["Negative Control Probe"]])
xenium.obj.cold2[["fov"]] <- coords.cold2
xenium.obj.cold2$Condition <- 'Cold'
xenium.obj.cold2 <- subset(xenium.obj.cold2, subset = nCount_Xenium > 0)

print(xenium.obj.cold2)


# 
segmentations.data.cold3 <- list(
  centroids = CreateCentroids(data.cold3$centroids),
  segmentation = CreateSegmentation(data.cold3$segmentations))
coords.cold3 <- CreateFOV(
  coords = segmentations.data.cold3, 
  type = c("segmentation", "centroids"), 
  molecules = data.cold3$microns, 
  assay = "Xenium")
xenium.obj.cold3 <- CreateSeuratObject(
  counts = data.cold3$matrix[["Gene Expression"]], 
  assay = "Xenium", project = "Cold3")
xenium.obj.cold3[["BlankCodeword"]] <- CreateAssayObject(counts = data.cold3$matrix[["Unassigned Codeword"]])
xenium.obj.cold3[["ControlCodeword"]] <- CreateAssayObject(counts = data.cold3$matrix[["Negative Control Codeword"]])
xenium.obj.cold3[["ControlProbe"]] <- CreateAssayObject(counts = data.cold3$matrix[["Negative Control Probe"]])
xenium.obj.cold3[["fov"]] <- coords.cold3
xenium.obj.cold3$Condition <- 'Cold'
xenium.obj.cold3 <- subset(xenium.obj.cold3, subset = nCount_Xenium > 0)
print(xenium.obj.cold3)


#
segmentations.data.ctrlF <- list(
  centroids = CreateCentroids(data.ctrlF$centroids),
  segmentation = CreateSegmentation(data.ctrlF$segmentations))
coords.ctrlF <- CreateFOV(
  coords = segmentations.data.ctrlF, 
  type = c("segmentation", "centroids"), 
  molecules = data.ctrlF$microns, 
  assay = "Xenium")
xenium.obj.ctrlF <- CreateSeuratObject(
  counts = data.ctrlF$matrix[["Gene Expression"]], 
  assay = "Xenium", project = "ctrlF")
xenium.obj.ctrlF[["BlankCodeword"]] <- CreateAssayObject(counts = data.ctrlF$matrix[["Unassigned Codeword"]])
xenium.obj.ctrlF[["ControlCodeword"]] <- CreateAssayObject(counts = data.ctrlF$matrix[["Negative Control Codeword"]])
xenium.obj.ctrlF[["ControlProbe"]] <- CreateAssayObject(counts = data.ctrlF$matrix[["Negative Control Probe"]])
xenium.obj.ctrlF[["fov"]] <- coords.ctrlF
xenium.obj.ctrlF$Condition <- 'Ctrl'
xenium.obj.ctrlF <- subset(xenium.obj.ctrlF, subset = nCount_Xenium > 0)
print(xenium.obj.ctrlF)


segmentations.data.coldF <- list(
  centroids = CreateCentroids(data.coldF$centroids),
  segmentation = CreateSegmentation(data.coldF$segmentations))
coords.coldF <- CreateFOV(
  coords = segmentations.data.coldF, 
  type = c("segmentation", "centroids"), 
  molecules = data.coldF$microns, 
  assay = "Xenium")
xenium.obj.coldF <- CreateSeuratObject(
  counts = data.coldF$matrix[["Gene Expression"]], 
  assay = "Xenium", project = "coldF")
xenium.obj.coldF[["BlankCodeword"]] <- CreateAssayObject(counts = data.coldF$matrix[["Unassigned Codeword"]])
xenium.obj.coldF[["ControlCodeword"]] <- CreateAssayObject(counts = data.coldF$matrix[["Negative Control Codeword"]])
xenium.obj.coldF[["ControlProbe"]] <- CreateAssayObject(counts = data.coldF$matrix[["Negative Control Probe"]])
xenium.obj.coldF[["fov"]] <- coords.coldF
xenium.obj.coldF$Condition <- 'Cold'
xenium.obj.coldF <- subset(xenium.obj.coldF, subset = nCount_Xenium > 0)
print(xenium.obj.coldF)


segmentations.data.2DGF <- list(
  centroids = CreateCentroids(data.2DGF$centroids),
  segmentation = CreateSegmentation(data.2DGF$segmentations))
coords.2DGF <- CreateFOV(
  coords = segmentations.data.2DGF, 
  type = c("segmentation", "centroids"), 
  molecules = data.2DGF$microns, 
  assay = "Xenium")
xenium.obj.2DGF <- CreateSeuratObject(
  counts = data.2DGF$matrix[["Gene Expression"]], 
  assay = "Xenium", project = "2DGF")
xenium.obj.2DGF[["BlankCodeword"]] <- CreateAssayObject(counts = data.2DGF$matrix[["Unassigned Codeword"]])
xenium.obj.2DGF[["ControlCodeword"]] <- CreateAssayObject(counts = data.2DGF$matrix[["Negative Control Codeword"]])
xenium.obj.2DGF[["ControlProbe"]] <- CreateAssayObject(counts = data.2DGF$matrix[["Negative Control Probe"]])
xenium.obj.2DGF[["fov"]] <- coords.2DGF
xenium.obj.2DGF$Condition <- '2DG'
xenium.obj.2DGF <- subset(xenium.obj.2DGF, subset = nCount_Xenium > 0)
print(xenium.obj.2DGF)


segmentations.data.2DGM <- list(
  centroids = CreateCentroids(data.2DGM$centroids),
  segmentation = CreateSegmentation(data.2DGM$segmentations))
coords.2DGM <- CreateFOV(
  coords = segmentations.data.2DGM, 
  type = c("segmentation", "centroids"), 
  molecules = data.2DGM$microns, 
  assay = "Xenium")
xenium.obj.2DGM <- CreateSeuratObject(
  counts = data.2DGM$matrix[["Gene Expression"]], 
  assay = "Xenium", project = "2DGM")
xenium.obj.2DGM[["BlankCodeword"]] <- CreateAssayObject(counts = data.2DGM$matrix[["Unassigned Codeword"]])
xenium.obj.2DGM[["ControlCodeword"]] <- CreateAssayObject(counts = data.2DGM$matrix[["Negative Control Codeword"]])
xenium.obj.2DGM[["ControlProbe"]] <- CreateAssayObject(counts = data.2DGM$matrix[["Negative Control Probe"]])
xenium.obj.2DGM[["fov"]] <- coords.2DGM
xenium.obj.2DGM$Condition <- '2DG'
xenium.obj.2DGM <- subset(xenium.obj.2DGM, subset = nCount_Xenium > 0)
print(xenium.obj.2DGM)


xenium.obj.ctrlM <- merge(x = xenium.obj.ctrl1, y = c(xenium.obj.ctrl2,xenium.obj.ctrl3), add.cell.ids = c("Ctrl1","Ctrl2","Ctrl3"))
xenium.obj.coldM <- merge(x = xenium.obj.cold1, y = c(xenium.obj.cold2,xenium.obj.cold3), add.cell.ids = c("Cold1","Cold2","Cold3"))
saveRDS(xenium.obj.ctrlM,"xenium.obj.ctrlM.rds")
saveRDS(xenium.obj.coldM,"xenium.obj.coldM.rds")

# xenium.obj.ctrlM
xenium.obj.ctrlM <- SCTransform(xenium.obj.ctrlM, assay = "Xenium")
xenium.obj.ctrlM <- RunPCA(xenium.obj.ctrlM, npcs = 50, features = rownames(xenium.obj.ctrlM))
xenium.obj.ctrlM <- RunUMAP(xenium.obj.ctrlM, dims = 1:50)
xenium.obj.ctrlM <- FindNeighbors(xenium.obj.ctrlM, dims = 1:50)
xenium.obj.ctrlM <- FindClusters(xenium.obj.ctrlM, resolution =1.0)
saveRDS(xenium.obj.ctrlM,"xenium.obj.ctrlM.rds")

# xenium.obj.coldM
xenium.obj.coldM <- SCTransform(xenium.obj.coldM, assay = "Xenium")
xenium.obj.coldM <- RunPCA(xenium.obj.coldM, npcs = 50, features = rownames(xenium.obj.coldM))
xenium.obj.coldM <- RunUMAP(xenium.obj.coldM, dims = 1:50)
xenium.obj.coldM <- FindNeighbors(xenium.obj.coldM, dims = 1:50)
xenium.obj.coldM <- FindClusters(xenium.obj.coldM, resolution =1.0)
xenium.obj.coldM@active.ident <- xenium.obj.coldM@meta.data$seurat_clusters
saveRDS(xenium.obj.coldM,"xenium.obj.coldM.rds")

## xenium.obj.ctrlF

xenium.obj.ctrlF <- SCTransform(xenium.obj.ctrlF, assay = "Xenium")
xenium.obj.ctrlF <- RunPCA(xenium.obj.ctrlF, npcs = 50, features = rownames(xenium.obj.ctrlF))

xenium.obj.ctrlF <- RunUMAP(xenium.obj.ctrlF, dims = 1:50)
xenium.obj.ctrlF <- FindNeighbors(xenium.obj.ctrlF, dims = 1:50)
xenium.obj.ctrlF <- FindClusters(xenium.obj.ctrlF, resolution =1.0)
xenium.obj.ctrlF@active.ident <- xenium.obj.ctrlF@meta.data$seurat_clusters
saveRDS(xenium.obj.ctrlF,"xenium.obj.ctrlF.rds")


## xenium.obj.coldF

xenium.obj.coldF <- SCTransform(xenium.obj.coldF, assay = "Xenium")
xenium.obj.coldF <- RunPCA(xenium.obj.coldF, npcs = 50, features = rownames(xenium.obj.coldF))
xenium.obj.coldF <- RunUMAP(xenium.obj.coldF, dims = 1:50)
xenium.obj.coldF <- FindNeighbors(xenium.obj.coldF, dims = 1:50)
xenium.obj.coldF <- FindClusters(xenium.obj.coldF, resolution =1.0)
xenium.obj.coldF@active.ident <- xenium.obj.coldF@meta.data$seurat_clusters
saveRDS(xenium.obj.coldF,"xenium.obj.coldF.rds")


# xenium.obj.2DGM

xenium.obj.2DGM <- SCTransform(xenium.obj.2DGM, assay = "Xenium")
xenium.obj.2DGM <- RunPCA(xenium.obj.2DGM, npcs = 50, features = rownames(xenium.obj.2DGM))
xenium.obj.2DGM <- RunUMAP(xenium.obj.2DGM, dims = 1:50)
xenium.obj.2DGM <- FindNeighbors(xenium.obj.2DGM, dims = 1:50)
xenium.obj.2DGM <- FindClusters(xenium.obj.2DGM, resolution =1.0)
xenium.obj.2DGM@active.ident <- xenium.obj.2DGM@meta.data$seurat_clusters
saveRDS(xenium.obj.2DGM,"xenium.obj.2DGM.rds")


#xenium.obj.2DGF
xenium.obj.2DGF <- SCTransform(xenium.obj.2DGF, assay = "Xenium")
xenium.obj.2DGF <- RunPCA(xenium.obj.2DGF, npcs = 50, features = rownames(xenium.obj.2DGF))
xenium.obj.2DGF <- RunUMAP(xenium.obj.2DGF, dims = 1:50)
xenium.obj.2DGF <- FindNeighbors(xenium.obj.2DGF, dims = 1:50)
xenium.obj.2DGF <- FindClusters(xenium.obj.2DGF, resolution =1.0)
xenium.obj.2DGF@active.ident <- xenium.obj.2DGF@meta.data$seurat_clusters
saveRDS(xenium.obj.2DGF,"xenium.obj.2DGF.rds")


# subset cholinergic neurons
xenium.obj.ctrlM_Choline <- subset(xenium.obj.ctrlM, idents = c(17))
xenium.obj.coldM_Choline <- subset(xenium.obj.coldM, idents = c(19))
xenium.obj.ctrlF_Choline <- subset(xenium.obj.ctrlF, idents = c(28,50))
xenium.obj.coldF_Choline <- subset(xenium.obj.coldF, idents = c(22))
xenium.obj.2DGM_Choline <- subset(xenium.obj.2DGM, idents = c(28,36))
xenium.obj.2DGF_Choline <- subset(xenium.obj.2DGF, idents = c(31,50))


# Cholinergic neurons
merged.obj_Choline2 <- merge(x = xenium.obj.ctrlF_Choline, y = c(xenium.obj.coldF_Choline,xenium.obj.2DGM_Choline,xenium.obj.2DGF_Choline), add.cell.ids = c("CtrlF","ColdF","2DGM","2DGF"))
merged.obj_Choline_woQIHLPS <- merge(x = xenium.obj.ctrlM_Choline, y = c(xenium.obj.coldM_Choline, merged.obj_Choline2))
merged.obj_Choline_woQIHLPS <- SCTransform(merged.obj_Choline_woQIHLPS, assay = "Xenium")
merged.obj_Choline_woQIHLPS <- RunPCA(merged.obj_Choline_woQIHLPS, npcs = 50, features = rownames(merged.obj_Choline_woQIHLPS))
merged.obj_Choline_woQIHLPS <- IntegrateLayers(object = merged.obj_Choline_woQIHLPS, method = CCAIntegration, normalization.method = "SCT", orig.reduction = "pca", new.reduction = "integrated.dr",verbose = FALSE)
merged.obj_Choline_woQIHLPS <- RunUMAP(merged.obj_Choline_woQIHLPS, reduction = "integrated.dr", dims = 1:50)
merged.obj_Choline_woQIHLPS <- FindNeighbors(merged.obj_Choline_woQIHLPS, reduction = "integrated.dr", dims = 1:50)
merged.obj_Choline_woQIHLPS <- FindClusters(merged.obj_Choline_woQIHLPS, resolution =1.0)
saveRDS(merged.obj_Choline_woQIHLPS,"merged.obj_Choline_woQIHLPS.rds")

# metadata: Sex
male_ids <- c("2DGM", "Cold1", "Cold2", "Cold3", "Ctrl1", "Ctrl2", "Ctrl3")
female_ids <- c("2DGF", "ctrlF","coldF")

merged.obj_Choline_woQIHLPS$Sex <- NA

merged.obj_Choline_woQIHLPS$Sex[
  merged.obj_Choline_woQIHLPS$orig.ident %in% male_ids
] <- "Male"

merged.obj_Choline_woQIHLPS$Sex[
  merged.obj_Choline_woQIHLPS$orig.ident %in% female_ids
] <- "Female"

# QC
VlnPlot(merged.obj_Choline_woQIHLPS, features = c("Camk2a", "Rbfox3", "Slc17a6", "Slc17a8", "Gad1", "Gad2","Opalin","Pdgfra","Cd68","Dcn","Aqp4","Pecam1","Sox10","Spag16","Chat","Slc5a7","Slc6a5","Nos1","Pax2","Bcl6"), 
        pt.size = 0, stack = T, flip = T)


# Cholinergic Neurons afterQC
merged.obj_Choline_woQIHLPS_afterQC <- subset(merged.obj_Choline_woQIHLPS,idents = c(0,3,4,5,6,7,8,9,11,16,24,26,28,30),
                                              invert = TRUE)
DimPlot(merged.obj_Choline_woQIHLPS_afterQC)

merged.obj_Choline_woQIHLPS_afterQC <- SCTransform(merged.obj_Choline_woQIHLPS_afterQC, assay = "Xenium")
merged.obj_Choline_woQIHLPS_afterQC <- RunPCA(merged.obj_Choline_woQIHLPS_afterQC, npcs = 50, features = rownames(merged.obj_Choline_woQIHLPS_afterQC))
merged.obj_Choline_woQIHLPS_afterQC <- IntegrateLayers(object = merged.obj_Choline_woQIHLPS_afterQC, method = CCAIntegration, normalization.method = "SCT", orig.reduction = "pca", new.reduction = "integrated.dr", verbose = FALSE)
merged.obj_Choline_woQIHLPS_afterQC <- RunUMAP(merged.obj_Choline_woQIHLPS_afterQC, reduction = "integrated.dr", dims = 1:50)
merged.obj_Choline_woQIHLPS_afterQC <- FindNeighbors(merged.obj_Choline_woQIHLPS_afterQC, reduction = "integrated.dr", dims = 1:50)
merged.obj_Choline_woQIHLPS_afterQC <- FindClusters(merged.obj_Choline_woQIHLPS_afterQC, resolution =1.0)
saveRDS(merged.obj_Choline_woQIHLPS_afterQC,"merged.obj_Choline_woQIHLPS_afterQC.rds")


### labeling
plots <- VlnPlot(merged.obj_Choline_woQIHLPS_afterQC, features = c("Camk2a", "Rbfox3", "Slc17a6", "Slc17a8", "Gad1", "Gad2","Opalin","Pdgfra","Cd68","Dcn","Aqp4","Pecam1","Sox10","Spag16","Chat","Slc5a7","Slc6a5","Nos1","Pax2","Bcl6"), 
                 pt.size = 0, stack = T, flip = T)
wrap_plots(plots = plots, ncol = 1)


SPN_clusters <- c(6,8,11,14,16,17,19,23,26,28,29,31,34,35)
IN_clusters  <- c(24,36,25,18,32,20,5,33)
MN_clusters  <- c(0,1,2,4,7,9,10,12,13,15,21,22,30,38,39,40)
Mixed_clusters <- c(3,27,37)

# active.ident を取得
cluster_ids <- as.numeric(as.character(Idents(merged.obj_Choline_woQIHLPS_afterQC)))

# 初期化
merged.obj_Choline_woQIHLPS_afterQC$Cholinergic_subtype <- NA

# ラベリング
merged.obj_Choline_woQIHLPS_afterQC$Cholinergic_subtype[
  cluster_ids %in% SPN_clusters
] <- "SPN"

merged.obj_Choline_woQIHLPS_afterQC$Cholinergic_subtype[
  cluster_ids %in% IN_clusters
] <- "IN"

merged.obj_Choline_woQIHLPS_afterQC$Cholinergic_subtype[
  cluster_ids %in% MN_clusters
] <- "MN"

merged.obj_Choline_woQIHLPS_afterQC$Cholinergic_subtype[
  cluster_ids %in% Mixed_clusters
] <- "Mixed"

# 確認
table(
  Idents(merged.obj_Choline_woQIHLPS_afterQC),
  merged.obj_Choline_woQIHLPS_afterQC$Cholinergic_subtype
)


# Fig 1B, left: cholinergic neurons (SPN / IN / MN)
merged.obj_SPN_woQIHLPS_display <- subset(merged.obj_Choline_woQIHLPS_afterQC,subset = Cholinergic_subtype != "Mixed")
DimPlot(merged.obj_SPN_woQIHLPS_display, label=F, group.by="Cholinergic_subtype")


### subset SPNs

merged.obj_SPN_woQIHLPS <- subset(merged.obj_Choline_woQIHLPS_afterQC,idents = c(6,8,11,14,16,17,19,23,26,28,29,31,34,35))
DimPlot(merged.obj_SPN_woQIHLPS)

merged.obj_SPN_woQIHLPS <- SCTransform(merged.obj_SPN_woQIHLPS, assay = "Xenium")
merged.obj_SPN_woQIHLPS <- RunPCA(merged.obj_SPN_woQIHLPS, npcs = 50, features = rownames(merged.obj_SPN_woQIHLPS))
merged.obj_SPN_woQIHLPS <- IntegrateLayers(object = merged.obj_SPN_woQIHLPS, method = CCAIntegration, normalization.method = "SCT", orig.reduction = "pca", new.reduction = "integrated.dr", verbose = FALSE)
merged.obj_SPN_woQIHLPS <- RunUMAP(merged.obj_SPN_woQIHLPS, reduction = "integrated.dr", dims = 1:50)
merged.obj_SPN_woQIHLPS <- FindNeighbors(merged.obj_SPN_woQIHLPS, reduction = "integrated.dr", dims = 1:50)
merged.obj_SPN_woQIHLPS <- FindClusters(merged.obj_SPN_woQIHLPS, resolution =1.2)
saveRDS(merged.obj_SPN_woQIHLPS,"merged.obj_SPN_woQIHLPS.rds")

# QC
plots <- VlnPlot(merged.obj_SPN_woQIHLPS, features = c("Camk2a", "Rbfox3", "Slc17a6", "Slc17a8", "Gad1", "Gad2","Opalin","Pdgfra","Cd68","Dcn","Aqp4","Pecam1","Sox10","Spag16","Chat","Slc5a7","Slc6a5","Nos1","Pax2","Bcl6"), 
                 pt.size = 0, stack = T, flip = T)
wrap_plots(plots = plots, ncol = 1)

# subset SPNs qualified for 1st QC
merged.obj_SPN_woQIHLPS_afterQC <- subset(merged.obj_SPN_woQIHLPS,idents = c(17,22,26), invert = T)
DimPlot(merged.obj_SPN_woQIHLPS_afterQC)
merged.obj_SPN_woQIHLPS_afterQC[["Xenium"]] <- split(merged.obj_SPN_woQIHLPS_afterQC[["Xenium"]], f = merged.obj_SPN_woQIHLPS_afterQC$orig.ident)

merged.obj_SPN_woQIHLPS_afterQC <- SCTransform(merged.obj_SPN_woQIHLPS_afterQC, assay = "Xenium")
merged.obj_SPN_woQIHLPS_afterQC <- RunPCA(merged.obj_SPN_woQIHLPS_afterQC, npcs = 50, features = rownames(merged.obj_SPN_woQIHLPS_afterQC))
merged.obj_SPN_woQIHLPS_afterQC <- IntegrateLayers(object = merged.obj_SPN_woQIHLPS_afterQC, method = CCAIntegration, normalization.method = "SCT", orig.reduction = "pca", new.reduction = "integrated.dr", verbose = FALSE)
merged.obj_SPN_woQIHLPS_afterQC <- RunUMAP(merged.obj_SPN_woQIHLPS_afterQC, reduction = "integrated.dr", dims = 1:50)
merged.obj_SPN_woQIHLPS_afterQC <- FindNeighbors(merged.obj_SPN_woQIHLPS_afterQC, reduction = "integrated.dr", dims = 1:50)
merged.obj_SPN_woQIHLPS_afterQC <- FindClusters(merged.obj_SPN_woQIHLPS_afterQC, resolution =1.2)
saveRDS(merged.obj_SPN_woQIHLPS_afterQC,"merged.obj_SPN_woQIHLPS_afterQC.rds")

# QC
plots <- VlnPlot(merged.obj_SPN_woQIHLPS_afterQC, features = c("Camk2a", "Rbfox3", "Slc17a6", "Slc17a8", "Gad1", "Gad2","Opalin","Pdgfra","Cd68","Dcn","Aqp4","Pecam1","Sox10","Spag16","Chat","Slc5a7","Slc6a5","Nos1","Pax2","Bcl6"), 
                 pt.size = 0, stack = T, flip = T)
wrap_plots(plots = plots, ncol = 1)


### 2nd round of QC of SPN
merged.obj_SPN_woQIHLPS_afterQC2 <- subset(merged.obj_SPN_woQIHLPS_afterQC,idents = c(23), invert = T)# Opalinが存在
DimPlot(merged.obj_SPN_woQIHLPS_afterQC2)
merged.obj_SPN_woQIHLPS_afterQC2[["Xenium"]] <- split(merged.obj_SPN_woQIHLPS_afterQC2[["Xenium"]], f = merged.obj_SPN_woQIHLPS_afterQC2$orig.ident)

merged.obj_SPN_woQIHLPS_afterQC2 <- SCTransform(merged.obj_SPN_woQIHLPS_afterQC2, assay = "Xenium")
merged.obj_SPN_woQIHLPS_afterQC2 <- RunPCA(merged.obj_SPN_woQIHLPS_afterQC2, npcs = 50, features = rownames(merged.obj_SPN_woQIHLPS_afterQC2))
merged.obj_SPN_woQIHLPS_afterQC2 <- IntegrateLayers(object = merged.obj_SPN_woQIHLPS_afterQC2, method = CCAIntegration, normalization.method = "SCT", orig.reduction = "pca", new.reduction = "integrated.dr", verbose = FALSE)
merged.obj_SPN_woQIHLPS_afterQC2 <- RunUMAP(merged.obj_SPN_woQIHLPS_afterQC2, reduction = "integrated.dr", dims = 1:50)
merged.obj_SPN_woQIHLPS_afterQC2 <- FindNeighbors(merged.obj_SPN_woQIHLPS_afterQC2, reduction = "integrated.dr", dims = 1:50)
merged.obj_SPN_woQIHLPS_afterQC2 <- FindClusters(merged.obj_SPN_woQIHLPS_afterQC2, resolution =1.2)
saveRDS(merged.obj_SPN_woQIHLPS_afterQC2,"merged.obj_SPN_woQIHLPS_afterQC2.rds")

# QC
plots <- VlnPlot(merged.obj_SPN_woQIHLPS_afterQC2, features = c("Camk2a", "Rbfox3", "Slc17a6", "Slc17a8", "Gad1", "Gad2","Opalin","Pdgfra","Cd68","Dcn","Aqp4","Pecam1","Sox10","Spag16","Chat","Slc5a7","Slc6a5","Nos1","Pax2","Bcl6"), 
                 pt.size = 0, stack = T, flip = T)
wrap_plots(plots = plots, ncol = 1)
