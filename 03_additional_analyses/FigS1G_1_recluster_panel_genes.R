## Fig S1G, step 1: cluster the snRNA-seq SPNs again with the genes of the Xenium panel only
##
## Usage : Rscript 03_additional_analyses/FigS1G_1_recluster_panel_genes.R        (from the repository root)
## Input : SC_merged_cholinergicneuron_Nos1.rds (01_snRNAseq_reference/Blum2021_reanalysis_FigS1A_S1B.R), data/xenium_panel_genes.csv
## Output: results/FigS1G_panel_genes_UMAP.csv.gz (the version used in the paper is in data/)
## 344 of the 347 panel genes are present in the snRNA-seq data (not Ccn2, Fezf2, Igf2).
## 30 principal components, resolution 0.9: 19 clusters.

suppressPackageStartupMessages({library(Seurat); library(Matrix)})
set.seed(42)
dir.create("results", showWarnings = FALSE)
sn <- readRDS("SC_merged_cholinergicneuron_Nos1.rds")
sn[["RNA"]] <- JoinLayers(sn[["RNA"]])
panel <- intersect(read.csv("data/xenium_panel_genes.csv")$gene, rownames(sn[["RNA"]]))
cat("panel genes used:", length(panel), "\n")

p <- CreateSeuratObject(counts = GetAssayData(sn, assay = "RNA", layer = "counts")[panel, ],
                        meta.data = sn@meta.data[, "cellltype", drop = FALSE])
p <- SCTransform(p, variable.features.n = length(panel), verbose = FALSE)
p <- RunPCA(p, npcs = 30, verbose = FALSE)
p <- FindNeighbors(p, dims = 1:30, verbose = FALSE)
p <- FindClusters(p, resolution = 0.9, verbose = FALSE)
p <- RunUMAP(p, dims = 1:30, verbose = FALSE)

umap <- Embeddings(p, "umap")
write.csv(data.frame(cell_id = colnames(p), umap_1 = umap[, 1], umap_2 = umap[, 2],
                     reference_cluster = p$cellltype, panel_cluster_res0.9 = Idents(p)),
          gzfile("results/FigS1G_panel_genes_UMAP.csv.gz"), row.names = FALSE)
