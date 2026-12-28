# Export the snRNA-seq reference: 10x-style MEX files (used for the Xenium custom panel design) and h5ad files
# Run after Blum2021_reanalysis_FigS1A_S1B.R, in the same session.

library(Seurat)
library(Matrix)
library(anndata)   # R package; needs a Python environment with the anndata module (see reticulate::use_virtualenv)

#Xenium提出用のMexファイルを作る

# Define function
writeCounts <- function(out_dir, data, barcodes = colnames(data), gene.id = rownames(data), gene.symbol = rownames(data), feature.type = "Gene Expression", subset = 1:length(barcodes)) {
  require("R.utils")
  require("Matrix")
  
  if (file.exists(out_dir) || (dir.exists(out_dir) && length(list.files(out_dir)) > 0)) {
    stop("The specified output directory already exists! Not overwriting")
  }
  dir.create(out_dir, recursive = TRUE)
  
  if (require("data.table")) {
    data.table::fwrite(
      data.table::data.table(barcode = barcodes),
      file.path(out_dir, "barcodes.tsv.gz"),
      col.names = FALSE
    )
    
    data.table::fwrite(
      data.table::data.table(
        gene_id = gene.id,
        gene_symbol = gene.symbol,
        feature_type = feature.type
      ),
      file.path(out_dir, "features.tsv.gz"),
      col.names = FALSE
    )
  } else {
    write.table(
      data.frame(barcode = barcodes[subset]),
      gzfile(file.path(out_dir, "barcodes.tsv.gz")),
      sep = "\t", quote = FALSE,
      col.names = FALSE, row.names = FALSE
    )
    
    write.table(
      data.frame(
        gene_id = gene.id,
        gene_symbol = gene.symbol,
        feature_type = feature.type
      ),
      file.path(out_dir, "features.tsv.gz"),
      sep = "\t", quote = FALSE,
      col.names = FALSE, row.names = FALSE
    )
  }
  
  Matrix::writeMM(data[, subset], file.path(out_dir, "matrix.mtx"))
  R.utils::gzip(file.path(out_dir, "matrix.mtx"), remove = TRUE)
}

# Run function
writeCounts(
  "reference_data",
  GetAssayData(SC_merged, assay="RNA", slot ="counts"),
  gene.id = rownames(SC_merged),
  gene.symbol = rownames(SC_merged),
  barcodes = colnames(SC_merged)
)

# List files
list.files("reference_data")

# Output
#[1] "barcodes.tsv.gz" "features.tsv.gz" "matrix.mtx.gz"


# h5ad形式に変換
# anndata package
tmp <- anndata::AnnData(
  X = Matrix::t(SC_merged_cholinergicneuron_Nos1@assays$SCT@counts),
  var = data.frame(row.names = rownames(SC_merged_cholinergicneuron_Nos1[["SCT"]])),
  obs = SC_merged_cholinergicneuron_Nos1@meta.data,
  layers = list(data = Matrix::t(SC_merged_cholinergicneuron_Nos1@assays$SCT@data)),
  obsm = list(
    rna.umap = SC_merged_cholinergicneuron_Nos1@reductions$umap@cell.embeddings
  )
)
anndata::write_h5ad(tmp, filename = "SC_merged_cholinergicneuron_Nos1.h5ad")

tmp2 <- anndata::AnnData(
  X = Matrix::t(SC_merged_cholinergicneuron_Nos1@assays$RNA@layers$counts),
  var = data.frame(row.names = rownames(SC_merged_cholinergicneuron_Nos1[["RNA"]])),
  obs = SC_merged_cholinergicneuron_Nos1@meta.data,
  obsm = list(
    rna.umap = SC_merged_cholinergicneuron_Nos1@reductions$umap@cell.embeddings
  )
)
anndata::write_h5ad(tmp2, filename = "SC_merged_cholinergicneuron_Nos1_RNA.h5ad")
