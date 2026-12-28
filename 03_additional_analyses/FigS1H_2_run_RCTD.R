## Fig S1H, step 2: assign every Xenium SPN to a published cluster with RCTD (spacexr 2.2.1, default settings, doublet mode)
##
## Usage : Rscript 03_additional_analyses/FigS1H_2_run_RCTD.R        (from the repository root, after step 1)
## Input : rctd_in/, data/SPN_xenium_counts.csv.gz
## Output: rctd_out/blum_results_df.csv, rctd_out/alk_results_df.csv (column first_type is used)

suppressPackageStartupMessages({library(spacexr); library(Matrix)})
set.seed(1)
dir.create("rctd_out", showWarnings = FALSE)
stx <- Matrix(as.matrix(read.csv(gzfile("data/SPN_xenium_counts.csv.gz"), row.names = 1, check.names = FALSE)), sparse = TRUE)
coords <- data.frame(x = seq_len(ncol(stx)), y = 0, row.names = colnames(stx))   # RCTD does not use the positions
query <- SpatialRNA(coords, stx, colSums(stx))

run_one <- function(tag, types) {
  cells <- read.csv(sprintf("rctd_in/%s_cells.csv", tag))
  genes <- readLines(sprintf("rctd_in/%s_genes.txt", tag))
  m <- as(readMM(sprintf("rctd_in/%s_counts.mtx", tag)), "CsparseMatrix")
  dimnames(m) <- list(genes, cells$cell)
  m <- m[!duplicated(genes), ]
  reference <- Reference(m, setNames(factor(cells$label, levels = types), cells$cell), colSums(m))
  rctd <- run.RCTD(create.RCTD(query, reference, max_cores = 8), doublet_mode = "doublet")
  write.csv(rctd@results$results_df, sprintf("rctd_out/%s_results_df.csv", tag))
  print(table(rctd@results$results_df$first_type))
}
run_one("blum", paste0("B", 0:15))
run_one("alk", paste0("V", 1:10))
sessionInfo()
