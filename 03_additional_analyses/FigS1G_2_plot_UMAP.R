## Fig S1G, step 2: UMAP of the snRNA-seq SPNs calculated from the Xenium panel genes only
##   left : coloured by the original 26 clusters (sn1-sn26);  right: by the 19 clusters found with the panel genes only
##
## Usage : Rscript 03_additional_analyses/FigS1G_2_plot_UMAP.R        (from the repository root)
## Input : data/FigS1G_panel_genes_UMAP.csv.gz (made by FigS1G_1_recluster_panel_genes.R)
## Output: results/FigS1G.pdf/.eps/.svg/.png, results/SourceData_FigS1G_retention.csv
dir.create("results", showWarnings = FALSE)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(cowplot)

panel_letters <- c("G", "")
out_name <- "results/FigS1G"

df <- read.csv(gzfile("data/FigS1G_panel_genes_UMAP.csv.gz"), check.names = FALSE)
colnames(df)[colnames(df) == "panel_cluster_res0.9"] <- "panel_cluster"
sn_levels <- paste0("sn", 1:26)
df$reference_cluster <- factor(df$reference_cluster, levels = sn_levels)
df$panel_cluster <- factor(df$panel_cluster, levels = sort(unique(df$panel_cluster)))

# main populations and their colours
key_gene <- c(sn2 = "Crh", sn3 = "Palld", sn4 = "Nts")
key_col  <- c(sn2 = "#0768AB", sn3 = "#EA5514", sn4 = "#D35A93")

# pale colours for the other reference clusters (neighbouring numbers get distant hues)
pale <- hcl(h = seq(15, 375, length.out = 27)[1:26], c = 36, l = 84)
ref_col <- setNames(pale[((1:26) * 7) %% 26 + 1], sn_levels)
ref_col[names(key_col)] <- key_col

# ---- correspondence between the reference clusters and the panel-only clusters ----
# "home" of a reference cluster = the panel-only cluster that contains most of its cells
ct <- table(df$reference_cluster, df$panel_cluster)
home <- colnames(ct)[apply(ct, 1, which.max)]
names(home) <- rownames(ct)
retention <- data.frame(
  reference_cluster = rownames(ct),
  n_cells = as.integer(rowSums(ct)),
  home_panel_cluster = home,
  n_in_home = as.integer(ct[cbind(rownames(ct), home)]),
  stringsAsFactors = FALSE
)
retention$percent_in_home <- 100 * retention$n_in_home / retention$n_cells
retention$home_cluster_size <- as.integer(colSums(ct)[home])
retention$percent_of_home <- 100 * retention$n_in_home / retention$home_cluster_size
write.csv(retention, "results/SourceData_FigS1G_retention.csv", row.names = FALSE)

# name and colour of each panel-only cluster
#   name   = reference clusters whose home is this cluster (e.g. sn7+8+10)
#   colour = colour of the first of these reference clusters
#   a cluster that is nobody's home is named after its majority reference cluster, "(part)"
panel_info <- lapply(colnames(ct), function(cl) {
  mem <- names(home)[home == cl]
  if (length(mem) > 0) {
    data.frame(panel_cluster = cl, first = mem[1], n_member = length(mem),
               name = paste0("sn", paste(sub("sn", "", mem), collapse = "+")),
               col = unname(ref_col[mem[1]]), stringsAsFactors = FALSE)
  } else {
    maj <- rownames(ct)[which.max(ct[, cl])]
    data.frame(panel_cluster = cl, first = maj, n_member = 0L,
               name = paste0(maj, " (part)"),
               col = unname(ref_col[maj]), stringsAsFactors = FALSE)
  }
}) %>% bind_rows()
panel_info$is_key <- panel_info$n_member == 1 & panel_info$first %in% names(key_col)
print(panel_info)
print(retention[retention$reference_cluster %in% names(key_col), ])
cat("reference clusters:", nlevels(df$reference_cluster),
    " panel-only clusters:", nlevels(df$panel_cluster), "\n")

# ---- label positions ----
# other clusters: median of each cluster (as in Seurat::LabelClusters), repelled from each other
# main populations: outside the cluster, above (sn2, sn4) or below (sn3) its 1st-99th percentile range
key_side <- c(sn2 = "above", sn3 = "below", sn4 = "above")
label_pos <- function(d, group_var) {
  d %>% group_by(.data[[group_var]]) %>%
    summarise(x_med = median(umap_1), y_med = median(umap_2),
              y_lo = quantile(umap_2, 0.01), y_hi = quantile(umap_2, 0.99), .groups = "drop") %>%
    rename(id = 1) %>% mutate(id = as.character(id))
}
place <- function(lab) {
  pad <- 0.035 * diff(range(df$umap_2))
  side <- ifelse(lab$is_key, key_side[lab$first], NA)
  lab$umap_1 <- lab$x_med
  lab$umap_2 <- ifelse(lab$is_key, ifelse(side == "above", lab$y_hi + pad, lab$y_lo - pad), lab$y_med)
  lab$vjust <- ifelse(lab$is_key, ifelse(side == "above", 0, 1), 0.5)
  lab
}
lab_ref <- label_pos(df, "reference_cluster") %>%
  mutate(first = id, name = id, is_key = id %in% names(key_col), gene = key_gene[id],
         nudge_x = 0) %>% place()
lab_pan <- label_pos(df, "panel_cluster") %>%
  left_join(panel_info, by = c("id" = "panel_cluster")) %>%
  mutate(gene = ifelse(is_key, key_gene[first], NA),
         nudge_x = ifelse(n_member == 0, 0.08 * diff(range(df$umap_1)), 0)) %>% place()

# plotmath label: main populations in bold with the marker gene, e.g. sn4 (Nts+)
make_label <- function(name, is_key, gene) {
  ifelse(is_key,
         paste0('bold("', name, '")~"("*italic("', gene, '")*"+)"'),
         paste0('"', name, '"'))
}

set.seed(1)
df <- df[sample(nrow(df)), ]   # random drawing order

xlim <- range(df$umap_1); ylim <- range(df$umap_2)

umap_plot <- function(d, colour_var, colours, lab, title) {
  lab$label <- make_label(lab$name, lab$is_key, lab$gene)
  ggplot(d, aes(x = umap_1, y = umap_2)) +
    geom_point(aes(colour = .data[[colour_var]]), shape = 16, size = 0.35, stroke = 0) +
    geom_text_repel(data = lab[!lab$is_key, ], aes(label = label), parse = TRUE,
                    size = 8 / .pt, colour = "grey25", seed = 1,
                    nudge_x = lab$nudge_x[!lab$is_key],
                    min.segment.length = Inf, box.padding = 0.08, point.size = NA,
                    max.overlaps = Inf) +
    geom_text(data = lab[lab$is_key, ], aes(label = label, vjust = vjust), parse = TRUE,
              size = 10 / .pt, colour = "black") +
    scale_colour_manual(values = colours, guide = "none") +
    coord_cartesian(xlim = xlim + c(-0.10, 0.04) * diff(xlim),
                    ylim = ylim + c(-0.11, 0.11) * diff(ylim), expand = FALSE, clip = "off") +
    labs(title = title) +
    theme_void(base_size = 10) +
    theme(plot.title = element_text(size = 10, hjust = 0.5, colour = "black",
                                    margin = margin(b = 2)),
          plot.margin = margin(t = 6, r = 4, b = 2, l = 4))
}

# pdf() draws "-" as a minus sign; make_plot("\u00ad") gives a true hyphen in the PDF/EPS,
# make_plot("-") is for the SVG / PNG devices
make_plot <- function(hy = "-") {
  p1 <- umap_plot(df, "reference_cluster", ref_col, lab_ref,
                  "Panel genes only, original 26 clusters")
  p2 <- umap_plot(df, "panel_cluster", setNames(panel_info$col, panel_info$panel_cluster),
                  lab_pan,
                  paste0("Panel genes only, re", hy, "clustered (",
                         nlevels(df$panel_cluster), " clusters)"))
  plot_grid(p1, p2, nrow = 1, labels = panel_letters, label_size = 16,
            label_fontface = "bold", label_x = 0.005, label_y = 0.995, hjust = 0, vjust = 1.1)
}

# vector output (text stays editable text; Helvetica is referenced, not outlined)
fig_w <- 6.6; fig_h <- 3.2
pdf(paste0(out_name, ".pdf"), width = fig_w, height = fig_h,
    encoding = "WinAnsi", useDingbats = FALSE, useKerning = FALSE)
print(make_plot("\u00ad"))
dev.off()
postscript(paste0(out_name, ".eps"), width = fig_w, height = fig_h,
           horizontal = FALSE, onefile = FALSE, paper = "special",
           family = "Helvetica", encoding = "WinAnsi", useKerning = FALSE)
print(make_plot("\u00ad"))
dev.off()
p <- make_plot("-")
if (requireNamespace("svglite", quietly = TRUE)) {
  svg_file <- paste0(out_name, ".svg")
  ggsave(svg_file, p, device = svglite::svglite, width = fig_w, height = fig_h,
         fix_text_size = FALSE)
  # name the sans font Arial (Liberation Sans on Linux has the same metrics)
  writeLines(gsub("Liberation Sans", "Arial", readLines(svg_file), fixed = TRUE), svg_file)
} else {
  cat("svglite is not installed: SVG not written\n")
}
tryCatch(
  ggsave(paste0(out_name, ".png"), p, width = fig_w, height = fig_h, dpi = 300, bg = "white"),
  error = function(e) cat("png device not available:", conditionMessage(e), "\n")
)
