## Fig S2A and S2C, step 2: volcano plots of the animal-level (pseudobulk) results
##
## Usage : Rscript 03_additional_analyses/FigS2AC_2_volcano.R        (from the repository root)
## Input : data/FigS2AC_pseudobulk_DESeq2.csv.gz (made by FigS2AC_1_pseudobulk_DESeq2.py)
## Output: results/FigS2A_*.pdf/png/eps, results/FigS2C_*.pdf/png/eps, results/FigS2AC_DEG_list.csv
##
## DEG: adjusted p (Benjamini-Hochberg) < 0.05 and |log2 fold change| > 0.5.
## Genes without an adjusted p (removed by the independent filtering of DESeq2) are not plotted;
## the gene number printed in each panel is the number of genes plotted.

suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(cowplot)})
if (!l10n_info()[["UTF-8"]]) invisible(try(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), silent = TRUE))   # needed for the Unicode minus sign

IN_CSV  <- "data/FigS2AC_pseudobulk_DESeq2.csv.gz"
OUT_DIR <- "results"; dir.create(OUT_DIR, showWarnings = FALSE)
PADJ <- 0.05; LFC <- 0.5
IEGS <- c("Fos", "Fosb", "Nr4a1", "Junb", "Npas4", "Egr1", "Dusp1", "Homer1", "Arc")

## ---- style ----
COL_DOT <- "#4F4F4F"; COL_DEG <- "#EE0400"; COL_IEG <- "#EE5D45"
FONT <- "Arial"; PT <- 10; PT_GENE <- 12; LWD <- 0.35   # gene labels 12 pt
MM <- 1 / ggplot2::.pt
## ---- EPS output (for editing in Affinity Designer / Illustrator) ----
## postscript() writes text as text and refers to the font by its PostScript name (Arial = ArialMT) without embedding it.
## This device has no Unicode minus: it draws "-" as a minus sign and U+00AD as a hyphen.
if (FONT == "Arial") { postscriptFonts(Arial = postscriptFonts()$ArialMT); pdfFonts(Arial = pdfFonts()$ArialMT) }   # the pdf entry is used by cowplot when it measures text
eps_open <- function(file, w, h) grDevices::postscript(file, width = w / 25.4, height = h / 25.4, family = FONT,
                                                       encoding = "WinAnsi.enc", onefile = FALSE, horizontal = FALSE, paper = "special")
MINUS <- "\u2212"; HY <- "-"   # minus sign and hyphen for the cairo/PNG devices; switched before the EPS is drawn

res <- read.csv(IN_CSV, stringsAsFactors = FALSE) %>% filter(!is.na(padj)) %>%
  mutate(y = -log10(padj), deg = padj < PADJ & abs(log2FoldChange) > LFC, ieg = gene %in% IEGS)

## Gene labels are placed deterministically (no random repulsion):
##  - a side with 1-2 DEGs: label next to the point;
##  - a side with 3 or more DEGs: labels sorted by y and stacked at a fixed line spacing in a column at the panel edge,
##    connected to their points by leader lines. The x axis is widened so that the columns do not cover data points.
EM_MM <- PT_GENE * 0.3528                       # font size in mm
label_mm <- function(g) {                      # label width (mm), measured with the Arial Italic metrics
  w <- tryCatch(systemfonts::string_width(g, family = FONT, italic = TRUE, size = PT_GENE, res = 72) * 0.3528,
                error = function(e) NULL)
  if (is.null(w) || any(!is.finite(w)) || any(w <= 0)) w <- nchar(g) * EM_MM * 0.62
  w
}
seg_cross <- function(ax, ay, bx, by, cx, cy, dx, dy) {     # do segments AB and CD cross?
  o <- function(px, py, qx, qy, rx, ry) sign((qx - px) * (ry - py) - (qy - py) * (rx - px))
  o(ax, ay, bx, by, cx, cy) != o(ax, ay, bx, by, dx, dy) && o(cx, cy, dx, dy, ax, ay) != o(cx, cy, dx, dy, bx, by)
}
stack_labels <- function(dat, side, xl, ymax, ytop, panel_mm, col_w) {
  dat <- dat %>% arrange(y); n <- nrow(dat)
  gap <- (ytop + ymax * 0.03) * (EM_MM * 1.10) / panel_mm                 # one text line, in y units
  bottom <- -log10(PADJ) + gap * 0.75; top <- ymax * 0.99                 # labels stay above the significance line
  if (n > 1) gap <- min(gap, (top - bottom) / (n - 1))                    # compress only if the column would overflow
  pos <- numeric(n); prev <- bottom - gap
  for (i in seq_len(n)) { pos[i] <- max(dat$y[i], prev + gap); prev <- pos[i] }
  if (pos[n] > top) { pos[n] <- top; for (i in rev(seq_len(n - 1))) pos[i] <- min(pos[i], pos[i + 1] - gap) }
  ## labels are aligned on the inner edge of the column, where the leader lines start
  xin <- if (side == "left") xl[1] + col_w else xl[2] - col_w
  dat$xlab <- xin; dat$hj <- if (side == "left") 1 else 0
  dat$xseg <- xin + (if (side == "left") 1 else -1) * diff(xl) * 0.012
  ## assign the slots so that leader lines do not cross (swap crossing pairs until none is left)
  slot <- seq_len(n)
  for (it in seq_len(200)) { swapped <- FALSE
    for (i in seq_len(n - 1)) for (j in (i + 1):n)
      if (seg_cross(dat$log2FoldChange[i], dat$y[i], dat$xseg[i], pos[slot[i]],
                    dat$log2FoldChange[j], dat$y[j], dat$xseg[j], pos[slot[j]])) { tmp <- slot[i]; slot[i] <- slot[j]; slot[j] <- tmp; swapped <- TRUE }
    if (!swapped) break }
  dat$ylab <- pos[slot]
  dat
}
volcano <- function(grp, con, stim, show_y = TRUE, panel_mm = 40, panel_w_mm = 58) {
  d <- res %>% filter(group == grp, contrast == con)
  lab <- d %>% filter(deg); up <- lab %>% filter(log2FoldChange > 0); down <- lab %>% filter(log2FoldChange < 0)
  colL <- nrow(down) >= 3; colR <- nrow(up) >= 3
  xr <- range(d$log2FoldChange); xr <- c(min(xr[1], -1.5), max(xr[2], 1.5)); xpad <- diff(xr) * 0.06
  fL <- if (colL) (max(label_mm(down$gene)) + 3) / panel_w_mm else 0     # fraction of the panel width used by each column
  fR <- if (colR) (max(label_mm(up$gene)) + 3) / panel_w_mm else 0
  tot <- (diff(xr) + 2 * xpad) / (1 - fL - fR)
  xl <- c(xr[1] - xpad - fL * tot, xr[2] + xpad + fR * tot)
  ymax <- max(max(d$y) * 1.08, 4); ytop <- ymax * 1.20
  col_layers <- function(dat) list(
    geom_segment(data = dat, aes(x = log2FoldChange, y = y, xend = xseg, yend = ylab), linewidth = 0.25, colour = "black"),
    geom_text(data = dat, aes(x = xlab, y = ylab, label = gene, colour = ieg, hjust = hj), vjust = 0.5,
              fontface = "italic", family = FONT, size = PT_GENE * MM))
  inline <- function(dat, side) {   # 1-2 DEGs on this side: label just above the point, kept inside the panel
    hw <- label_mm(dat$gene) / 2 * diff(xl) / panel_w_mm
    dat$xt <- pmin(pmax(dat$log2FoldChange, xl[1] + hw + diff(xl) * 0.02), xl[2] - hw - diff(xl) * 0.02)
    geom_text(data = dat, aes(x = xt, y = y + ymax * 0.075, label = gene, colour = ieg), hjust = 0.5, vjust = 0.5,
              fontface = "italic", family = FONT, size = PT_GENE * MM)
  }
  side_layers <- function(dat, side, column) if (nrow(dat) == 0) NULL else if (column)
    col_layers(stack_labels(dat, side, xl, ymax, ytop, panel_mm, (if (side == "left") fL else fR) * tot - diff(xl) * 0.02)) else inline(dat, side)
  ggplot(d, aes(log2FoldChange, y)) +
    geom_vline(xintercept = c(-LFC, LFC), linetype = "dashed", linewidth = 0.3) +
    geom_hline(yintercept = -log10(PADJ), linetype = "dashed", linewidth = 0.3) +
    geom_point(data = d[!d$deg, ], colour = COL_DOT, size = 0.9, stroke = 0) +
    side_layers(down, "left", colL) + side_layers(up, "right", colR) +
    geom_point(data = d[d$deg, ], colour = COL_DEG, size = 1.2, stroke = 0) +
    scale_colour_manual(values = c(`TRUE` = COL_IEG, `FALSE` = "black"), guide = "none") +
    annotate("text", x = xl[1] + diff(xl) * 0.015, y = ytop, label = paste(nrow(d), "genes"), hjust = 0, vjust = 1,
             size = PT * MM, family = FONT) +
    annotate("text", x = xl[2], y = ytop, label = paste("upregulated in", gsub("-", HY, stim, fixed = TRUE)), hjust = 1, vjust = 1,
             size = PT * MM, family = FONT) +
    annotate("segment", x = xl[2] - diff(xl) * 0.30, xend = xl[2], y = ymax * 1.085, yend = ymax * 1.085,
             linewidth = 0.6, colour = "#3C3B3A", arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
    scale_x_continuous(limits = xl, expand = c(0, 0), breaks = scales::breaks_extended(if (fL + fR > 0.45) 3 else 5)(xr),
                       labels = function(v) sub("-", MINUS, format(v, trim = TRUE), fixed = TRUE)) +
    scale_y_continuous(limits = c(-ymax * 0.03, ytop), expand = c(0, 0)) +
    labs(x = NULL, y = if (show_y) substitute(paste(m, "Log"[10], " adj. ", italic("p"), h, "value"), list(m = MINUS, h = HY)) else NULL) +   # minus sign and hyphen as text
    theme_classic(base_size = PT, base_family = FONT) +
    theme(axis.line = element_line(linewidth = LWD, colour = "black"),
          axis.ticks = element_line(linewidth = LWD, colour = "black"),
          axis.text = element_text(size = PT, colour = "black"),
          axis.title.y = element_text(size = PT, colour = "black"),
          plot.margin = margin(1.5, 2.5, 1, if (show_y) 1 else 6.3, "mm"))
}
xlab_grob <- function() ggdraw() + draw_label(expression(paste("Log"[2], " Fold change")), fontfamily = FONT, size = PT)
strip <- function(lab) ggdraw() +
  draw_grob(grid::rectGrob(x = 0.5, y = 0.5, width = grid::unit(1, "npc") - grid::unit(6, "mm"),
                           height = grid::unit(1, "npc") - grid::unit(1.2, "mm"),
                           gp = grid::gpar(fill = "white", col = "black", lwd = 0.8))) +
  draw_label(lab, fontfamily = FONT, size = PT)
letter <- function(p, l) ggdraw(p) + draw_label(l, x = 0.004, y = 0.995, hjust = 0, vjust = 1, fontfamily = FONT,
                                                fontface = "bold", size = 16)
save_fig <- function(p, name, w, h) {
  f <- file.path(OUT_DIR, name)
  ggsave(paste0(f, ".pdf"), plot = p, width = w, height = h, units = "mm", device = cairo_pdf)
  ggsave(paste0(f, ".png"), plot = p, width = w, height = h, units = "mm", dpi = 600, device = ragg::agg_png, bg = "white")
}

W <- 142; HP <- 56; HX <- 6; HS <- 7   # mm: figure width, panel height, x-label row, strip row
HA <- 66   # pan-SPN panels are taller: 17 DEGs each
build_figs <- function() {   # builds A (pan-SPN) and C (clusters 6-8) with the current MINUS / HY
  rowA <- plot_grid(volcano("panSPN", "Cold vs Ctrl", "Cold", panel_mm = HA - 9),
                    volcano("panSPN", "2DG vs Ctrl", "2-DG", show_y = FALSE, panel_mm = HA - 9),
                    nrow = 1, align = "h", axis = "tb")
  figA <- letter(plot_grid(NULL, rowA, xlab_grob(), ncol = 1, rel_heights = c(5, HA, HX)), "A")
  row6 <- plot_grid(volcano("6", "Cold vs Ctrl", "Cold", panel_mm = HP - 9), volcano("6", "2DG vs Ctrl", "2-DG", show_y = FALSE, panel_mm = HP - 9),
                    nrow = 1, align = "h", axis = "tb")
  row78 <- plot_grid(volcano("7", "Cold vs Ctrl", "Cold", panel_mm = HP - 9), volcano("8", "2DG vs Ctrl", "2-DG", show_y = FALSE, panel_mm = HP - 9),
                     nrow = 1, align = "h", axis = "tb")
  strip6  <- plot_grid(NULL, strip(expression(paste("Cluster 6 (", italic("Crh"), "+)"))), nrow = 1, rel_widths = c(0.07, 0.93))
  strip78 <- plot_grid(NULL, strip(expression(paste("Cluster 7 (", italic("Nts"), "+", italic("Nos1")^"low", ")"))),
                       strip(expression(paste("Cluster 8 (", italic("Palld"), "+)"))), nrow = 1, rel_widths = c(0.07, 0.465, 0.465))
  xlab2 <- plot_grid(xlab_grob(), xlab_grob(), nrow = 1)
  figC <- letter(plot_grid(NULL, strip6, row6, xlab_grob(), NULL, strip78, row78, xlab2, ncol = 1,
                           rel_heights = c(3, HS, HP, HX, 2, HS, HP, HX)), "C")
  list(A = figA, C = figC)
}
HEIGHT <- c(A = 5 + HA + HX, C = 3 + HS + HP + HX + 2 + HS + HP + HX)
save_eps <- function(p, name, w, h) { eps_open(file.path(OUT_DIR, paste0(name, ".eps")), w, h); print(p); dev.off(); invisible(NULL) }
figs <- build_figs()                                   # PDF / PNG: Unicode minus, ordinary hyphen
for (k in names(figs)) save_fig(figs[[k]], sprintf("FigS2%s_pseudobulk_volcano", k), W, HEIGHT[[k]])
MINUS <- "-"; HY <- "\u00ad"; figs <- build_figs()     # EPS: "-" is drawn as a minus sign, U+00AD as a hyphen
for (k in names(figs)) save_eps(figs[[k]], sprintf("FigS2%s_pseudobulk_volcano", k), W, HEIGHT[[k]])
MINUS <- "\u2212"; HY <- "-"

## ---- DEG list ----
deg <- res %>% filter(deg) %>% arrange(group, contrast, padj) %>%
  select(group, contrast, gene, log2FoldChange, lfcSE, pvalue, padj, IEG = ieg)
write.csv(deg, file.path(OUT_DIR, "FigS2AC_DEG_list.csv"), row.names = FALSE)
print(as.data.frame(res %>% group_by(group, contrast) %>%
  summarise(genes_plotted = n(), DEG = sum(deg), DEG_up = sum(deg & log2FoldChange > 0), IEG_DEG = sum(deg & ieg), .groups = "drop")))
