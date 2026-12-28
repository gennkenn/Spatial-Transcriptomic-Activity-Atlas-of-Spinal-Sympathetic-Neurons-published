## Fig S1H, step 4: the 18 Xenium SPN subtypes against the published clusters of Blum et al. 2021 and Alkaslasi et al. 2021
##
## Usage : Rscript 03_additional_analyses/FigS1H_4_plot.R        (from the repository root)
## Input : data/FigS1H_STx18_vs_published.csv (made by steps 1-3)
## Output: results/FigS1H.pdf, results/FigS1H.eps
## Colour / number: % of the cells of a subtype assigned to the published cluster by RCTD (numbers from 10%).
## Black frame: published cluster with the highest Spearman correlation of mean expression.
dir.create("results", showWarnings = FALSE)
library(ggplot2)

d <- read.csv("data/FigS1H_STx18_vs_published.csv", stringsAsFactors = FALSE)
ref_lab <- c(Blum      = "Blum et al. 2021: 16 published clusters (0\u201315)",
             Alkaslasi = "Alkaslasi et al. 2021: deposited types V1\u2013V10")
d$panel <- factor(ref_lab[d$reference], levels = ref_lab)
d <- d[order(d$reference != "Blum", d$col_order, d$STx_subtype), ]
d$key  <- paste(d$reference, d$cluster)
d$x    <- factor(d$key, levels = unique(d$key))
xlabs  <- setNames(ifelse(d$reference == "Blum", sub("^B", "", d$cluster), d$cluster), d$key)
xlabs  <- xlabs[!duplicated(names(xlabs))]
d$y    <- factor(d$STx_subtype, levels = 18:1)
ylab_txt <- sprintf('"%d"', 18:1)
names(ylab_txt) <- 18:1
ylab_txt["6"] <- 'italic("Crh")*"+   6"'
ylab_txt["7"] <- 'italic("Nts")*"+   7"'
ylab_txt["8"] <- 'italic("Palld")*"+   8"'
d$lab_dark <- d$pct >= 55

p <- ggplot(d, aes(x, y)) +
  geom_tile(aes(fill = pct), colour = "white", linewidth = 0.6) +
  geom_tile(data = d[d$is_rho_top == "True" | d$is_rho_top == TRUE, ], fill = NA, colour = "#111111", linewidth = 0.8) +
  geom_text(data = d[d$pct >= 10, ], aes(label = sprintf("%.0f", pct), colour = lab_dark), size = 8.5 / .pt) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "#333333"), guide = "none") +
  scale_fill_gradient(low = "white", high = "#234B73", limits = c(0, 100), breaks = c(0, 25, 50, 75, 100),
                      name = "% of cells in the STx subtype (RCTD)",
                      guide = guide_colourbar(display = "rectangles", nbin = 100, frame.colour = NA, ticks.colour = "grey30")) +
  facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
  scale_x_discrete(position = "top", labels = xlabs, expand = c(0, 0)) +
  scale_y_discrete(labels = parse(text = ylab_txt[as.character(18:1)]), expand = c(0, 0)) +
  labs(x = NULL, y = "Xenium SPN subtype") +
  theme_classic(base_size = 10) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text = element_text(size = 9, colour = "black"),
        axis.title.y = element_text(size = 10, margin = margin(r = 6)),
        strip.background = element_blank(), strip.placement = "outside",
        strip.text = element_text(size = 10, hjust = 0, margin = margin(b = 6)),
        panel.spacing = unit(0.3, "in"),
        legend.title = element_text(size = 10, angle = 90, hjust = 0.5),
        legend.title.position = "right",
        legend.text = element_text(size = 9),
        legend.key.height = unit(0.58, "in"), legend.key.width = unit(0.14, "in"),
        plot.margin = margin(6, 6, 6, 6))

W <- 12; H <- 4.25
postscript("results/FigS1H.eps", width = W, height = H, horizontal = FALSE, onefile = FALSE,
           paper = "special", family = "Helvetica", encoding = "WinAnsi", useKerning = FALSE)
print(p); dev.off()
pdf("results/FigS1H.pdf", width = W, height = H, family = "Helvetica", encoding = "WinAnsi",
    useDingbats = FALSE, useKerning = FALSE)
print(p); dev.off()
cat("ggplot2", as.character(packageVersion("ggplot2")), "R", R.version.string, "\n")
