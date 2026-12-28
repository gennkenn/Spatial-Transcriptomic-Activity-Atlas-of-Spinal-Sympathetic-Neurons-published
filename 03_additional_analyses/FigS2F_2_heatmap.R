## Fig S2F, step 2: heatmap of the threshold test
##
## Usage : Rscript 03_additional_analyses/FigS2F_2_heatmap.R        (from the repository root, after FigS2F_1_threshold_robustness_stats.R)
## Input : results/stats_FigS2F.csv
## Output: results/FigS2F.pdf
## Colour: activated fraction under the stressor minus that in control (percentage points, mean of animals).
## Marks : Holm-adjusted p: * < 0.05, ** < 0.01, *** < 0.001. The threshold used in the paper is in bold.

suppressPackageStartupMessages({library(ggplot2); library(dplyr)})
d <- read.csv("results/stats_FigS2F.csv") %>%
  mutate(rule = factor(paste0(ifelse(ref == "ctrl", "Ctrl", "All"), " +", k, " SD"),
                       levels = rev(c(paste0("Ctrl +", 1:3, " SD"), paste0("All +", 1:3, " SD")))),
         ref = factor(ref, levels = c("ctrl", "all")),
         panel = factor(paste(ifelse(block == "cFos", "c-Fos", "IEG score"), cluster, sep = "\n"),
                        levels = paste(rep(c("c-Fos", "IEG score"), each = 3), 6:8, sep = "\n")),
         stressor = factor(ifelse(stressor == "2DG", "2-DG", stressor), levels = c("Cold", "2-DG")),
         mark = case_when(is.na(p_holm) ~ "", p_holm < 0.001 ~ "***", p_holm < 0.01 ~ "**", p_holm < 0.05 ~ "*", TRUE ~ ""))
p <- ggplot(d, aes(stressor, rule, fill = diff_points)) +
  geom_tile(colour = "grey80", linewidth = 0.2) +
  geom_text(aes(label = mark), size = 10 / .pt, vjust = 0.75) +
  facet_grid(ref ~ panel, scales = "free_y", space = "free_y") +
  scale_fill_gradientn(colours = c("#FFEBD7", "white", "#2E75B6"), values = c(0, 1 / 9, 1), limits = c(-10, 80),
                       oob = scales::squish, breaks = c(-10, 0, 20, 40, 60, 80), name = "Change in activated fraction\n(percentage points)") +
  scale_x_discrete(position = "top", expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0), labels = function(x)
    parse(text = ifelse(x == "All +2 SD", 'bold("All +2 SD")', sprintf('"%s"', x)))) +
  labs(x = NULL, y = NULL) + theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(), strip.placement = "outside", strip.text.y = element_blank(), panel.spacing = unit(1, "mm"),
        axis.text = element_text(colour = "black"), axis.text.x.top = element_text(angle = 45, hjust = 0),
        legend.position = "bottom", legend.key.height = unit(2.5, "mm"), legend.key.width = unit(9, "mm"))
ggsave("results/FigS2F.pdf", p, width = 110, height = 75, units = "mm")
