## Fig 1K: SPNs per section by spinal segment and sex.  Fig 1M: clusters 12 and 15, cells per L1-3 section.
##
## Usage : Rscript 03_additional_analyses/Fig1K_1M_SPN_per_section.R        (from the repository root)
##         Run Fig1L_sex_difference_heatmap.py first: the adjusted p values of Fig 1M are those of Fig 1L.
## Input : data/SPN_metadata.csv.gz, results/stats_Fig1L.csv
## Output: results/Fig1K.pdf, results/Fig1M.pdf, results/stats_Fig1K.csv, results/SourceData_Fig1K.csv, results/SourceData_Fig1M.csv
##
## The animal is the unit (9 males, 9 females). Per animal and segment: cells / sections that contain at least one SPN.
## Two-sided Welch's t-test. Fig 1K: Holm correction over the 6 segments shown. Fig 1M: over the 46 combinations of Fig 1L.
## Animals without SPNs in a segment have no value there (n is printed in the bars).

suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr)})
source("03_additional_analyses/plot_helpers.R")
if (!file.exists("results/stats_Fig1L.csv")) stop("Run Fig1L_sex_difference_heatmap.py first.")

cells <- read.csv(gzfile("data/SPN_metadata.csv.gz"), stringsAsFactors = FALSE) %>%
  filter(!is.na(sections), sections != "") %>%
  mutate(Sex = factor(Sex, levels = c("Male", "Female")))

## one panel: Male and Female bars side by side in each group
draw <- function(dat, labels, ylab, ymax, step) {
  dat <- dat %>% mutate(xc = as.integer(group) + ifelse(Sex == "Male", -0.22, 0.22)) %>%
    group_by(group, Sex) %>% mutate(xp = xc + spread_x(value, ymax * 0.035, 0.07)) %>% ungroup()
  s <- dat %>% group_by(group, Sex, xc) %>%
    summarise(n = n(), mean = mean(value), sem = sd(value) / sqrt(n()), .groups = "drop")
  b <- dat %>% group_by(group) %>% summarise(y = max(value) + ymax * 0.05, .groups = "drop") %>%
    mutate(x = as.integer(group), label = labels[as.character(group)])
  ggplot() +
    geom_col(data = s, aes(xc, mean), fill = COL_BAR, width = 0.36) +
    geom_point(data = dat, aes(xp, value, colour = Sex), size = 1.7, stroke = 0) +
    geom_errorbar(data = s, aes(xc, ymin = mean - sem, ymax = mean + sem), width = 0.16, linewidth = LWD) +
    geom_errorbar(data = s, aes(xc, ymin = mean, ymax = mean), width = 0.16, linewidth = LWD) +
    geom_text(data = s, aes(xc, ymax * 0.012, label = n), vjust = 0, size = PT / .pt) +
    geom_segment(data = b, aes(x = x - 0.3, xend = x + 0.3, y = y, yend = y), linewidth = LWD) +
    geom_text(data = b, aes(x, y + ymax * 0.015, label = label), vjust = 0, size = PT / .pt) +
    scale_colour_manual(values = COL_SEX) +
    scale_x_continuous(breaks = seq_along(levels(dat$group)), labels = levels(dat$group)) +
    scale_y_continuous(breaks = seq(0, ymax, step), limits = c(0, ymax * 1.05), expand = c(0, 0)) +
    labs(x = NULL, y = ylab) + theme_panel() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

## ---- Fig 1K
SEGMENTS <- c("T1-4", "T5-7", "T8-10", "T11-13", "L1-3", "S2-4")
K <- cells %>% filter(segments %in% SEGMENTS) %>%
  group_by(Condition, Sex, animal_id, segments) %>%
  summarise(n_SPN = n(), n_sections = n_distinct(sections), .groups = "drop") %>%
  mutate(value = n_SPN / n_sections, group = factor(segments, levels = SEGMENTS))
statK <- K %>% group_by(group) %>%
  summarise(n_M = sum(Sex == "Male"), n_F = sum(Sex == "Female"),
            mean_M = mean(value[Sex == "Male"]), mean_F = mean(value[Sex == "Female"]),
            p = t.test(value[Sex == "Male"], value[Sex == "Female"])$p.value, .groups = "drop") %>%
  mutate(ratio_M_over_F = mean_M / mean_F, p_holm = p.adjust(p, "holm"), label = stars(p_holm))
write.csv(statK, "results/stats_Fig1K.csv", row.names = FALSE)
write.csv(select(K, -group, SPN_per_section = value), "results/SourceData_Fig1K.csv", row.names = FALSE)
ggsave("results/Fig1K.pdf", draw(K, setNames(statK$label, statK$group), "SPNs per section", 20, 5),
       width = 90, height = 62, units = "mm")
print(as.data.frame(statK), digits = 3)

## ---- Fig 1M
L <- cells %>% filter(segments == "L1-3")
M <- L %>% group_by(Condition, Sex, animal_id) %>%
  summarise(n_sections = n_distinct(sections), `Cluster 12` = sum(SPN_subtype == 12), `Cluster 15` = sum(SPN_subtype == 15),
            .groups = "drop") %>%
  pivot_longer(starts_with("Cluster"), names_to = "group", values_to = "n_cells") %>%
  mutate(group = factor(group), value = n_cells / n_sections)
statL <- read.csv("results/stats_Fig1L.csv") %>% filter(segment == "L1-3", cluster %in% c(12, 15))
labM <- setNames(ifelse(statL$p_holm < 0.05, stars(statL$p_holm), sprintf("p = %.2f", statL$p_holm)), paste("Cluster", statL$cluster))
write.csv(rename(M, cluster = group, cells_per_section = value), "results/SourceData_Fig1M.csv", row.names = FALSE)
ggsave("results/Fig1M.pdf", draw(M, labM, "Cells per L1-3 section", 4, 1), width = 62, height = 62, units = "mm")
print(statL[, c("cluster", "mean_M", "mean_F", "p", "p_holm")], digits = 3)
