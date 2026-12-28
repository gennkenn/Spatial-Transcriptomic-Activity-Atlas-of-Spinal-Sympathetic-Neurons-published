## Fig 2F: fraction of c-Fos+ and of IEG+ cells in clusters 6, 7 and 8, one value per animal
##
## Usage : Rscript 03_additional_analyses/Fig2F_perAnimal_activated_fraction.R        (from the repository root)
## Input : data/SPN_metadata.csv.gz (Fos_SCT, IEG_score1)
## Output: results/Fig2F.pdf, results/stats_Fig2F.csv, results/SourceData_Fig2F.csv
##
## A cell is positive when its value is above mean + 2 SD of all 6,456 SPNs.
## Animals with fewer than 10 cells of a cluster are not used for that cluster.
## Two-sided Welch's t-test against Ctrl; Holm correction over the six comparisons (3 clusters x 2 stressors) of each measure.
## A comparison in which no animal has a positive cell has no variance: it cannot be tested, stays in the Holm family
## and is shown as "n.s.".

suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr); library(patchwork)})
source("03_additional_analyses/plot_helpers.R")
dir.create("results", showWarnings = FALSE)
MIN_CELLS <- 10
CLUSTERS  <- 6:8
CONDITIONS <- c("Ctrl", "Cold", "2DG")

cells <- read.csv(gzfile("data/SPN_metadata.csv.gz"), stringsAsFactors = FALSE)
threshold <- function(x) mean(x) + 2 * sd(x)
cat("thresholds: c-Fos", threshold(cells$Fos_SCT), " IEG score", threshold(cells$IEG_score1), "\n")
cells$cFos <- cells$Fos_SCT > threshold(cells$Fos_SCT)
cells$IEG  <- cells$IEG_score1 > threshold(cells$IEG_score1)
cat("positive cells: c-Fos", sum(cells$cFos), " IEG", sum(cells$IEG), "\n")

animal <- cells %>%
  filter(animal_id != "", !is.na(animal_id), SPN_subtype %in% CLUSTERS) %>%
  group_by(cluster = SPN_subtype, Condition, Sex, animal_id) %>%
  summarise(n_cells = n(), cFos = 100 * mean(cFos), IEG = 100 * mean(IEG), .groups = "drop") %>%
  filter(n_cells >= MIN_CELLS) %>%
  pivot_longer(c(cFos, IEG), names_to = "measure", values_to = "percent") %>%
  mutate(Condition = factor(Condition, levels = CONDITIONS), Sex = factor(Sex, levels = c("Male", "Female")))
write.csv(animal, "results/SourceData_Fig2F.csv", row.names = FALSE)

test_one <- function(ctrl, test) {
  tt <- if (sd(c(ctrl, test)) == 0) list(statistic = NA, parameter = NA, p.value = NA) else t.test(test, ctrl)
  data.frame(n_ctrl = length(ctrl), n_test = length(test), mean_ctrl = mean(ctrl), mean_test = mean(test),
             t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value)
}
stats <- expand.grid(contrast = CONDITIONS[-1], cluster = CLUSTERS, measure = c("cFos", "IEG"), stringsAsFactors = FALSE) %>%
  rowwise() %>%
  mutate(test_one(animal$percent[animal$measure == measure & animal$cluster == cluster & animal$Condition == "Ctrl"],
                  animal$percent[animal$measure == measure & animal$cluster == cluster & animal$Condition == contrast])) %>%
  group_by(measure) %>%
  mutate(p_holm = p.adjust(p, "holm", n = n()), label = ifelse(is.na(p), "n.s.", stars(p_holm))) %>%
  ungroup()
write.csv(stats, "results/stats_Fig2F.csv", row.names = FALSE)
print(as.data.frame(stats), digits = 3)

panel <- function(m, cl) {
  x <- animal %>% filter(measure == m, cluster == cl) %>% mutate(xc = as.integer(Condition)) %>%
    group_by(Condition) %>% mutate(xp = xc + spread_x(percent, 5, 0.12)) %>% ungroup()
  s <- x %>% group_by(xc) %>% summarise(mean = mean(percent), sem = sd(percent) / sqrt(n()), .groups = "drop")
  b <- stats %>% filter(measure == m, cluster == cl) %>% arrange(match(contrast, CONDITIONS)) %>%
    mutate(xend = 2:3, y = max(x$percent, 60) + c(10, 28))
  ggplot() +
    geom_col(data = s, aes(xc, mean), fill = COL_BAR, width = 0.56) +
    geom_point(data = x, aes(xp, percent, colour = Sex), size = 1.7, stroke = 0) +
    geom_errorbar(data = s, aes(xc, ymin = mean - sem, ymax = mean + sem), width = 0.2, linewidth = LWD) +
    geom_errorbar(data = s, aes(xc, ymin = mean, ymax = mean), width = 0.3, linewidth = LWD) +
    geom_segment(data = b, aes(x = 1, xend = xend, y = y, yend = y), linewidth = LWD) +
    geom_text(data = b, aes((1 + xend) / 2, y + 2, label = label), vjust = 0, size = PT / .pt) +
    scale_colour_manual(values = COL_SEX) +
    scale_x_continuous(breaks = 1:3, labels = c("Ctrl", "Cold", "2-DG"), limits = c(0.5, 3.5)) +
    scale_y_continuous(breaks = seq(0, 100, 20), limits = c(-3, 142), expand = c(0, 0)) +
    labs(x = NULL, y = if (cl == 6) c(cFos = "c-Fos+ fraction (%)", IEG = "IEG+ fraction (%)")[[m]] else NULL,
         title = if (m == "cFos") paste("Cluster", cl) else NULL) +
    theme_panel() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(size = PT, hjust = 0.5))
}
p <- wrap_plots(c(lapply(CLUSTERS, panel, m = "cFos"), lapply(CLUSTERS, panel, m = "IEG")), nrow = 2, guides = "collect")
ggsave("results/Fig2F.pdf", p, width = 150, height = 120, units = "mm")
