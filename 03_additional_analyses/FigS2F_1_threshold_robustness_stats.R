## Fig S2F, step 1: does the result of Fig 2F depend on the threshold for "activated" cells?
##
## Usage : Rscript 03_additional_analyses/FigS2F_1_threshold_robustness_stats.R        (from the repository root)
## Input : data/SPN_metadata.csv.gz (Fos_SCT, IEG_score1)
## Output: results/stats_FigS2F.csv (one row per threshold x cluster x stressor), results/SourceData_FigS2F.csv (per animal)
##
## Thresholds: mean + 1, 2 or 3 SD of control SPNs or of all SPNs (the paper uses all SPNs, 2 SD), for normalised c-Fos and the IEG score.
## Statistics as in Fig 2F: per-animal fractions (animals with >= 10 cells of the cluster), two-sided Welch's t-test against Ctrl,
## Holm correction over the six comparisons of each threshold.

suppressPackageStartupMessages({library(dplyr)})
dir.create("results", showWarnings = FALSE)
MIN_CELLS <- 10
CLUSTERS  <- 6:8

cells <- read.csv(gzfile("data/SPN_metadata.csv.gz"), stringsAsFactors = FALSE)
stopifnot(nrow(cells) == 6456)
rules <- expand.grid(k = 1:3, ref = c("ctrl", "all"), block = c("cFos", "IEG"), stringsAsFactors = FALSE)
column <- c(cFos = "Fos_SCT", IEG = "IEG_score1")

one_rule <- function(i) {
  r <- rules[i, ]; value <- cells[[column[[r$block]]]]
  base <- if (r$ref == "all") value else value[cells$Condition == "Ctrl"]
  threshold <- mean(base) + r$k * sd(base)
  animal <- cells %>% mutate(positive = value > threshold) %>%
    filter(!is.na(animal_id), animal_id != "", SPN_subtype %in% CLUSTERS) %>%
    group_by(animal_id, Condition, Sex, cluster = SPN_subtype) %>%
    summarise(n_cells = n(), activated_fraction = mean(positive), .groups = "drop") %>%
    filter(n_cells >= MIN_CELLS) %>% mutate(block = r$block, ref = r$ref, k = r$k)
  test <- expand.grid(stressor = c("Cold", "2DG"), cluster = CLUSTERS, stringsAsFactors = FALSE) %>% rowwise() %>%
    mutate({
      a <- animal$activated_fraction[animal$cluster == cluster & animal$Condition == "Ctrl"]
      b <- animal$activated_fraction[animal$cluster == cluster & animal$Condition == stressor]
      data.frame(n_ctrl = length(a), n_test = length(b), diff_points = 100 * (mean(b) - mean(a)),
                 p = if (sd(c(a, b)) == 0) NA else t.test(b, a)$p.value)   # NA: no positive cell in either group
    }) %>% ungroup() %>%
    mutate(p_holm = p.adjust(p, "holm", n = n()), block = r$block, ref = r$ref, k = r$k, threshold = threshold,
           n_positive_SPNs = sum(value > threshold))
  list(animal = animal, test = test)
}
res <- lapply(seq_len(nrow(rules)), one_rule)
stats <- bind_rows(lapply(res, `[[`, "test"))
write.csv(stats, "results/stats_FigS2F.csv", row.names = FALSE)
write.csv(bind_rows(lapply(res, `[[`, "animal")), "results/SourceData_FigS2F.csv", row.names = FALSE)
print(as.data.frame(stats), digits = 3)
