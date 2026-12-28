## Fig S2H: which SPN subtypes make up the c-Fos+ cells of each spinal segment
##
## Usage : Rscript 03_additional_analyses/FigS2H_cFos_composition_by_segment.R        (from the repository root)
## Input : data/SPN_metadata.csv.gz (Fos_SCT)
## Output: results/FigS2H.pdf/.eps/.svg/.png, results/SourceData_FigS2H.csv
## c-Fos+ is defined as in Fig 2: normalised Fos > mean + 2 SD of all SPNs (= 1.590272).
library(dplyr)
library(tidyr)
library(ggplot2)
dir.create("results", showWarnings = FALSE)

segment_levels <- c("T1-4", "T5-7", "T8-10", "T11-13", "L1-3", "L45", "L6S1", "S2-4")
segment_labels <- c("T1\u20134", "T5\u20137", "T8\u201310", "T11\u201313", "L1\u20133",
                    "L4\u20135", "L6\u2013S1", "S2\u20134")
min_n <- 10   # a bar is drawn only when the segment has at least this many c-Fos+ SPNs

df <- read.csv(gzfile("data/SPN_metadata.csv.gz"), stringsAsFactors = FALSE) %>% rename(Fos = Fos_SCT)

# c-Fos+ threshold (calculated over all SPNs)
fos_threshold <- mean(df$Fos, na.rm = TRUE) + 2 * sd(df$Fos, na.rm = TRUE)
cat("Fos threshold =", fos_threshold, "\n")

df <- df %>%
  mutate(
    Fos_positive = Fos > fos_threshold,
    Group = case_when(
      SPN_subtype == 6 ~ "Cluster 6",
      SPN_subtype == 7 ~ "Cluster 7",
      SPN_subtype == 8 ~ "Cluster 8",
      SPN_subtype == 5 ~ "Cluster 5",
      SPN_subtype == 9 ~ "Cluster 9",
      TRUE ~ "Others"
    )
  )
cat("c-Fos+ SPNs =", sum(df$Fos_positive), "/", nrow(df), "\n")

# number of c-Fos+ SPNs per condition x segment x group (source data, all conditions)
count_df <- df %>%
  filter(!is.na(segments), segments %in% segment_levels) %>%
  mutate(
    segments = factor(segments, levels = segment_levels),
    Condition = factor(Condition, levels = c("Ctrl", "Cold", "2DG")),
    Group = factor(Group, levels = c("Others", "Cluster 9", "Cluster 5", "Cluster 8", "Cluster 7", "Cluster 6"))
  ) %>%
  group_by(Condition, segments, Group, .drop = FALSE) %>%
  summarise(Fos_positive = sum(Fos_positive), Total_cells = n(), .groups = "drop") %>%
  group_by(Condition, segments) %>%
  mutate(
    Fos_positive_segment = sum(Fos_positive),
    SPN_segment = sum(Total_cells),
    Percent = ifelse(Fos_positive_segment > 0, 100 * Fos_positive / Fos_positive_segment, NA_real_)
  ) %>%
  ungroup()

write.csv(count_df, "results/SourceData_FigS2H.csv", row.names = FALSE)

# bars: Cold and 2-DG, segments with >= min_n c-Fos+ SPNs
bar_df <- count_df %>%
  filter(Condition %in% c("Cold", "2DG"), Fos_positive_segment >= min_n) %>%
  mutate(Condition = droplevels(Condition))

pos_df <- bar_df %>%
  distinct(Condition, segments, Fos_positive_segment) %>%
  arrange(Condition, segments) %>%
  mutate(xpos = row_number() + 0.7 * (as.integer(Condition) - 1),
         seg_label = segment_labels[as.integer(segments)])
bar_df <- left_join(bar_df, pos_df, by = c("Condition", "segments", "Fos_positive_segment"))

grp_df <- pos_df %>%
  group_by(Condition) %>%
  summarise(x0 = min(xpos) - 0.4, x1 = max(xpos) + 0.4, xm = mean(range(xpos)), .groups = "drop") %>%
  mutate(label = c(Cold = "Cold", `2DG` = "2-DG")[as.character(Condition)])

# pdf() draws "-" as a minus sign; make_plot("\u00ad") gives a true hyphen in the PDF,
# make_plot("-") is for the screen / PNG devices
make_plot <- function(hy = "-") {
grp_df$label <- sub("-", hy, grp_df$label, fixed = TRUE)
ggplot(bar_df, aes(x = xpos, y = Percent, fill = Group)) +
  geom_col(width = 0.7) +
  geom_text(data = pos_df, aes(x = xpos, y = 101.5, label = Fos_positive_segment),
            inherit.aes = FALSE, size = 3.1, vjust = 0) +
  geom_segment(data = grp_df, aes(x = x0, xend = x1, y = 112, yend = 112),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = grp_df, aes(x = xm, y = 114.5, label = label),
            inherit.aes = FALSE, size = 4.2, vjust = 0) +
  scale_x_continuous(breaks = pos_df$xpos, labels = pos_df$seg_label,
                     expand = expansion(add = 0.6)) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 100), clip = "off") +
  scale_fill_manual(
    values = c(
      "Cluster 6" = "#0768AB",
      "Cluster 7" = "#D35A93",
      "Cluster 8" = "#EA5514",
      "Cluster 5" = "grey35",    # clusters 5 and 9: grey scale
      "Cluster 9" = "grey60",
      "Others"    = "grey88"
    ),
    breaks = c("Cluster 6", "Cluster 7", "Cluster 8", "Cluster 5", "Cluster 9", "Others"),
    labels = c(
      expression(paste("Cluster 6 (", italic("Crh"), "+)")),
      expression(paste("Cluster 7 (", italic("Nts"), "+", italic("Nos1")^"low", ")")),
      expression(paste("Cluster 8 (", italic("Palld"), "+)")),
      "Cluster 5",
      "Cluster 9",
      "Others"
    )
  ) +
  theme_classic(base_size = 12) +
  labs(x = NULL, y = bquote(paste("% of ", italic(.(paste0("c", hy, "Fos"))), "+ SPNs")), fill = NULL) +
  theme(
    axis.text.x = element_text(size = 11, colour = "black", angle = 45, hjust = 1),
    axis.text.y = element_text(size = 12, colour = "black"),
    axis.title.y = element_text(size = 12),
    axis.line = element_line(linewidth = 0.4, colour = "black"),
    axis.ticks = element_line(linewidth = 0.4, colour = "black"),
    legend.text = element_text(size = 11, hjust = 0),
    legend.key.size = unit(0.4, "cm"),
    legend.key.spacing.y = unit(3, "pt"),
    plot.margin = margin(t = 34, r = 4, b = 4, l = 4)
  )
}
p <- make_plot("-")

# vector output (text stays editable text; Helvetica is referenced, not outlined)
fig_w <- 6.6; fig_h <- 3.3
pdf("results/FigS2H.pdf", width = fig_w, height = fig_h,
    encoding = "WinAnsi", useDingbats = FALSE, useKerning = FALSE)
print(make_plot("\u00ad"))
dev.off()
postscript("results/FigS2H.eps", width = fig_w, height = fig_h,
           horizontal = FALSE, onefile = FALSE, paper = "special",
           family = "Helvetica", encoding = "WinAnsi", useKerning = FALSE)
print(make_plot("\u00ad"))
dev.off()
if (requireNamespace("svglite", quietly = TRUE)) {
  svg_file <- "results/FigS2H.svg"
  ggsave(svg_file, p, device = svglite::svglite, width = fig_w, height = fig_h,
         fix_text_size = FALSE)
  # on Linux the sans font is Liberation Sans (same metrics as Arial): name it Arial
  writeLines(gsub("Liberation Sans", "Arial", readLines(svg_file), fixed = TRUE), svg_file)
} else {
  cat("svglite is not installed: SVG not written\n")
}
tryCatch(
  ggsave("results/FigS2H.png", p, width = fig_w, height = fig_h, dpi = 300),
  error = function(e) cat("png device not available:", conditionMessage(e), "\n")
)
print(as.data.frame(pos_df))
