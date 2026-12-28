## Fig S1I: k-means clustering of the 18 SPN subtypes by their rostrocaudal distribution (4 groups, as in Fig 1E and 1F)
##
## Usage : Rscript 03_additional_analyses/FigS1I_kmeans_rostrocaudal.R        (from the repository root)
## Input : data/SPN_metadata.csv.gz
## Output: results/FigS1I.pdf, results/SourceData_FigS1I.csv
## Note  : written for this repository from the figure legend, because the original call was not saved.
##         It gives the groups and the coordinates of the published panel.

library(cluster)
dir.create("results", showWarnings = FALSE)
SEGMENTS <- c("T1-4", "T5-7", "T8-10", "T11-13", "L1-3", "L45", "L6S1", "S2-4")

meta <- read.csv(gzfile("data/SPN_metadata.csv.gz"), stringsAsFactors = FALSE)
prop <- unclass(prop.table(table(meta$SPN_subtype, factor(meta$segments, levels = SEGMENTS)), margin = 1))

set.seed(123)
km <- kmeans(prop, centers = 4, nstart = 50)
pattern <- tapply(meta$population, meta$SPN_subtype, function(x) x[1])   # the groups shown in Fig 1E and 1F
print(table(kmeans = km$cluster, pattern = pattern))
stopifnot(length(unique(paste(km$cluster, pattern))) == 4)

write.csv(data.frame(SPN_subtype = rownames(prop), kmeans_cluster = km$cluster, pattern = pattern, prop, check.names = FALSE),
          "results/SourceData_FigS1I.csv", row.names = FALSE)
pdf("results/FigS1I.pdf", width = 5, height = 5)
clusplot(prop, km$cluster, color = TRUE, shade = TRUE, labels = 2, lines = 0, main = NULL, sub = NULL)
invisible(dev.off())
