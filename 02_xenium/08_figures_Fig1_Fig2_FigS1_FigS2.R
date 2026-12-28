# 08  Panels drawn directly from the annotated SPN object:
#     Fig 1B, 1D, 1E, 1F | Fig 2C, 2D, 2E, 2G, 2H | Fig S1C, S1D, S1E, S1J | Fig S2B, S2D, S2E, S2G
# Needs the object saved by 04 (and by 07 for Fig S1E). Other panels: see the table in README.md.
# c-Fos+  : SCT-normalised Fos > 1.590272  (mean + 2 SD of all 6,456 SPNs)
# IEG+    : IEG module score > 0.9756509  (mean + 2 SD of all 6,456 SPNs)

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)

merged.obj_SPN_woQIHLPS_afterQC3 <- readRDS("merged.obj_SPN_woQIHLPS_afterQC3.rds")
DefaultAssay(merged.obj_SPN_woQIHLPS_afterQC3) <- "SCT"
Idents(merged.obj_SPN_woQIHLPS_afterQC3) <- "SPN_subtype"

# Fig 1B, right: SPN subtypes
DimPlot(merged.obj_SPN_woQIHLPS_afterQC3, label =T)

# Fig 1D
markers.to.plot =  c("Chat","Nos1","Ccdc3", "Npffr2", "Trpc3", "Gfra2", "Ccbe1", "Crh", "Nts", "Palld",
                     "Il1r1", "Mamdc2", "Penk", "Phldb2", "Sst", "Calb2", "Reln")
DotPlot(
  merged.obj_SPN_woQIHLPS_afterQC3,
  features = markers.to.plot,
  cols = c("white","tomato2")
) +
  coord_flip()


# Fig 1E
prop_cluster <- prop.table(x=table(merged.obj_SPN_woQIHLPS_afterQC3@meta.data$segments,merged.obj_SPN_woQIHLPS_afterQC3@active.ident), margin =2)
# write.csv(prop_cluster,"prop_cluster.csv")
Cluster_name = factor(colnames(prop_cluster), levels=colnames(prop_cluster))    # To order as I want, making a factor object for the cluster
prop_cluster_df <- data.frame(Cluster=Cluster_name,S2_4=prop_cluster["S2-4",],L6S1=prop_cluster["L6S1",],L45=prop_cluster["L45",], L1_3=prop_cluster["L1-3",],T11_13=prop_cluster["T11-13",], T8_10=prop_cluster["T8-10",], T5_7=prop_cluster["T5-7",],T1_4=prop_cluster["T1-4",])
prop_cluster_df2 <- tidyr::gather(prop_cluster_df, key=Sample, value=Proportion, -Cluster, factor_key = TRUE)
# ヒートマップ描画
ggplot(prop_cluster_df2, aes(x = Cluster, y = Sample, fill = Proportion)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "white", high = "tomato2") +
  labs(x = "Clusters", y = "Segments", fill = "Proportion") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

# Fig 1F
DimPlot(merged.obj_SPN_woQIHLPS_afterQC3, label =T, group.by="population")


# Fig S1C
DimPlot(merged.obj_SPN_woQIHLPS_afterQC3, label =T, split.by = "ConditionSex")

# Fig S1D
#Conditionごとの各細胞腫の割合
df<-table(merged.obj_SPN_woQIHLPS_afterQC3@meta.data$SPN_subtype,merged.obj_SPN_woQIHLPS_afterQC3@meta.data$ConditionSex)
df <- as.data.frame(df) 
# データを整形（長い形式に変換）
df_long <- df %>%
  rownames_to_column("SPN_subtype") 
# 各Condition内で割合を計算
df_long <- df_long %>%
  group_by(Var2) %>%
  mutate(Fraction = Freq / sum(Freq))
df_long


# 割合の棒グラフを描画
ggplot(df_long, aes(x = Var2, y = Fraction, fill = Var1)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  labs(
    x = "Condition",
    y = "Proportion of SPNs"
  ) +
  theme_minimal()

# Fig S1E (predicted.celltype comes from 07_RCTD_FigS1E_S1F.Rmd)
DimPlot(merged.obj_SPN_woQIHLPS_afterQC3, label =T, group.by = "predicted.celltype")


# Fig S1J
FeaturePlot(merged.obj_SPN_woQIHLPS_afterQC3, features = c("Cartpt"), col=c("aquamarine", "tomato2"),pt.size=0.5)


# Fig 2C
FeaturePlot(merged.obj_SPN_woQIHLPS_afterQC3, features = c("Fos"), col=c("aquamarine", "tomato2"),pt.size=0.5, split.by = "Condition")

# Fig 2D

FeaturePlot(merged.obj_SPN_woQIHLPS_afterQC3, features = c("Nos1"), col=c("aquamarine", "tomato2"),pt.size=0.5)
FeaturePlot(merged.obj_SPN_woQIHLPS_afterQC3, features = c("Nts"), col=c("aquamarine", "tomato2"),pt.size=0.5)
FeaturePlot(merged.obj_SPN_woQIHLPS_afterQC3, features = c("Crh"), col=c("aquamarine", "tomato2"),pt.size=0.5)
FeaturePlot(merged.obj_SPN_woQIHLPS_afterQC3, features = c("Palld"), col=c("aquamarine", "tomato2"),pt.size=0.5)


# Fig 2E, c-Fos

# metadata取得
meta_df <- merged.obj_SPN_woQIHLPS_afterQC3@meta.data

# cluster情報追加
meta_df$Cluster <- Idents(merged.obj_SPN_woQIHLPS_afterQC3)

# Fos発現量取得
DefaultAssay(merged.obj_SPN_woQIHLPS_afterQC3)<-"SCT"
meta_df$Fos <- FetchData(
  merged.obj_SPN_woQIHLPS_afterQC3,
  vars = "Fos"
)[,1]

# 集計
dot_df <- meta_df %>%
  group_by(Cluster, Condition) %>%
  summarise(
    Mean_Fos = mean(Fos, na.rm = TRUE),
    Fos_Positive = mean(Fos > 1.590272, na.rm = TRUE),
    .groups = "drop"
  )

dot_df$Condition <- factor(
  dot_df$Condition,
  levels = c("Ctrl", "Cold","2DG")
)
# DotPlot風描画
ggplot(
  dot_df,
  aes(
    x = Cluster,
    y = Condition
  )
) +
  scale_size(
    range = c(2,12)
  ) +
  geom_point(
    aes(
      size = Fos_Positive,
      color = Mean_Fos
    )
  ) +
  scale_color_gradient(
    low = "aquamarine",
    high = "tomato"
  ) +
  theme_bw() +
  labs(
    size = "Fos+ proportion",
    color = "Mean Fos"
  )


# Fig 2E, IEG score

# metadata取得
meta_df <- merged.obj_SPN_woQIHLPS_afterQC3@meta.data

# Cluster情報追加
meta_df$Cluster <- Idents(merged.obj_SPN_woQIHLPS_afterQC3)

# IEG_score1取得
meta_df$IEG_score1 <- FetchData(
  merged.obj_SPN_woQIHLPS_afterQC3,
  vars = "IEG_score1"
)[,1]

# 集計
dot_df <- meta_df %>%
  group_by(Cluster, Condition) %>%
  summarise(
    Mean_IEG = mean(IEG_score1, na.rm = TRUE),
    IEG_Positive = mean(IEG_score1 > 0.9756509, na.rm = TRUE),
    .groups = "drop"
  )

# DotPlot風描画
ggplot(
  dot_df,
  aes(
    x = Cluster,
    y = Condition
  )
) +
  geom_point(
    aes(
      size = IEG_Positive,
      color = Mean_IEG
    )
  ) +
  scale_color_gradient(
    low = "aquamarine",
    high = "tomato"
  ) +
  scale_size(range = c(2, 12)) +
  theme_bw() +
  labs(
    size = "IEG_score1 positive proportion",
    color = "Mean IEG_score1"
  )


# Fig S2E, c-Fos
meta_df$Fos <- FetchData(merged.obj_SPN_woQIHLPS_afterQC3, vars = "Fos")[, 1]
dot_df <- meta_df %>%
  group_by(Cluster, ConditionSex) %>%
  summarise(
    Mean_Fos = mean(Fos, na.rm = TRUE),
    Fos_Positive = mean(Fos > 1.590272, na.rm = TRUE),
    .groups = "drop"
  )
dot_df$ConditionSex <- factor(
  dot_df$ConditionSex,
  levels = c("CtrlM", "ColdM","2DGM","CtrlF", "ColdF","2DGF")
)
dot_df_sub <- dot_df %>%
  filter(Cluster %in% c(6, 7, 8))


ggplot(
  dot_df_sub,
  aes(
    x = factor(Cluster),
    y = ConditionSex
  )
) +
  geom_point(
    aes(
      size = Fos_Positive,
      color = Mean_Fos
    )
  ) +
  scale_color_gradient(
    low = "aquamarine",
    high = "tomato"
  ) +
  scale_size(range = c(2, 12)) +
  theme_bw()


# Fig S2E, IEG score
dot_df <- meta_df %>%
  group_by(Cluster, ConditionSex) %>%
  summarise(
    Mean_IEG = mean(IEG_score1, na.rm = TRUE),
    IEG_Positive = mean(IEG_score1 > 0.9756509, na.rm = TRUE),
    .groups = "drop"
  )
dot_df$ConditionSex <- factor(
  dot_df$ConditionSex,
  levels = c("CtrlM", "ColdM","2DGM","CtrlF", "ColdF","2DGF")
)
dot_df_sub <- dot_df %>%
  filter(Cluster %in% c(6, 7, 8))

ggplot(
  dot_df_sub,
  aes(
    x = factor(Cluster),
    y = ConditionSex
  )
) +
  geom_point(
    aes(
      size = IEG_Positive,
      color = Mean_IEG
    )
  ) +
  scale_color_gradient(
    low = "aquamarine",
    high = "tomato"
  ) +
  scale_size(range = c(2, 12)) +
  theme_bw()


# Fig 2G and Fig S2G: a segment that holds fewer than 5% of all SPNs of a cluster is shown in grey
seg_share <- prop.table(table(
  Cluster  = Idents(merged.obj_SPN_woQIHLPS_afterQC3),
  segments = merged.obj_SPN_woQIHLPS_afterQC3$segments, useNA = "ifany"), margin = 1)
grey_out <- function(heat, value) {
  share <- mapply(function(cl, sg) seg_share[cl, sg], as.character(heat$Cluster), as.character(heat$segments))
  heat[[value]][share < 0.05] <- NA
  heat
}

# Fig 2G, c-Fos

# metadata取得
meta_df <- merged.obj_SPN_woQIHLPS_afterQC3@meta.data

# cluster情報追加
meta_df$Cluster <- Idents(merged.obj_SPN_woQIHLPS_afterQC3)

# Fos発現量追加
meta_df$Fos <- FetchData(
  merged.obj_SPN_woQIHLPS_afterQC3,
  vars = "Fos"
)[,1]

# 必要なclusterとsegmentだけ抽出
plot_df <- meta_df %>%
  filter(
    Cluster %in% c(6,7,8),
    segments %in% c(
      "T1-4",
      "T5-7",
      "T8-10",
      "T11-13",
      "L1-3"
    )
  )

# ConditionSex → Conditionへ変換
plot_df$Condition <- dplyr::case_when(
  grepl("^Ctrl", plot_df$ConditionSex) ~ "Ctrl",
  grepl("^Cold", plot_df$ConditionSex) ~ "Cold",
  grepl("^2DG",  plot_df$ConditionSex) ~ "2DG"
)

# Fos+割合計算
heat_df <- plot_df %>%
  group_by(Cluster, segments, Condition) %>%
  summarise(
    Fos_Positive = mean(Fos > 1.590272, na.rm = TRUE),
    .groups = "drop"
  )

# 順番指定
heat_df$segments <- factor(
  heat_df$segments,
  levels = rev(c(
    "T1-4",
    "T5-7",
    "T8-10",
    "T11-13",
    "L1-3"
  ))
)
heat_df$Condition <- factor(
  heat_df$Condition,
  levels = c("Ctrl","Cold","2DG")
)

# ヒートマップ
heat_df <- grey_out(heat_df, "Fos_Positive")
ggplot(
  heat_df,
  aes(
    x = Condition,
    y = segments,
    fill = Fos_Positive
  )
) +
  geom_tile(color = "white") +
  scale_fill_gradient(
    low = "white",
    high = "tomato",
    limits = c(0,1),
    na.value = "grey92"
  ) +
  facet_wrap(~Cluster) +
  theme_bw() +
  labs(
    fill = "Fos+ ratio",
    x = "Condition",
    y = "Segment"
  )


# Fig 2G, IEG score


# metadata取得
meta_df <- merged.obj_SPN_woQIHLPS_afterQC3@meta.data

# cluster情報追加
meta_df$Cluster <- Idents(merged.obj_SPN_woQIHLPS_afterQC3)

# 必要なclusterとsegmentだけ抽出
plot_df <- meta_df %>%
  filter(
    Cluster %in% c(6,7,8),
    segments %in% c(
      "T1-4",
      "T5-7",
      "T8-10",
      "T11-13",
      "L1-3"
    )
  )

# ConditionSex → Conditionへ変換
plot_df$Condition <- dplyr::case_when(
  grepl("^Ctrl", plot_df$ConditionSex) ~ "Ctrl",
  grepl("^Cold", plot_df$ConditionSex) ~ "Cold",
  grepl("^2DG",  plot_df$ConditionSex) ~ "2DG"
)

# IEG+割合計算
heat_df <- plot_df %>%
  group_by(Cluster, segments, Condition) %>%
  summarise(
    IEG_Positive = mean(IEG_score1 > 0.9756509, na.rm = TRUE),
    .groups = "drop"
  )

# 順番指定
heat_df$segments <- factor(
  heat_df$segments,
  levels = rev(c(
    "T1-4",
    "T5-7",
    "T8-10",
    "T11-13",
    "L1-3"
  ))
)

heat_df$Condition <- factor(
  heat_df$Condition,
  levels = c("Ctrl","Cold","2DG")
)

# ヒートマップ
heat_df <- grey_out(heat_df, "IEG_Positive")
ggplot(
  heat_df,
  aes(
    x = Condition,
    y = segments,
    fill = IEG_Positive
  )
) +
  geom_tile(color = "white") +
  scale_fill_gradient(
    low = "white",
    high = "tomato",
    limits = c(0,1),
    na.value = "grey92"
  ) +
  facet_wrap(~Cluster) +
  theme_bw() +
  labs(
    fill = "IEG+ ratio",
    x = "Condition",
    y = "Segment"
  )

# Fig 2H
# cFos+ SPNの絶対数を棒グラフ化する

obj <- merged.obj_SPN_woQIHLPS_afterQC3

DefaultAssay(obj) <- "SCT"

# 表示するsegment
segment_levels <- c(
  "T1-4",
  "T5-7",
  "T8-10",
  "T11-13"
)

# SCT data layerから取得
df <- FetchData(
  object = obj,
  vars = c(
    "Fos",
    "segments",
    "Condition",
    "SPN_subtype"
  ),
  layer = "data"
)

# Fos+の閾値（全細胞で計算）
fos_threshold <- mean(df$Fos, na.rm = TRUE) +
  2 * sd(df$Fos, na.rm = TRUE)

cat("Fos threshold =", fos_threshold, "\n")

# Fos+判定
df <- df %>%
  mutate(
    Fos_positive = Fos > fos_threshold,
    segments = factor(
      segments,
      levels = segment_levels
    )
  )

# Cluster6のみ集計
count_df_cl6 <- df %>%
  filter(
    SPN_subtype == 6,
    Condition %in% c("Cold", "2DG"),
    segments %in% segment_levels,
    !is.na(segments)
  ) %>%
  group_by(Condition, segments) %>%
  summarise(
    Total_cells = n(),
    Fos_positive = sum(Fos_positive),
    .groups = "drop"
  ) %>%
  mutate(
    Fos_negative = Total_cells - Fos_positive
  ) %>%
  select(
    Condition,
    segments,
    Fos_positive,
    Fos_negative
  ) %>%
  pivot_longer(
    cols = c(Fos_positive, Fos_negative),
    names_to = "CellType",
    values_to = "Cell_number"
  )

########################
# Cold
########################
p_cold <- ggplot(
  filter(count_df_cl6, Condition == "Cold"),
  aes(
    x = segments,
    y = Cell_number,
    fill = CellType
  )
) +
  geom_col(width = 0.7) +
  scale_fill_manual(
    values = c(
      Fos_positive = "tomato2",
      Fos_negative = "grey80"
    ),
    labels = c(
      Fos_positive = "Fos+",
      Fos_negative = "Fos−"
    )
  ) +
  theme_classic() +
  labs(
    title = "Cluster 6 : Cold",
    x = "Segment",
    y = "Cell number",
    fill = NULL
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

p_cold
########################
# 2DG
########################

p_2dg <- ggplot(
  filter(count_df_cl6, Condition == "2DG"),
  aes(
    x = segments,
    y = Cell_number,
    fill = CellType
  )
) +
  geom_col(width = 0.7) +
  scale_fill_manual(
    values = c(
      Fos_positive = "tomato2",
      Fos_negative = "grey80"
    ),
    labels = c(
      Fos_positive = "Fos+",
      Fos_negative = "Fos−"
    )
  ) +
  theme_classic() +
  labs(
    title = "Cluster 6 : 2DG",
    x = "Segment",
    y = "Cell number",
    fill = NULL
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

p_2dg


# Fig S2B
FeaturePlot(merged.obj_SPN_woQIHLPS_afterQC3, features = c("IEG_score1"), col=c("aquamarine", "tomato2"),split.by="Condition",pt.size=0.5)


# Fig S2D
FeaturePlot(merged.obj_SPN_woQIHLPS_afterQC3, features = c("Fos"), col=c("aquamarine", "tomato2"),split.by="ConditionSex",pt.size=0.5)


# Fig S2G, left: c-Fos

# metadata取得
meta_df <- merged.obj_SPN_woQIHLPS_afterQC3@meta.data

# cluster情報追加
meta_df$Cluster <- Idents(merged.obj_SPN_woQIHLPS_afterQC3)

# Fos発現量追加
meta_df$Fos <- FetchData(merged.obj_SPN_woQIHLPS_afterQC3, vars = "Fos")[, 1]

# 必要なclusterとsegmentだけ抽出
plot_df <- meta_df %>%
  filter(
    Cluster %in% c(6,7,8),
    segments %in% c(
      "T1-4",
      "T5-7",
      "T8-10",
      "T11-13",
      "L1-3"
    )
  )

# Condition作成
plot_df$Condition <- dplyr::case_when(
  grepl("^Ctrl", plot_df$ConditionSex) ~ "Ctrl",
  grepl("^Cold", plot_df$ConditionSex) ~ "Cold",
  grepl("^2DG",  plot_df$ConditionSex) ~ "2DG"
)

# sex作成
plot_df$Sex <- dplyr::case_when(
  grepl("F$", plot_df$ConditionSex) ~ "Female",
  grepl("M$", plot_df$ConditionSex) ~ "Male"
)

# Fos+割合計算
heat_df <- plot_df %>%
  group_by(Cluster, Sex, segments, Condition) %>%
  summarise(
    Fos_Positive = mean(
      Fos > 1.590272,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

# 順番指定
heat_df$segments <- factor(
  heat_df$segments,
  levels = rev(c(
    "T1-4",
    "T5-7",
    "T8-10",
    "T11-13",
    "L1-3"
  ))
)

heat_df$Condition <- factor(
  heat_df$Condition,
  levels = c("Ctrl","Cold","2DG")
)

heat_df$Sex <- factor(
  heat_df$Sex,
  levels = c("Female","Male")
)

# ヒートマップ
heat_df <- grey_out(heat_df, "Fos_Positive")
ggplot(
  heat_df,
  aes(
    x = Condition,
    y = segments,
    fill = Fos_Positive
  )
) +
  geom_tile(color = "white") +
  scale_fill_gradient(
    low = "white",
    high = "tomato",
    limits = c(0,1),
    na.value = "grey92"
  ) +
  facet_grid(
    Sex ~ Cluster
  ) +
  theme_bw() +
  labs(
    fill = "Fos+ ratio",
    x = "Condition",
    y = "Segment"
  )


# Fig S2G, right: IEG score

# metadata取得
meta_df <- merged.obj_SPN_woQIHLPS_afterQC3@meta.data

# cluster情報追加
meta_df$Cluster <- Idents(merged.obj_SPN_woQIHLPS_afterQC3)

# 必要なclusterとsegmentだけ抽出
plot_df <- meta_df %>%
  filter(
    Cluster %in% c(6,7,8),
    segments %in% c(
      "T1-4",
      "T5-7",
      "T8-10",
      "T11-13",
      "L1-3"
    )
  )

# Condition作成
plot_df$Condition <- dplyr::case_when(
  grepl("^Ctrl", plot_df$ConditionSex) ~ "Ctrl",
  grepl("^Cold", plot_df$ConditionSex) ~ "Cold",
  grepl("^2DG",  plot_df$ConditionSex) ~ "2DG"
)

# sex作成
plot_df$Sex <- dplyr::case_when(
  grepl("F$", plot_df$ConditionSex) ~ "Female",
  grepl("M$", plot_df$ConditionSex) ~ "Male"
)

# IEG+割合計算
heat_df <- plot_df %>%
  group_by(Cluster, Sex, segments, Condition) %>%
  summarise(
    IEG_Positive = mean(
      IEG_score1 > 0.9756509,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

# 順番指定
heat_df$segments <- factor(
  heat_df$segments,
  levels = rev(c(
    "T1-4",
    "T5-7",
    "T8-10",
    "T11-13",
    "L1-3"
  ))
)

heat_df$Condition <- factor(
  heat_df$Condition,
  levels = c("Ctrl","Cold","2DG")
)

heat_df$Sex <- factor(
  heat_df$Sex,
  levels = c("Female","Male")
)

# ヒートマップ
heat_df <- grey_out(heat_df, "IEG_Positive")
ggplot(
  heat_df,
  aes(
    x = Condition,
    y = segments,
    fill = IEG_Positive
  )
) +
  geom_tile(color = "white") +
  scale_fill_gradient(
    low = "white",
    high = "tomato",
    limits = c(0,1),
    na.value = "grey92"
  ) +
  facet_grid(
    Sex ~ Cluster
  ) +
  theme_bw() +
  labs(
    fill = "IEG+ ratio",
    x = "Condition",
    y = "Segment"
  )
