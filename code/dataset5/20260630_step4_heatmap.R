library(ggplot2)
library(dplyr)
library(tibble)
library(pheatmap)

setwd("D:/github/proteoform_barcode/OUTPUT/5_Amir_breast_cancer/V2_MEAN")
feature_importance<-read.csv("rf_feature_importance_gt0.01_CONTROL_G1.csv",check.names = F)




df <- feature_importance %>%dplyr::select(
  cluster_id_with_mod,
  dplyr::matches("^(G1|Control)_")
) %>%
  tibble::column_to_rownames("cluster_id_with_mod") %>%
  t() %>%
  as.data.frame()


#annotation color
sample_group <- sub("_.*", "", rownames(df))
annotation_row <- data.frame(
  Group = sample_group
)
rownames(annotation_row) <- rownames(df)
ann_colors <- list(
  Group = c(
    "Control" = "#F8766D",
    "G1"      = "#7CAE00",
    "G2"      = "#00BFC4",
    "Met"     = "#C77CFF"
  )
)
#先画简单的heatmap，只聚类Sample,不聚类Proteoform
pdf("D:/github/proteoform_barcode/PIC/5_Amir_breast_cancer/Selected/heatmap.pdf", width = 6, height = 10)
pheatmap(
  df ,
  color = colorRampPalette(c("#A8DADC", "#FFFDF7", "#FFD6A5"))(100),
  annotation_row = annotation_row,
  annotation_colors = ann_colors,
  annotation_legend = FALSE, #不要legend标签
  cluster_cols = F,
  angle_col = 45,
  angle_row = 45
)
dev.off()



unique(feature_importance$`Protein accession`)


library(ggplot2)
##查看有哪些字体
#windowsFonts()
#设定颜色
protein_colors <- c(
  "sp|P02671|FIBA_HUMAN"   = "#E64B35",  # 红
  "sp|P00736|C1R_HUMAN"    = "#4DBBD5",  # 青蓝
  "sp|P02679|FIBG_HUMAN"   = "#00A087",  # 青绿
  "sp|P61769|B2MG_HUMAN"   = "#3C5488",  # 深蓝
  "tr|C9JEU5|C9JEU5_HUMAN" = "#F39B7F",  # 橙粉
  "sp|P02765|FETUA_HUMAN"  = "#F0E442",  # 金黄
  "sp|P02656|APOC3_HUMAN"  = "#91D1C2",  # 浅青绿
  "sp|P02655|APOC2_HUMAN"  = "#8491B4",  # 蓝灰
  "sp|P02675|FIBB_HUMAN"   = "#7E6148"   # 棕色
)
p_importance <- feature_importance %>%
  arrange(desc(Importance)) %>%
  mutate(rank = row_number())%>%
  mutate(cluster_id_with_mod = factor(cluster_id_with_mod, levels = cluster_id_with_mod)) %>%
  ggplot(aes(x = cluster_id_with_mod, y = Importance)) +
  geom_col(
    aes(fill = `Protein accession`),
    color = "#7A7A7A",
    linewidth = 0.3,
    alpha = 0.7
  ) +
  geom_text(
    aes(
      label = `uniprot_id`,
      y = ifelse(rank <= 5, 0.01, Importance + 0.00015)
    ),
    angle = 90,
    hjust = 0,
    size = 3,
    family = "sans"
  )+
  scale_fill_manual(values = protein_colors) +
  coord_cartesian(ylim = c(0.01, 0.0185)) +
  theme_classic() +
  labs(
    x = NULL,
    y = "Feature importance"
  ) +
  theme(
    axis.text.y = element_text(
      family = "sans",
      face = "bold",
      size = 8,
      color = "black"
    ),
    axis.text.x = element_blank(),
    axis.title = element_text(
      family = "sans",
      face = "bold",
      size = 11,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.8,
      color = "#7A7A7A"
    ),
    axis.line = element_line(
      linewidth = 0.8,
      color = "#7A7A7A"
    ),
    legend.position = "none"
  )

p_importance
ggsave(
  "D:/github/proteoform_barcode/PIC/5_Amir_breast_cancer/Selected/feature_importance.pdf",
  p_importance,
  width = 4.5,
  height=2.8
)
