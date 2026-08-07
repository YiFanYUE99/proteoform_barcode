library(dplyr)
library(tibble) 
library(ggplot2) 
# 设置工作目录 
setwd("D:/github/proteoform_barcode/")
# 读取数据 
df <- read.csv( "D:/github/proteoform_barcode/OUTPUT/5_Amir_breast_cancer/V2_MEAN/library_breast_cancer_all_GO.csv",  check.names = FALSE ) 
# 分组：行名前3个字符 

# 只保留 cluster_id_with_mod 和样本列
# 样本列：列名中带 "_" 的列，例如 Control_1, G1_2, Met_3
df_pca <- df %>%
  dplyr::select(
    cluster_id_with_mod,
    dplyr::matches("^(Control|G1|G2|Met)_")
  )

# 把 cluster_id_with_mod 设为 rownames
df_pca <- df_pca %>%
  tibble::column_to_rownames("cluster_id_with_mod")

# 转置：行 = sample，列 = cluster_id_with_mod
df_pca_t <- as.data.frame(t(df_pca))

# 转成 numeric，避免读进来是 character
df_pca_t <- df_pca_t %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::everything(),
      as.numeric
    )
  )

# 分组：取样本名 "_" 前面的部分
group <- sub("_.*", "", rownames(df_pca_t))

# 如果你已经有 df_norm，就在这里做 normalization
# 例如这里假设 df_pca_t 已经是 normalized data
df_norm <- df_pca_t

# PCA
pca <- prcomp(
  df_norm,
  center = FALSE,
  scale. = FALSE
)

# PCA结果
pca_df <- data.frame(
  Sample = rownames(df_norm),
  Group = group,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

# variance explained 
var_exp <- pca$sdev^2 / sum(pca$sdev^2) * 100 
# 画图 
library(ggplot2) 
p<-ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) + 
  stat_ellipse( level = 0.95, linewidth = 1, show.legend = FALSE ) + 
  geom_point(size = 2, shape = 21,aes(fill = Group),
             stroke = 1,
             color = "black") + 
  # geom_text(aes(label = sub(".*run", "", Sample)), 
  #           color = "white",
  #           fontface = "bold",
  #           size = 2, vjust = 0.2, size = 2, show.legend = FALSE) + 
  
  labs(x = paste0("PC1 (", round(var_exp[1], 1), "%)"), y = paste0("PC2 (", round(var_exp[2], 1), "%)") )+
  theme(
    # panel
    panel.background = element_blank(),
    panel.grid = element_blank(),
    # border
    panel.border = element_rect(
      fill = NA,
      color = "black",
      linewidth = 1.1),
    # axis title
    axis.title = element_text(
      family = "Arial",
      face = "bold",
      size = 11,
      color = "black"),
    # axis text
    axis.text = element_text(
      family = "Arial",
      face = "bold",
      size = 9,
      color = "black"),
    # ticks
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.9),
    axis.ticks.length = unit(2.5,"mm"),
    # legend
    legend.title = element_blank(),
    legend.text = element_text(
      family = "Arial",
      face = "bold",
      size = 9,
      color = "black"),
    legend.key = element_blank(),
    legend.position = "right",
    # background
    plot.background = element_blank())

p
ggsave(
  "D:/github/proteoform_barcode/PIC/5_Amir_breast_cancer/V2_MEAN//PCA_plot.pdf",
  plot = p,
  width = 3.5,
  height=2.8,
  device = cairo_pdf
)

