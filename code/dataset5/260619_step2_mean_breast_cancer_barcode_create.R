library(dplyr)
library(tidyr)
library(readxl)
library(ggplot2)
library(stringr)
setwd("D:/github/proteoform_barcode")
breast<-read.csv("OUTPUT/5_Amir_breast_cancer/V2_MEAN/library_breast_cancer_top30BP.csv",check.names = F) #480 or 620

n_distinct(breast$cluster_id_with_mod)
plot_list <- list()
color=c("white", "grey50", "black")
out_dir<-"PIC/5_Amir_breast_cancer/V2_MEAN"





sample_cols <- grep(
  "^(Control|G1|G2|Met)",
  names(breast),
  value = TRUE
)

sample_cols


for (sample_col in sample_cols) {
  
  P <- ggplot(data = breast) +
    geom_linerange(
      aes(
        x = Index,
        color = .data[[sample_col]]
      ),
      linewidth = 1,
      ymin = 0,
      ymax = 1
    ) +
    geom_rect(
      aes(
        xmin = Index - 0.5,
        xmax = Index + 0.5,
        ymin = -0.5,
        ymax = 0,
        fill = Color
      ),
      alpha = 1,
    ) +
    scale_fill_identity() +
    scale_color_gradientn(
      colours = colorRampPalette(color)(100),
      limits = c(0, 1),
      na.value = "white"
    ) +
    scale_x_continuous(
      limits = c(-0.5, max(breast$Index)+0.5),
      expand = c(0, 0)
    ) +
    scale_y_continuous(limits = c(-0.5, 1)) +
    coord_cartesian(expand = FALSE) +
    theme(
      legend.position = "none",
      axis.ticks = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      axis.title = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      panel.grid = element_blank(),
      plot.margin = unit(c(0, 0, 0, 0), "mm")
    )
  
  
  
  ggsave(
    filename = file.path(out_dir, paste0("pdf/",sample_col, ".pdf")),
    plot = P,
    width = 8,
    height = 2,
    dpi = 300,
    bg = "white"
  )
}

















