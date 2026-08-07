library(dplyr)
library(tidyr)
library(readxl)
library(ggplot2)
setwd("D:/github/proteoform_barcode")




cells<-read.csv("D:/github/proteoform_barcode/OUTPUT/1_colorectal_cancer_cell_480_620/barcode_library_480_top30BP.csv",check.names = F) 


plot_list <- list()
color=c("white", "grey50", "black")
out_dir<-"PIC/1_colorectal_cancer_cell_480_620"
#480 FIRST
P <- ggplot(data = cells) +
  geom_linerange(
    aes(
      x = Index,
      color = `intensity_SW480_norm`
    ),
    linewidth= 1,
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
    color = NA,
    linewidth = 0
  )+
  scale_fill_identity()+
  scale_color_gradientn(
    colours = colorRampPalette(color)(100),
    #limits = c(min_val, max_val),
    limits = c(0,1),
    na.value = "white"  
  ) +
  scale_x_continuous(
    limits = c(-0.5, max(cells$Index)+0.5),
    expand = c(0, 0)
  )+
  scale_y_continuous(limits = c(-0.5, 1)) +
  coord_cartesian(expand=FALSE) +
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
P
ggsave(
  filename = file.path(out_dir, paste0("barcode_480_separate.pdf")),
  plot = P,
  width = 8,
  height = 2,
  dpi = 300,
  bg = "white"
)


cells<-read.csv("D:/github/proteoform_barcode/OUTPUT/1_colorectal_cancer_cell_480_620/barcode_library_620_top30BP.csv",check.names = F) #
#then 620
P <- ggplot(data = cells) +
  geom_linerange(
    aes(
      x = Index,
      color = `intensity_SW620_norm`
    ),
    linewidth= 1,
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
    color = NA,
    linewidth = 0
  )+
  scale_fill_identity()+
  scale_color_gradientn(
    colours = colorRampPalette(color)(100),
    #limits = c(min_val, max_val),
    limits = c(0,1),
    na.value = "white"  
  ) +
  scale_x_continuous(
    limits = c(-0.5, max(cells$Index)+0.5),
    expand = c(0, 0)
  )+
  scale_y_continuous(limits = c(-0.5, 1)) +
  coord_cartesian(expand=FALSE) +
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
P
ggsave(
  filename = file.path(out_dir, paste0("barcode_620_separate.pdf")),
  plot = P,
  width = 8,
  height = 2,
  dpi = 300,
  bg = "white"
)
