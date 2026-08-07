library(dplyr)
library(tidyr)
library(readxl)
library(ggplot2)
library(stringr)
setwd("D:/github/proteoform_barcode")
breast<-read.csv("OUTPUT/5_Amir_breast_cancer/V2_MEAN/rf_feature_importance_top100_CONTROL_G1.csv",check.names = F) #480 or 620
#查找前三十
top30_bp_human <- read_excel(
  "D:/github/proteoform_barcode/OUTPUT/Top30biological_process/top30bp_three_creatures.xlsx",
  sheet = "Human_Top30_BP"
)
go_order <- top30_bp_human %>%
  mutate(go_rank = row_number()) %>%
  dplyr::select(Term, go_rank)
barcode_library_top30 <- breast %>%
  separate_rows(GO_terms, sep = ";\\s*") %>%
  filter(GO_terms %in% top30_bp_human$Term) %>%
  left_join(
    go_order,
    by = c("GO_terms" = "Term")
  ) %>%
  left_join(
    top30_bp_human %>%
      dplyr::select(Term, Color),
    by = c("GO_terms" = "Term")
  ) %>%
  arrange(
    go_rank,
    cluster_id_with_mod
  ) %>%
  mutate(
    Index = row_number()
  )
head(barcode_library_top30$Index)
n_distinct(barcode_library_top30$cluster_id_with_mod)#100
n_distinct(breast$cluster_id_with_mod)#100

GO_count <- barcode_library_top30 %>%
  count(GO_terms, sort = TRUE)

barcode_cellular_process <- barcode_library_top30 %>%
  filter(GO_terms == "cellular process")%>%
  mutate(Index =as.numeric( rownames(.)))

write.csv(
  barcode_cellular_process,
  "D:/github/proteoform_barcode/OUTPUT/5_Amir_breast_cancer/selected/cellular_process_100.csv",
  row.names = FALSE
)
plot_list <- list()
color=c("white", "grey50", "black")
out_dir<-"PIC/5_Amir_breast_cancer/Selected2"





sample_cols <- grep(
  "^(Control|G1)",
  names(barcode_library_top30),
  value = TRUE
)

sample_cols

sample_col = "Control_A3"

for (sample_col in sample_cols) {
  
  P <- ggplot(data =barcode_cellular_process) +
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
        xmin = Index - 0.5005,
        xmax = Index + 0.5005,
        ymin = -0.5,
        ymax = 0,
        fill = Color,
        color= Color
      ),
      alpha = 1,
      color = NA,
      linewidth = 0
    ) +
    scale_fill_identity() +
    scale_color_gradientn(
      colours = colorRampPalette(color)(100),
      limits = c(0, 1),
      na.value = "white"
    ) +
    scale_x_continuous(
      limits = c(-0.5, max(barcode_cellular_process$Index+0.5005)),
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
      plot.margin = unit(c(0, 0, 0, 0), "mm")#top, right, bottom, left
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
