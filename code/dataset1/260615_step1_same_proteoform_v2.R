library(dplyr)
library(purrr)
library(stringr)
library(tidyr)
library(AnnotationDbi)
library(GO.db)
library(org.Hs.eg.db)
library(readxl)

setwd("data/1_colorectal_cancer_cell_480_620")

# ============================================================
# 1. 同时读取 SW480 和 SW620 proteoform ID sheet
# ============================================================

input_file <- "sciadv.abq6348_list_of_identified_proteoforms.xlsx"

sheet_info <- tibble::tibble(
  sheet_name = c("SW480_proteoform ID", "SW620_proteoform ID"),
  sample_group = c("SW480", "SW620")
)

df <- purrr::map2_dfr(
  sheet_info$sheet_name,
  sheet_info$sample_group,
  function(sheet_name, sample_group) {
    readxl::read_excel(input_file, sheet = sheet_name) %>%
      mutate(sample_group = sample_group)
  }
)

# ============================================================
# 2. 整理基础 library
# ============================================================

new_df <- df %>%
  #Select only the columns needed for the downstrea analysis
  #All the other columns are removed
  dplyr::select(
    sample_group,
    `Adjusted precursor mass`,
    Proteoform,
    `Protein accession`,
    `Feature intensity`
  ) %>%
  #Creates new columns
  mutate(
    `Database protein sequence` = Proteoform %>%
      #Removes everything before the first period (.), including the period itself.
      sub("^[^.]*\\.", "", .) %>%
      #Removes everything after the last period, including the period.
      sub("\\.[^.]*$", "", .) %>%
      #Removes all text enclosed in square brackets ([]).
      str_remove_all("\\[.*?\\]") %>%
      #Removes all parentheses.
      str_replace_all("[()]", "") %>%
      #Removes all hyphens (-) from the sequence.
      gsub("-", "", .),
    #Converts the Adjusted precursor mass column and feature intensity to numeric format
    `Adjusted precursor mass` = as.numeric(`Adjusted precursor mass`),
    `Feature intensity` = as.numeric(`Feature intensity`)
  )

# ============================================================
# 3. 按 mass 判断是否为同一个 proteoform
# ============================================================

cluster_by_mass <- function(mass) {
  cluster_id <- rep(NA_integer_, length(mass))
  
  valid_idx <- which(!is.na(mass) & is.finite(mass))
  if (length(valid_idx) == 0) return(cluster_id)
  
  valid_mass <- mass[valid_idx]
  
  current_cluster <- 1
  cluster_id[valid_idx[1]] <- current_cluster
  current_max <- valid_mass[1]
  
  if (length(valid_mass) >= 2) {
    for (i in 2:length(valid_mass)) {
      if (!is.na(valid_mass[i]) &&
          is.finite(valid_mass[i]) &&
          !is.na(current_max) &&
          is.finite(current_max) &&
          valid_mass[i] - current_max <= 3) {
        
        cluster_id[valid_idx[i]] <- current_cluster
        current_max <- max(current_max, valid_mass[i], na.rm = TRUE)
        
      } else {
        current_cluster <- current_cluster + 1
        cluster_id[valid_idx[i]] <- current_cluster
        current_max <- valid_mass[i]
      }
    }
  }
  
  cluster_id
}

clustered_df <- new_df %>%
  filter(!is.na(`Adjusted precursor mass`)) %>%
  arrange(
    `Protein accession`,
    `Database protein sequence`,
    `Adjusted precursor mass`
  ) %>%
  group_by(`Protein accession`, `Database protein sequence`) %>%
  mutate(local_cluster_id = cluster_by_mass(`Adjusted precursor mass`)) %>%
  ungroup() %>%
  mutate(
    cluster_id = match(
      paste(`Protein accession`, `Database protein sequence`, local_cluster_id),
      unique(paste(`Protein accession`, `Database protein sequence`, local_cluster_id))
    )
  ) %>%
  dplyr::select(-local_cluster_id)

# ============================================================
# 4. 提取 PTM 位置，并根据 PTM overlap 进一步区分 proteoform
# ============================================================

interval_overlap <- function(start1, end1, start2, end2) {
  start1 <= end2 & start2 <= end1
}

extract_mod_ranges <- function(x) {
  if (is.na(x) || x == "") return(NULL)
  
  chars <- strsplit(x, "")[[1]]
  
  ranges <- data.frame(
    start = integer(),
    end = integer(),
    mod = character(),
    stringsAsFactors = FALSE
  )
  
  clean_pos <- 0
  stack <- list()
  
  for (i in seq_along(chars)) {
    ch <- chars[i]
    
    if (ch == "(") {
      stack[[length(stack) + 1]] <- list(start = clean_pos + 1)
      
    } else if (ch == ")") {
      if (length(stack) > 0) {
        current <- stack[[length(stack)]]
        stack <- stack[-length(stack)]
        
        start <- current$start
        end <- clean_pos
        
        if (!is.na(start) && !is.na(end) && end >= start) {
          ranges <- rbind(
            ranges,
            data.frame(
              start = start,
              end = end,
              mod = paste0(start, "-", end),
              stringsAsFactors = FALSE
            )
          )
        }
      }
      
    } else if (grepl("[A-Z]", ch)) {
      clean_pos <- clean_pos + 1
    }
  }
  
  if (nrow(ranges) == 0) return(NULL)
  
  ranges <- unique(ranges)
  ranges <- ranges[order(ranges$start, ranges$end), ]
  ranges
}

assign_mod_group <- function(df) {
  if (all(is.na(df$start))) {
    df$modification_group <- "no_mod"
    return(df)
  }
  
  mod_rows <- unique(df$row_id[!is.na(df$start)])
  parent <- setNames(mod_rows, mod_rows)
  
  find_parent <- function(x) {
    x <- as.character(x)
    while (parent[x] != x) {
      x <- parent[x]
    }
    x
  }
  
  union_parent <- function(x, y) {
    px <- find_parent(x)
    py <- find_parent(y)
    
    if (px != py) {
      parent[parent == py] <<- px
    }
  }
  
  for (i in seq_along(mod_rows)) {
    for (j in seq_along(mod_rows)) {
      if (j <= i) next
      
      row_i <- mod_rows[i]
      row_j <- mod_rows[j]
      
      ptm_i <- df[df$row_id == row_i & !is.na(df$start), ]
      ptm_j <- df[df$row_id == row_j & !is.na(df$start), ]
      
      has_overlap <- FALSE
      
      for (a in seq_len(nrow(ptm_i))) {
        for (b in seq_len(nrow(ptm_j))) {
          if (interval_overlap(
            ptm_i$start[a],
            ptm_i$end[a],
            ptm_j$start[b],
            ptm_j$end[b]
          )) {
            has_overlap <- TRUE
            break
          }
        }
        if (has_overlap) break
      }
      
      if (has_overlap) {
        union_parent(row_i, row_j)
      }
    }
  }
  
  group_map <- sapply(mod_rows, find_parent)
  group_id <- match(group_map, unique(group_map))
  row_group <- setNames(group_id, mod_rows)
  
  df$modification_group <- NA_character_
  df$modification_group[!is.na(df$start)] <- as.character(
    row_group[as.character(df$row_id[!is.na(df$start)])]
  )
  
  df
}

clustered_df <- clustered_df %>%
  mutate(
    row_id = row_number(),
    Proteoform_clean = Proteoform %>%
      gsub("\\[.*?\\]", "", .) %>%
      sub("^[^.]*\\.", "", .) %>%
      sub("\\.[^.]*$", "", .) %>%
      gsub("-", "", .),
    mod_pos = lapply(Proteoform_clean, extract_mod_ranges)
  )

mod_df <- clustered_df %>%
  dplyr::select(row_id, cluster_id, mod_pos) %>%
  unnest(mod_pos, keep_empty = TRUE) %>%
  group_by(cluster_id) %>%
  group_modify(~ assign_mod_group(.x)) %>%
  ungroup()

mod_summary <- mod_df %>%
  group_by(row_id, cluster_id) %>%
  summarise(
    mod_pos = ifelse(
      all(is.na(start)),
      "no_mod",
      paste(
        unique(paste0(start[!is.na(start)], "-", end[!is.na(end)])),
        collapse = "; "
      )
    ),
    modification_group = dplyr::first(na.omit(modification_group)),
    .groups = "drop"
  ) %>%
  mutate(
    modification_group = ifelse(
      is.na(modification_group),
      "no_mod",
      modification_group
    ),
    cluster_id_with_mod = paste(cluster_id, modification_group, sep = "_")
  )

clustered_df <- clustered_df %>%
  dplyr::select(-mod_pos) %>%
  left_join(
    mod_summary %>%
      dplyr::select(row_id, mod_pos, cluster_id_with_mod),
    by = "row_id"
  ) %>%
  dplyr::select(-row_id)

# ============================================================
# 5. 把 SW480 和 SW620 的 intensity 分成不同列
# ============================================================

intensity_wide <- clustered_df %>%
  group_by(cluster_id_with_mod, sample_group) %>%
  summarise(
    intensity = max(`Feature intensity`, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = sample_group,
    values_from = intensity,
    names_prefix = "intensity_",
    values_fill = 0
  )

# ============================================================
# 6. 每个 cluster_id_with_mod 保留一个代表 proteoform 信息
# ============================================================

library_base <- clustered_df %>%
  #Groups the data by cluster_id_with_mod. Each group is a unqiue proteoform
  group_by(cluster_id_with_mod) %>%
  #With Each unique proteoform, select only the one with highest feature intensity
  slice_max(
    order_by = `Feature intensity`,
    n = 1,
    with_ties = FALSE #if multiple proteoforms have the same highest intensity, only one is retained
  ) %>%
  #remove the group so subsequent operations are performed on the entire dataset
  ungroup() %>%
  dplyr::select(
    `Database protein sequence`,
    `Adjusted precursor mass`,
    Proteoform,
    `Protein accession`,
    cluster_id,
    cluster_id_with_mod,
    mod_pos
  ) %>%
  #merges the proteoform information with intensity matrix
  left_join(
    intensity_wide,
    by = "cluster_id_with_mod"
  )

# ============================================================
# 7. GO Biological Process annotation
# ============================================================

cluster_gene <- library_base %>%
  mutate(
    uniprot_id = str_extract(
      `Protein accession`,
      "(?<=\\|)[A-Z0-9]+(?=\\|)"
    )
  ) %>%
  distinct(cluster_id_with_mod, uniprot_id)

gene_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(na.omit(cluster_gene$uniprot_id)),
  columns = c("ENTREZID", "SYMBOL", "GENENAME", "UNIPROT"),
  keytype = "UNIPROT"
)

go_anno <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(na.omit(gene_map$ENTREZID)),
  columns = c("GOALL", "ONTOLOGYALL"),
  keytype = "ENTREZID"
)

bp_anno <- go_anno %>%
  filter(
    !is.na(GOALL),
    ONTOLOGYALL == "BP"
  ) %>%
  distinct(ENTREZID, GOALL)

bp_anno$GO_terms <- AnnotationDbi::mapIds(
  GO.db,
  keys = bp_anno$GOALL,
  column = "TERM",
  keytype = "GOID",
  multiVals = "first"
)

bp_anno <- bp_anno %>%
  filter(!is.na(GO_terms)) %>%
  distinct(ENTREZID, GOALL, GO_terms)

ego_gene_map <- gene_map %>%
  left_join(bp_anno, by = "ENTREZID")

ego_gene_summary <- ego_gene_map %>%
  group_by(UNIPROT) %>%
  summarise(
    GO_terms = paste(unique(na.omit(GO_terms)), collapse = "; "),
    .groups = "drop"
  )

library_annotated <- library_base %>%
  mutate(
    uniprot_id = str_extract(
      `Protein accession`,
      "(?<=\\|)[A-Z0-9]+(?=\\|)"
    )
  ) %>%
  left_join(
    ego_gene_summary,
    by = c("uniprot_id" = "UNIPROT")
  )

# ============================================================
# 8. log + normalize intensity
# ============================================================

library_annotated <- library_annotated %>%
  mutate(
    intensity_SW480_norm = {
      x <- log(as.numeric(intensity_SW480) + 1)
      
      (x - min(x, na.rm = TRUE)) /
        (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
    },
    
    intensity_SW620_norm = {
      x <- log(as.numeric(intensity_SW620) + 1)
      
      (x - min(x, na.rm = TRUE)) /
        (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
    }
  )

# ============================================================
# 9. 只保留 Human top30 Biological Process
# ============================================================

top30_bp_human <- read_excel(
  "D:/github/proteoform_barcode/OUTPUT/Top30biological_process/top30bp_three_creatures.xlsx",
  sheet = "Human_Top30_BP"
)
go_order <- top30_bp_human %>%
  mutate(go_rank = row_number()) %>%
  dplyr::select(Term, go_rank)
barcode_library_top30 <- library_annotated %>%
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

# ============================================================
# 10. 输出文件
# ============================================================

write.csv(
  library_annotated,
  "D:/github/proteoform_barcode/OUTPUT/1_colorectal_cancer_cell_480_620/library_with_modi_480_620_all_GO.csv",
  row.names = FALSE
)

write.csv(
  barcode_library_top30,
  "D:/github/proteoform_barcode/OUTPUT/1_colorectal_cancer_cell_480_620/barcode_library_480_620_top30BP.csv",
  row.names = FALSE
)

# 检查数量
all_proteoform<-n_distinct(clustered_df$cluster_id_with_mod)#一共24734个proteoform在480或者620中被检测到
proteoform_620<-n_distinct(
  library_annotated$cluster_id_with_mod[
    library_annotated$intensity_SW620 > 0
  ]
)#14334个proteoform在620中被检测到
proteoform_480<-n_distinct(
  library_annotated$cluster_id_with_mod[
    library_annotated$intensity_SW480 > 0
  ]
)#17065个proteoform在480中被检测到
proteoform_intersect<-n_distinct(
  library_annotated$cluster_id_with_mod[
    library_annotated$intensity_SW480 > 0 & library_annotated$intensity_SW620 > 0
  ]
)#交集是6665个proteoform

all_proteoforms_30<-n_distinct(barcode_library_top30$cluster_id_with_mod)#一共23359个proteoform在top 30BP中存在且被检测到
proteoform_620_30<-n_distinct(
  barcode_library_top30$cluster_id_with_mod[
    barcode_library_top30$intensity_SW620 > 0
  ]
)#13580个proteoform在620且top30 BP中被检测到
proteoform_480_30<-n_distinct(
  barcode_library_top30$cluster_id_with_mod[
    barcode_library_top30$intensity_SW480 > 0
  ]
)#16102个proteoform在480且top30 BP中被检测到
proteoform_intersect_30<-n_distinct(
  barcode_library_top30$cluster_id_with_mod[
    barcode_library_top30$intensity_SW480 > 0 & barcode_library_top30$intensity_SW620 > 0
  ]
)
#480颜色 "#F8766D"
#620颜色 "#00BFC4"
#Venn Diagram
library(VennDiagram)
library(grid)
#all proteoforms
pdf(
  "D:/github/proteoform_barcode/PIC/1_colorectal_cancer_cell_480_620/venn_SW480_SW620.pdf",
  width = 105/25.4,
  height = 70/25.4
)
grid.newpage()
draw.pairwise.venn(
  area1 = proteoform_480,
  area2 = proteoform_620,
  cross.area = proteoform_intersect,
  category = c("SW480", "SW620"),
  # 圆颜色
  fill = c("#4DBBD5", "#E64B35"),
  # 透明度
  alpha = c(0.6, 0.6),
  # 边框
  lwd = 1.5,
  lty = "solid",
  col = c("#4DBBD5", "#E64B35"),
  # 数字
  cex = 1.8,
  fontface = "bold",
  # 组名
  cat.cex = 1.8,
  cat.fontface = "bold",
  cat.col = c("#4DBBD5", "#E64B35"),
  # 标签位置
  cat.pos = c(-20, 20),
  cat.dist = c(0.05, 0.05),
  scaled = TRUE
)
dev.off()



#Proteoforms in top 30BP
pdf(
  "D:/github/proteoform_barcode/PIC/1_colorectal_cancer_cell_480_620/venn_SW480_SW620_TOP30.pdf",
  width = 105/25.4,
  height = 70/25.4
)
grid.newpage()
draw.pairwise.venn(
  area1 = proteoform_480_30,
  area2 = proteoform_620_30,
  cross.area = proteoform_intersect_30,
  category = c("SW480", "SW620"),
  # 圆颜色
  fill = c("#4DBBD5", "#E64B35"),
  # 透明度
  alpha = c(0.6, 0.6),
  # 边框
  lwd = 1.5,
  lty = "solid",
  col = c("#4DBBD5", "#E64B35"),
  # 数字
  cex = 1.8,
  fontface = "bold",
  # 组名
  cat.cex = 1.8,
  cat.fontface = "bold",
  cat.col = c("#4DBBD5", "#E64B35"),
  # 标签位置
  cat.pos = c(-20, 20),
  cat.dist = c(0.05, 0.05),
  scaled = TRUE
)
dev.off()
