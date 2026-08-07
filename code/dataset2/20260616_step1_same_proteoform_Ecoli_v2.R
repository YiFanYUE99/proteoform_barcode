library(dplyr)
library(purrr)
library(stringr)
library(tidyr)
library(AnnotationDbi)
library(GO.db)
library(org.EcK12.eg.db)
library(readxl)
# 设置工作目录（改成你的路径）
setwd("D:/github/proteoform_barcode")




df <- read_excel(
  "DATA/2_Ecoli/NIHMS959190-supplement-SI_II.xlsx",
  sheet = "Proteoform",
  skip = 19
)

# 读取当前目录下所有 .tsv 文件（不包含子文件夹）


# ============================================================
# 2. 整理基础 library
# ============================================================

new_df <- df %>%
  dplyr::select(
    `Adjusted precursor mass`,
    Proteoform,
    `Protein name`,#在这个表里是protein name
    `Feature intensity`
  ) %>%
  mutate(
    `Database protein sequence` = Proteoform %>%
      sub("^[^.]*\\.", "", .) %>%
      sub("\\.[^.]*$", "", .) %>%
      str_remove_all("\\[.*?\\]") %>%
      str_replace_all("[()]", "")%>%
      gsub("-", "", .),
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
    `Protein name`,
    `Database protein sequence`,
    `Adjusted precursor mass`
  ) %>%
  group_by(`Protein name`, `Database protein sequence`) %>%
  mutate(local_cluster_id = cluster_by_mass(`Adjusted precursor mass`)) %>%
  ungroup() %>%
  mutate(
    cluster_id = match(
      paste(`Protein name`, `Database protein sequence`, local_cluster_id),
      unique(paste(`Protein name`, `Database protein sequence`, local_cluster_id))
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

clustered_df<-clustered_df%>%
  group_by(cluster_id_with_mod) |>
  slice_max(
    order_by = `Feature intensity`,
    n = 1,
    with_ties = FALSE
  ) |>
  ungroup()

#查看一共有多少个Proteoform
n_distinct(clustered_df$cluster_id_with_mod) #4554
n_distinct(clustered_df$cluster_id) #4206

#
#
# find Biological Process (yeast version)
cluster_gene <- clustered_df %>%
  mutate(
    uniprot_id = stringr::str_extract(`Protein name`, "(?<=\\|)[A-Z0-9]+(?=\\|)") #提取两个|中间的那一段大写字母和数字。
  ) %>%
  distinct(cluster_id_with_mod, uniprot_id)#只保留这两列，并去掉重复组合。




#E. coli的对应方法比较特殊
library(UniProt.ws)
# 复制UNIPROTID到这个网站 https://www.uniprot.org/id-mapping ：From UniProt KB AC/ID to Gene Names
writeClipboard(unique(cluster_gene$uniprot_id))
gene_map<-read.delim("D:/github/proteoform_barcode/OUTPUT/2_Ecoli/idmapping_2026_06_16.tsv")


gene_map2 <- AnnotationDbi::select(
  org.EcK12.eg.db,
  keys = unique(gene_map$To),
  columns = c("ENTREZID", "SYMBOL"),
  keytype = "SYMBOL"
)



# merge gene symbol ↔ ENTREZID
gene_map_final <- gene_map %>%
  left_join(
    gene_map2,
    by = c("To" = "SYMBOL")
  )

# ENTREZID → GO annotation
# ENTREZID → GO annotation
go_anno <- AnnotationDbi::select(
  org.EcK12.eg.db,
  keys = unique(gene_map_final$ENTREZID),
  columns = c("GOALL", "ONTOLOGYALL"),
  keytype = "ENTREZID"
)

# keep BP only
bp_anno <- go_anno %>%
  dplyr::filter(
    !is.na(GOALL),
    ONTOLOGYALL == "BP"
  ) %>%
  dplyr::distinct(ENTREZID, GOALL)

# GO ID → GO term name
bp_anno$GO_terms <- AnnotationDbi::mapIds(
  GO.db,
  keys = bp_anno$GOALL,
  column = "TERM",
  keytype = "GOID",
  multiVals = "first"
)

bp_anno <- bp_anno %>%
  dplyr::filter(!is.na(GO_terms)) %>%
  dplyr::distinct(ENTREZID, GOALL, GO_terms)

# merge GO annotation back
ego_gene_map <- gene_map_final %>%
  left_join(bp_anno, by = "ENTREZID")

# summarize GO terms
ego_gene_summary <- ego_gene_map %>%
  group_by(From) %>%
  summarise(
    GO_terms = paste(unique(GO_terms), collapse = "; "),
    .groups = "drop"
  )


# annotate original dataframe
clustered_df_annotated <- clustered_df %>%
  mutate(
    uniprot_id = stringr::str_extract(
      `Protein name`,
      "(?<=\\|)[A-Z0-9]+(?=\\|)"
    )
  ) %>%
  dplyr::left_join(
    ego_gene_summary,
    by = c("uniprot_id" = "From")
  )
#
#
#
#

#write file


#然后，clustered_df_annotated 根据cluster_id_with_mod分组，每一组只保留Feature intensity最大的
clustered_df_annotated_filtered <- clustered_df_annotated %>%
  dplyr::group_by(cluster_id_with_mod) %>%
  dplyr::slice_max(
    order_by = `Feature intensity`,
    n = 1,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup()%>%
  tidyr::separate_rows(#然后根据GO_terms的分号拆开
    GO_terms,
    sep = ";\\s*"
  )%>%
  mutate(
    `Feature intensity` = log(as.numeric(`Feature intensity`)), #log处理
    `Feature intensity` = {
      x <- as.numeric(`Feature intensity`)#归一化
      (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
    }
  ) %>%
  dplyr::select(
    `Database protein sequence`,
    `Adjusted precursor mass`,
    Proteoform,
    `Protein name`,
    cluster_id_with_mod,
    `Feature intensity`,
    GO_terms
  )
#然后只保留前30BP
top30_bp_Ecoli <- read_excel(
  "OUTPUT/Top30biological_process/top30bp_three_creatures.xlsx",
  sheet = "Ecoli_Top30_BP"
)
go_order <- top30_bp_Ecoli %>%
  mutate(go_rank = row_number()) %>%
  dplyr::select(Term, go_rank)

clustered_df_annotated_filtered30 <-
  clustered_df_annotated_filtered %>%
  dplyr::filter(
    GO_terms %in% top30_bp_Ecoli$Term
  ) %>%
  dplyr::left_join(
    go_order,
    by = c("GO_terms" = "Term")
  ) %>%
  dplyr::left_join(
    top30_bp_Ecoli %>%
      dplyr::select(Term, Color),
    by = c("GO_terms" = "Term")
  ) %>%
  dplyr::arrange(
    go_rank,
    cluster_id_with_mod
  ) %>%
  dplyr::mutate(
    Index = dplyr::row_number()
  )
write.csv(clustered_df_annotated_filtered30, "OUTPUT/2_Ecoli/library_Ecoli_with_modi_top30.csv", row.names = FALSE)#3240
write.csv(
  clustered_df_annotated,
  "OUTPUT/2_Ecoli/library_Ecoli_with_modi_all.csv",
  row.names = FALSE
)
n_distinct(clustered_df_annotated_filtered30$cluster_id_with_mod)#3624
n_distinct(clustered_df_annotated_filtered$cluster_id_with_mod)#4554
#Next step: make pics








