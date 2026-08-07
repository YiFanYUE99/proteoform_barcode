# 31 runs in total
library(readr)
library(dplyr)

library(purrr)
library(stringr)
library(tidyr)
library(AnnotationDbi)
library(GO.db)
library(org.Sc.sgd.db)
library(readxl)

dir_path <- "D:/github/proteoform_barcode/DATA/4_yeast"

tsv_files <- list.files(
  path = dir_path,
  pattern = "\\.tsv$",
  full.names = TRUE
)

df <- tsv_files |>
  lapply(function(f) {
    read_tsv(f, skip = 25, show_col_types = FALSE) |>
      mutate(source_file = basename(f))
  }) |>
  bind_rows()

# ============================================================
# 2. 整理基础 library
# ============================================================

new_df <- df %>%
  dplyr::select(
    `Adjusted precursor mass`,
    Proteoform,
    `Protein accession`,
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
#对于同一个cluster_id_with_mod, 仅保留Feature intensity最大的
clustered_df<-clustered_df%>%
  group_by(cluster_id_with_mod) |>
  slice_max(
    order_by = `Feature intensity`,
    n = 1,
    with_ties = FALSE
  ) |>
  ungroup()

n_distinct(clustered_df$cluster_id_with_mod)
#10805 proteoform in total

# ============================================================
# 7. GO Biological Process annotation
# ============================================================

cluster_gene <- clustered_df %>%
  mutate(
    uniprot_id = str_extract(
      `Protein accession`,
      "(?<=\\|)[A-Z0-9]+(?=\\|)"
    )
  ) %>%
  distinct(cluster_id_with_mod, uniprot_id)

gene_map <- AnnotationDbi::select( #根据一种 ID，查询其它 annotation 信息。
  org.Sc.sgd.db, #酵母 annotation 数据库。
  keys = unique(na.omit(cluster_gene$uniprot_id)),
  columns = c("ENTREZID", "GENENAME", "UNIPROT"), #返回：NCBI gene ID；基因名称；匹配到的UniProt ID
  keytype = "UNIPROT" #表示输入的 key 是什么类型。
)

go_anno <- AnnotationDbi::select(
  org.Sc.sgd.db,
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

library_annotated <- clustered_df %>%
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
    `Normalized Feature intensity` = {
      x <- log(as.numeric(`Feature intensity`) + 1)
      
      (x - min(x, na.rm = TRUE)) /
        (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
    },
    
  )

# ============================================================
# 9. 只保留 Human top30 Biological Process
# ============================================================

top30_bp_yeast <- read_excel(
  "D:/github/proteoform_barcode/OUTPUT/Top30biological_process/top30bp_three_creatures.xlsx",
  sheet = "Yeast_Top30_BP"
)
go_order <- top30_bp_yeast %>%
  mutate(go_rank = row_number()) %>%
  dplyr::select(Term, go_rank)
barcode_library_top30 <- library_annotated %>%
  separate_rows(GO_terms, sep = ";\\s*") %>%
  filter(GO_terms %in% top30_bp_yeast$Term) %>%
  left_join(
    go_order,
    by = c("GO_terms" = "Term")
  ) %>%
  left_join(
    top30_bp_yeast %>%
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
n_distinct(barcode_library_top30$cluster_id_with_mod)#10637
n_distinct(library_annotated$cluster_id_with_mod)#10805
#output
write.csv(
  library_annotated,
  "D:/github/proteoform_barcode/OUTPUT/4_Yeast/Yeast_all_GO.csv",
  row.names = FALSE
)

write.csv(
  barcode_library_top30,
  "D:/github/proteoform_barcode/OUTPUT/4_Yeast/Yeast_top30BP.csv",
  row.names = FALSE
)
