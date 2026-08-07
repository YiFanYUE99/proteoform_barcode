library(GO.db)
library(AnnotationDbi)
library(openxlsx)
library(RColorBrewer)

#define top 30 biological process in different creatures
#orgdb: organism database
#keytype: gene ID type e.g. ENTREZID, SYMBOL, ENSEMBL

get_top30_bp <- function(orgdb, keytype) {
  #extract all the gene ID in the database
  all_genes <- keys(orgdb, keytype = keytype)
  
  #find the corresponding gene GO term
  #ontologyall: GO category， BP,MF,CC. Here we only need BP
  go_anno <- AnnotationDbi::select(
    orgdb,
    keys = all_genes,
    columns = c("GOALL", "ONTOLOGYALL"),
    keytype = keytype
  )
  
  #Delete those don't have the GO ID row, only keep the BP ontologyall
  bp <- go_anno[
    !is.na(go_anno$GOALL) &
      go_anno$ONTOLOGYALL == "BP",
  ]
  
  #one GO for one gene only count as 1 time
  bp_unique <- unique(bp[, c(keytype, "GOALL")])
  
  # summarize how much does each GO BP term relate to
  bp_count <- as.data.frame(table(bp_unique$GOALL))
  colnames(bp_count) <- c("GOID", "Count")
  bp_count$GOID <- as.character(bp_count$GOID)
  
  #turn the GO ID to the terms people can read
  bp_count$Term <- AnnotationDbi::mapIds(
    GO.db,
    keys = bp_count$GOID,
    column = "TERM",
    keytype = "GOID",
    multiVals = "first"
  )
  
  #remove the 3 roots from GO term: BP,MF,CC
  bp_count <- bp_count[!bp_count$GOID %in% c(
    "GO:0008150",
    "GO:0003674",
    "GO:0005575"
  ), ]
  
  #Arrange by the gene number(bp_count), make it in the decreasing order
  top30_bp <- bp_count[order(bp_count$Count, decreasing = TRUE), ]
  
  #only choose the top 30
  top30_bp <- head(top30_bp, 30)
  
  return(top30_bp)
}

#write one sheet and apply colors to the Color column
write_bp_sheet <- function(wb, sheet_name, top30_bp, color_map) {
  #assign each GO ID a color
  top30_bp$Color <- color_map[top30_bp$GOID]
  
  # create sheet and write the result
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, top30_bp)
  
  #Assign colors to the color column
  color_col <- which(colnames(top30_bp) == "Color")
  
  # apply background color to Color column only
  for (i in seq_len(nrow(top30_bp))) {
    style <- createStyle(
      fgFill = top30_bp$Color[i],
      fontColour = "black"
    )
    addStyle(
      wb,
      sheet = sheet_name,
      style = style,
      rows = i + 1,
      cols = color_col,
      gridExpand = TRUE
    )
  }
  
  #set column width
  setColWidths(
    wb,
    sheet = sheet_name,
    cols = 1:ncol(top30_bp),
    widths = "auto"
  )
}

# YEAST
library(org.Sc.sgd.db)

top30_bp_yeast <- get_top30_bp(
  orgdb = org.Sc.sgd.db,
  keytype = "ENTREZID"
)

# E. coli
library(org.EcK12.eg.db)

top30_bp_ecoli <- get_top30_bp(
  orgdb = org.EcK12.eg.db,
  keytype = "ENTREZID"
)

# Human
library(org.Hs.eg.db)

top30_bp_human <- get_top30_bp(
  orgdb = org.Hs.eg.db,
  keytype = "ENTREZID"
)

#combine all GO IDs from three creatures
all_top_goids <- unique(c(
  top30_bp_yeast$GOID,
  top30_bp_ecoli$GOID,
  top30_bp_human$GOID
))

#create one color map for all GO IDs, so same BP has same color in different sheets
all_colors <- colorRampPalette(brewer.pal(12, "Set1"))(length(all_top_goids))
color_map <- setNames(all_colors, all_top_goids)

# create xlsx and write the result
wb <- createWorkbook()

write_bp_sheet(wb, "Yeast_Top30_BP", top30_bp_yeast, color_map)
write_bp_sheet(wb, "Ecoli_Top30_BP", top30_bp_ecoli, color_map)
write_bp_sheet(wb, "Human_Top30_BP", top30_bp_human, color_map)

saveWorkbook(
  wb,
  "OUTPUT/Top30biological_process/top30bp_three_creatures.xlsx",
  overwrite = TRUE
)
