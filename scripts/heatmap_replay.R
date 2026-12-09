# Reconstruct the ANI/AAI composite heatmap panels from archived or recomputed pairwise tables.
# Usage: Rscript heatmap_replay.R RAW fresh_output_dir 17|117|186 [cleaned_input_dir]
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% c(3L,4L) || !args[3] %in% c("17","117","186")) {
  stop("Use: Rscript heatmap_replay.R RAW new_output_dir 17|117|186 [cleaned_input_dir]")
}
suppressPackageStartupMessages({ library(ape); library(ComplexHeatmap); library(circlize); library(grid) })
src <- file.path(normalizePath(args[1]),"tree","16s","mini-heatmap")
cleaned_src <- if (length(args)==4L) normalizePath(args[4],mustWork=TRUE) else src
out <- args[2]; n <- as.integer(args[3])
dir.create(dirname(out), showWarnings=FALSE, recursive=TRUE)
if (!dir.create(out, showWarnings=FALSE)) stop("Choose a new output directory: ",out)
setwd(out)
meta_df <- read.csv(file.path(cleaned_src,"s_change_cleaned_metadata.csv"), stringsAsFactors=FALSE)
meta_df$s <- trimws(meta_df$s); meta_df$genus <- trimws(meta_df$genus)
if (anyDuplicated(meta_df$accession) || anyDuplicated(meta_df$s)) stop("Duplicate ID in metadata")

tree_file <- if (n %in% c(17L, 117L)) "117片叶子大树.txt" else "大树完整版-重跑1.0"
tree <- ape::read.tree(file.path(src,tree_file))
tree_accessions <- sub("^(GC[AF]_[0-9]+[.][0-9]+|SRR[0-9]+_bin[.][0-9]+).*","\\1",tree$tip.label)
all_order <- meta_df$s[match(tree_accessions, meta_df$accession)]
if (anyNA(all_order) || anyDuplicated(all_order)) stop("Missing or duplicate tip identification")

if (n == 17L) {
  chosen <- read.csv(file.path(src,"selected_genomes_for_heatmap_17.csv"))$selected_genomes
  keep_ids <- all_order[all_order %in% chosen]
  if (length(keep_ids)!=n || !identical(keep_ids,chosen)) stop("Archived 17-genome order differs from tree order")
} else if (n == 117L) {
  keep_ids <- all_order
  if (length(keep_ids)!=117L) stop("Expected 117 tips from 117-leaf tree")
} else {
  chosen <- read.csv(file.path(src,"selected_genomes_for_heatmap.csv"))$s
  keep_ids <- all_order[all_order %in% chosen]
  if (length(keep_ids)!=n || !identical(keep_ids,chosen)) stop("Archived 186-genome order differs from tree order")
}
write.table(data.frame(row=seq_along(keep_ids),taxon=keep_ids),"order.tsv",sep="\t",quote=FALSE,row.names=FALSE)

read_pairs <- function(filename, header) {
  dat <- read.delim(file.path(cleaned_src,filename),header=header,stringsAsFactors=FALSE,check.names=FALSE)
  query <- trimws(dat[[1]]); reference <- trimws(dat[[2]]); values <- as.numeric(dat[[3]])
  if (anyDuplicated(data.frame(query,reference)) || anyNA(values) ||
      any(!query %in% meta_df$s) || any(!reference %in% meta_df$s)) stop("Invalid comparison table: ",filename)
  mat <- matrix(NA_real_,n,n,dimnames=list(keep_ids,keep_ids))
  ri <- match(reference,keep_ids); ci <- match(query,keep_ids)
  use <- !is.na(ri) & !is.na(ci)
  mat[cbind(ri[use],ci[use])] <- values[use]
  mat
}
ani_matrix <- read_pairs("fastani_result_renamed.txt",FALSE)
aai_matrix <- read_pairs("aai_all_vs_all_renamed.txt",TRUE)
write.table(ani_matrix,"ANI.tsv",sep="\t",quote=FALSE,col.names=NA,na="NA")
write.table(aai_matrix,"AAI.tsv",sep="\t",quote=FALSE,col.names=NA,na="NA")
mags <- grepl("^SRR",keep_ids)
sub_ani <- ani_matrix[mags,mags]; sub_aai <- aai_matrix[mags,mags]
write.table(data.frame(metric=c("ANI","AAI"),genomes=n,total_cells=n*n,
  measured=c(sum(!is.na(ani_matrix)),sum(!is.na(aai_matrix))),
  missing=c(sum(is.na(ani_matrix)),sum(is.na(aai_matrix))),
  min_focal_nonself=c(min(sub_ani[row(sub_ani)!=col(sub_ani)]),min(sub_aai[row(sub_aai)!=col(sub_aai)])),
  max_focal_nonself=c(max(sub_ani[row(sub_ani)!=col(sub_ani)]),max(sub_aai[row(sub_aai)!=col(sub_aai)]))),
  "counts.tsv",sep="\t",quote=FALSE,row.names=FALSE)

# The archive's pivot_wider(..., values_fill=0) controls the display only.
ani_matrix[is.na(ani_matrix)] <- 0
aai_matrix[is.na(aai_matrix)] <- 0
matched_indices <- match(keep_ids, meta_df$s)
genus_vector <- meta_df$genus[matched_indices]
genus_vector[is.na(genus_vector) | genus_vector == ""] <- "Unknown"

genus_colors <- c(
  "g__Actimicrobium" = "#eaeaea",
  "g__JBDKJU01"      = "#bc5090",
  "g__JANMDS01"      = "#7bc0cd",
  "g__JANWWI01"      = "#3c9bc9",
  "g__Casimicrobium" = "#d6eadf",
  "g__PALSA-1005"    = "#519999",
  "g__JACPUX01"      = "#Ffe699",
  "g__UBA931"        = "#58508d",
  "g__PALSA-1003"    = "#b6b3d6",
  "g__CAIWHR01"      = "#e9687a",
  "g__VBCG01"        = "#fbe0e0",
  "Unknown"          = "grey50"
)
if (!any(genus_vector == "Unknown")) {
  genus_colors <- genus_colors[names(genus_colors) != "Unknown"]
}

genus_vector <- factor(genus_vector, levels = names(genus_colors))
text_colors <- genus_colors[as.character(genus_vector)]
text_colors[is.na(text_colors)] <- "black"

left_anno <- rowAnnotation(
  Genus = genus_vector,
  col = list(Genus = genus_colors),
  show_annotation_name = FALSE,
  width = unit(2.5, "mm"),
  simple_anno_size_adjust = TRUE,
  annotation_legend_param = list(
    title = "Genus",
    title_gp = gpar(fontsize = 9, fontface = "bold"),
    labels_gp = gpar(fontsize = 7),
    grid_height = unit(4, "mm"),
    grid_width = unit(4, "mm")
  )
)

top_anno <- HeatmapAnnotation(
  Genus = genus_vector,
  col = list(Genus = genus_colors),
  show_annotation_name = FALSE,
  show_legend = FALSE,
  height = unit(2.5, "mm"),
  simple_anno_size_adjust = TRUE
)

purple_col <- "#662D91"
white_col  <- "#FFFFFF"
blue_col   <- "#5293c9"
pink_col   <- "#F48FB1"

ani_colors_hex <- c(blue_col, white_col, purple_col)
aai_colors_hex <- c(pink_col, white_col, purple_col)
diag_col <- purple_col

col_ani_data <- colorRamp2(c(0, 95, 100), ani_colors_hex)
col_aai_data <- colorRamp2(c(0, 65, 100), aai_colors_hex)
col_ani_visual <- colorRamp2(c(0, 50, 100), ani_colors_hex)
col_aai_visual <- colorRamp2(c(0, 50, 100), aai_colors_hex)

lgd_ani <- Legend(
  col_fun = col_ani_visual, title = "ANI", at = c(0, 50, 100), labels = c("0", "95", "100"),
  title_gp = gpar(fontface = "bold", fontsize = 9), labels_gp = gpar(fontsize = 7),
  direction = "vertical", grid_height = unit(4, "mm"), grid_width = unit(4, "mm")
)

lgd_aai <- Legend(
  col_fun = col_aai_visual, title = "AAI", at = c(0, 50, 100), labels = c("0", "65", "100"),
  title_gp = gpar(fontface = "bold", fontsize = 9), labels_gp = gpar(fontsize = 7),
  direction = "vertical", grid_height = unit(4, "mm"), grid_width = unit(4, "mm")
)

lgd_list <- packLegend(lgd_ani, lgd_aai)

label_fs <- if (n == 17L) 7 else 3
cell_lwd <- if (n == 17L) 1 else 0.4

ht <- Heatmap(
  matrix = ani_matrix,
  name = "Similarity",
  show_heatmap_legend = FALSE,
  width = unit(120, "mm"), height = unit(120, "mm"),

  show_row_names = TRUE, show_column_names = TRUE,
  row_names_side = "left",
  column_names_side = "top",
  column_names_rot = 45,
  left_annotation = left_anno,
  top_annotation = top_anno,

  cluster_rows = FALSE,
  cluster_columns = FALSE,

  rect_gp = gpar(type = "none"),
  column_names_gp = gpar(fontsize = label_fs, fontface = "bold", col = text_colors),
  row_names_gp = gpar(fontsize = label_fs, fontface = "bold", col = text_colors),
  use_raster = (n > 50L),

  cell_fun = function(j, i, x, y, width, height, fill) {
    if (i == j) {
      grid.rect(x, y, width, height, gp = gpar(fill = diag_col, col = "white", lwd = cell_lwd))
    } else if (i > j) {
      val <- ani_matrix[i, j]
      grid.rect(x, y, width, height, gp = gpar(fill = col_ani_data(val), col = "white", lwd = cell_lwd))
    } else {
      val <- aai_matrix[i, j]
      grid.rect(x, y, width, height, gp = gpar(fill = col_aai_data(val), col = "white", lwd = cell_lwd))
    }
  },
  border = FALSE
)

pdf("heatmap.pdf", width=9, height=8.5)
draw(ht, annotation_legend_list=lgd_list, merge_legend=TRUE, padding=unit(c(4, 4, 8, 4), "mm"))
dev.off()
