# ==============================================================================
# 1. 检查并安装必要包
# ==============================================================================
cran_packages <- c("circlize", "tidyr", "dplyr")
for (pkg in cran_packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}

if (!require("ComplexHeatmap", character.only = TRUE)) {
  if (!require("BiocManager", character.only = TRUE)) install.packages("BiocManager")
  BiocManager::install("ComplexHeatmap")
  library(ComplexHeatmap)
}

if (!require("ape", character.only = TRUE)) install.packages("ape")

library(ComplexHeatmap)
library(circlize)
library(tidyr)
library(dplyr)
library(grid)
library(ape)

# =======================================================
# 2. 读取数据 (包含自动去除潜在的空格)
# =======================================================
message("📂 1/4: 请选择 metadata 表格 (s_change_cleaned_metadata.csv) ...")
meta_file <- file.choose()
setwd(dirname(meta_file))
meta_df <- read.csv(meta_file, stringsAsFactors = FALSE)

meta_df$genus <- trimws(meta_df$genus)
meta_df$accession <- trimws(meta_df$accession)
meta_df$s <- trimws(meta_df$s)

message("📂 2/4: 请选择 fastANI 结果文件 (fastani_result_renamed.txt) ...")
ani_raw <- read.table(file.choose(), sep = "\t", header = FALSE, stringsAsFactors = FALSE)
colnames(ani_raw)[1:3] <- c("V1", "V2", "V3")
ani_raw$V1 <- trimws(ani_raw$V1)
ani_raw$V2 <- trimws(ani_raw$V2)
ani_mat <- ani_raw[, 1:3] %>%
  pivot_wider(names_from = V1, values_from = V3, values_fill = 0) %>%
  as.data.frame()
rownames(ani_mat) <- trimws(ani_mat$V2)
colnames(ani_mat) <- trimws(colnames(ani_mat))
ani_mat <- ani_mat[, -1, drop = FALSE]

message("📂 3/4: 请选择 AAI 结果文件 (aai_all_vs_all_renamed.txt) ...")
aai_raw <- read.table(file.choose(), sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
aai_raw[, 1] <- trimws(aai_raw[, 1])
aai_raw[, 2] <- trimws(aai_raw[, 2])
aai_mat <- aai_raw[, c(1, 2, 3)] %>%
  pivot_wider(names_from = 1, values_from = 3, values_fill = 0) %>%
  as.data.frame()
rownames(aai_mat) <- trimws(aai_mat[, 1])
colnames(aai_mat) <- trimws(colnames(aai_mat))
aai_mat <- aai_mat[, -1, drop = FALSE]

# =======================================================
# 3. 读取重新定根的树，提取正确顺序并替换物种名
# =======================================================
message("🌳 4/4: 请选择你【重新定根后】的树文件 (如 .treefile 或 .nwk) ...")
tree_file <- file.choose()
tree <- read.tree(tree_file)

ordered_tips_long <- tree$tip.label
# (💡 提示：如果画出来的图上下颠倒了，只需要去掉下面这行代码的注释 `#` 再次运行即可)
# ordered_tips_long <- rev(ordered_tips_long)

ordered_s_names <- sapply(ordered_tips_long, function(tip) {
  idx <- which(sapply(meta_df$accession, function(acc) grepl(acc, tip, fixed = TRUE)))
  if (length(idx) > 0) return(meta_df$s[idx[1]])
  return(NA)
})

tree_order_raw <- unname(ordered_s_names[!is.na(ordered_s_names)])
message("✅ 成功提取到新树的顺序并转换了物种名！")

# =======================================================
# 3.5 严格按照当前树文件中的基因组和顺序作图
#   - 不再额外按属删减
#   - 保持其他所有颜色和绘图设置不变
#   - 仅过滤掉无法在 ANI/AAI 中匹配到的条目
# =======================================================
tree_meta <- data.frame(
  s = tree_order_raw,
  stringsAsFactors = FALSE
) %>%
  left_join(
    meta_df %>% select(s, genus, accession),
    by = "s"
  )

tree_meta$genus <- trimws(tree_meta$genus)
tree_meta$genus[is.na(tree_meta$genus) | tree_meta$genus == ""] <- "Unknown"
tree_meta$order_in_tree <- seq_len(nrow(tree_meta))

keep_ids <- unique(tree_meta$s)

message("🌳 树中转换后的基因组数: ", length(keep_ids))
write.csv(tree_meta, "selected_genomes_for_heatmap.csv", row.names = FALSE)
message("📝 已输出树顺序基因组列表: selected_genomes_for_heatmap.csv")

# =======================================================
# 4. 对齐矩阵顺序
# =======================================================
align_matrix <- function(raw_mat, ids) {
  ids <- unique(ids)
  ids <- ids[ids %in% rownames(raw_mat) & ids %in% colnames(raw_mat)]
  new_mat <- matrix(0, nrow = length(ids), ncol = length(ids), dimnames = list(ids, ids))
  if (length(ids) > 0) {
    new_mat[ids, ids] <- as.matrix(raw_mat[ids, ids, drop = FALSE])
  }
  return(new_mat)
}

ani_matrix <- align_matrix(ani_mat, keep_ids)
aai_matrix <- align_matrix(aai_mat, keep_ids)

# =======================================================
# 5. 读取元数据并匹配颜色 (左侧条带与文字变色)
# =======================================================
matched_indices <- match(keep_ids, meta_df$s)
genus_vector <- meta_df$genus[matched_indices]
genus_vector[is.na(genus_vector) | genus_vector == ""] <- "Unknown"

genus_colors <- c(
  "g__Actimicrobium" = "#eaeaea",
  "g__VBCG01"        = "#fbe0e0",
  "g__PALSA-1003"    = "#b6b3d6",
  "g__Casimicrobium" = "#d6eadf",
  "g__CAIWHR01"      = "#e9687a",
  "g__UBA931"        = "#58508d",
  "g__JACPUX01"      = "#Ffe699",
  "g__JANMDS01"      = "#7bc0cd",
  "g__JANWWI01"      = "#3c9bc9",
  "g__JBDKJU01"      = "#bc5090",
  "g__PALSA-1005"    = "#519999",
  "Unknown"          = "grey50"
)

genus_vector <- factor(genus_vector, levels = names(genus_colors))
text_colors <- genus_colors[as.character(genus_vector)]
text_colors[is.na(text_colors)] <- "black"

left_anno <- rowAnnotation(
  Genus = genus_vector,
  col = list(Genus = genus_colors),
  show_annotation_name = FALSE,
  width = unit(2, "mm"),
  simple_anno_size_adjust = TRUE,
  annotation_legend_param = list(
    title = "Genus",
    title_gp = gpar(fontsize = 8, fontface = "bold"),
    labels_gp = gpar(fontsize = 6),
    grid_height = unit(4, "mm"),
    grid_width = unit(4, "mm")
  )
)

# =======================================================
# 6. 定义 ANI/AAI 颜色和图例
# =======================================================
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
  title_gp = gpar(fontface = "bold", fontsize = 8), labels_gp = gpar(fontsize = 6),
  direction = "vertical", grid_height = unit(4, "mm"), grid_width = unit(4, "mm")
)

lgd_aai <- Legend(
  col_fun = col_aai_visual, title = "AAI", at = c(0, 50, 100), labels = c("0", "65", "100"),
  title_gp = gpar(fontface = "bold", fontsize = 8), labels_gp = gpar(fontsize = 6),
  direction = "vertical", grid_height = unit(4, "mm"), grid_width = unit(4, "mm")
)

lgd_list <- packLegend(lgd_ani, lgd_aai)

# =======================================================
# 7. 绘制并输出带有自定义顺序的热图
# =======================================================
ht <- Heatmap(
  matrix = ani_matrix,
  name = "Similarity",
  width = unit(120, "mm"), height = unit(120, "mm"),

  show_row_names = TRUE, show_column_names = TRUE,
  row_names_side = "left",
  column_names_side = "top",
  column_names_rot = 45,
  left_annotation = left_anno,

  cluster_rows = FALSE,
  cluster_columns = FALSE,

  rect_gp = gpar(type = "none"),
  column_names_gp = gpar(fontsize = 3, fontface = "bold", col = text_colors),
  row_names_gp = gpar(fontsize = 3, fontface = "bold", col = text_colors),
  use_raster = TRUE,

  cell_fun = function(j, i, x, y, width, height, fill) {
    if (i == j) {
      grid.rect(x, y, width, height, gp = gpar(fill = diag_col, col = "white", lwd = 1))
    } else if (i > j) {
      val <- ani_matrix[i, j]
      grid.rect(x, y, width, height, gp = gpar(fill = col_ani_data(val), col = "white", lwd = 1))
    } else {
      val <- aai_matrix[i, j]
      grid.rect(x, y, width, height, gp = gpar(fill = col_aai_data(val), col = "white", lwd = 1))
    }
  },
  border = FALSE
)

graphics.off()
message("正在生成按筛选后树顺序排序的 ANI/AAI 规整热图 PDF...")
pdf("3.0Heatmap_Ordered_by_New_Tree_reduced.pdf", width = 8, height = 8)
draw(ht, annotation_legend_list = lgd_list, merge_legend = TRUE)
dev.off()

message("🎉 热图生成完毕！文件保存在与 metadata 表格相同的目录下: 3.0Heatmap_Ordered_by_New_Tree_reduced.pdf")
