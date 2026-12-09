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
# 2. 读取数据 (metadata / ANI / AAI 固定为工作目录文件名；树文件手动选择)
# =======================================================
meta_file <- "s_change_cleaned_metadata.csv"
ani_file  <- "fastani_result_renamed.txt"
aai_file  <- "aai_all_vs_all_renamed.txt"

for (f in c(meta_file, ani_file, aai_file)) {
  if (!file.exists(f)) {
    stop("❌ 文件不存在: ", f, "；请确认它位于当前工作目录下。")
  }
}

message("📂 使用工作目录中的 metadata 文件: ", meta_file)
message("📂 使用工作目录中的 ANI 文件: ", ani_file)
message("📂 使用工作目录中的 AAI 文件: ", aai_file)

meta_df <- read.csv(meta_file, stringsAsFactors = FALSE)
meta_df$genus <- trimws(meta_df$genus)
meta_df$accession <- trimws(meta_df$accession)
meta_df$s <- trimws(meta_df$s)

ani_raw <- read.table(ani_file, sep = "	", header = FALSE, stringsAsFactors = FALSE)
colnames(ani_raw)[1:3] <- c("V1", "V2", "V3")
ani_raw$V1 <- trimws(ani_raw$V1)
ani_raw$V2 <- trimws(ani_raw$V2)
ani_mat <- ani_raw[, 1:3] %>%
  pivot_wider(names_from = V1, values_from = V3, values_fill = 0) %>%
  as.data.frame()
rownames(ani_mat) <- trimws(ani_mat$V2)
colnames(ani_mat) <- trimws(colnames(ani_mat))
ani_mat <- ani_mat[, -1, drop = FALSE]

aai_raw <- read.table(aai_file, sep = "	", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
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
message("🌳 请选择树文件 (如 .treefile / .nwk / 导出的 rooted tree) ...")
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
# 3.5 手动指定用于热图的17个基因组
#   - 仅保留这17个
#   - 顺序严格按照当前树文件中的顺序
#   - 其他所有颜色和绘图设置保持不变
# =======================================================
selected_keep_s <- c(
  "Actimicrobiumantarcticum",
  "JBDKJU01sp039796435",
  "JANMDS01sp031376405",
  "JANWWI01sp937944385",
  "Casimicrobiumsp016790165",
  "PALSA-1005sp003153335",
  "JACPUX01sp016192065",
  "UBA931sp031257235",
  "PALSA-1003sp035937415",
  "SRR32466021_bin.8",
  "SRR32466022_bin.6",
  "SRR32466031_bin.1",
  "SRR32466025_bin.17",
  "SRR32466052_bin.2",
  "PALSA-1003sp039934835",
  "CAIWHR01sp016720425",
  "VBCG01sp005881895"
)

# 只取这17个，但按树顺序重新排列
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

keep_ids <- tree_order_raw[tree_order_raw %in% selected_keep_s]

# 再检查是否同时存在于 ANI / AAI 矩阵中
keep_ids <- keep_ids[
  keep_ids %in% rownames(ani_mat) &
    keep_ids %in% colnames(ani_mat) &
    keep_ids %in% rownames(aai_mat) &
    keep_ids %in% colnames(aai_mat)
]

message("🌳 手动指定的基因组数: ", length(selected_keep_s))
message("✅ 最终用于热图的基因组数: ", length(keep_ids))

missing_ids <- setdiff(selected_keep_s, keep_ids)
if (length(missing_ids) > 0) {
  message("⚠️ 以下基因组未能在树/ANI/AAI中完全匹配，因此未进入热图：")
  print(missing_ids)
}

write.csv(
  data.frame(selected_genomes = keep_ids),
  "selected_genomes_for_heatmap_17.csv",
  row.names = FALSE
)
message("📝 已输出17基因组列表: selected_genomes_for_heatmap_17.csv")
print(keep_ids)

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
pdf("17genomes_ANI_AAI_heatmap_treeorder.pdf", width = 8, height = 8)
draw(ht, annotation_legend_list = lgd_list, merge_legend = TRUE)
dev.off()

message("🎉 热图生成完毕！文件保存在与 metadata 表格相同的目录下: 17genomes_ANI_AAI_heatmap_treeorder.pdf")
