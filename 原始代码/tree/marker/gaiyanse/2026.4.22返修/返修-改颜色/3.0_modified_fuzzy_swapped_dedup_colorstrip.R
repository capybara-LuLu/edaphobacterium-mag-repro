# ==============================================================================
# 0. 准备工作
# ==============================================================================
if (!requireNamespace("tidyverse", quietly = TRUE)) install.packages("tidyverse")
if (!requireNamespace("ape", quietly = TRUE)) install.packages("ape")
library(tidyverse)
library(ape)

# --- 🎨 你的专属配色 (Genus) ---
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
  "g__PALSA-1005"    = "#519999"  
)

# ==============================================================================
# 1. 自动读取 metadata 和树文件
# ==============================================================================
message("📂 请先选择 metadata 文件...")
input_file <- file.choose()

work_dir <- dirname(input_file)
setwd(work_dir)
message("✅ 工作目录已自动切换到: ", work_dir)
message("🚀 开始读取 metadata: ", basename(input_file))

if (grepl("csv$", input_file, ignore.case = TRUE)) {
  df <- read_csv(input_file, show_col_types = FALSE)
} else {
  df <- read_tsv(input_file, show_col_types = FALSE)
}

message("🌳 现在请选择树文件（.treefile / .contree / .nwk）...")
tree_file <- file.choose()
message("🚀 开始读取树文件: ", basename(tree_file))

tree <- read.tree(tree_file)
if (is.null(tree$tip.label)) stop("❌ 树文件读取失败，未找到 tip labels。")

# --- 安全检查：确保必要的列存在 ---
if (!"accession" %in% names(df)) stop("❌ 表格里没找到 'accession' 列！请检查文件格式。")
if (!"s" %in% names(df)) {
  message("⚠️ 没找到 's' 列，尝试使用 'accession' 代替...")
  df$s <- df$accession
}
if (!"checkm2_completeness" %in% names(df) | !"checkm2_contamination" %in% names(df)) {
  stop("❌ 表格里没找到 'checkm2_completeness' 或 'checkm2_contamination' 列，无法生成热图！")
}
if (!"genus" %in% names(df)) {
  stop("❌ 表格里没找到 'genus' 列，无法生成颜色和背景文件！")
}

# ==============================================================================
# 2. 清洗 metadata accession，并从树 tip 中粗略提取 accession
# ==============================================================================
message("🧹 清洗 accession，并执行树 tip -> accession 的粗略匹配...")

# metadata 中的 accession 清洗成标准格式
# 例如 GCA_025360885.1_ASM2536088v1_genomic -> GCA_025360885.1
# 例如 GCF_000123456.1.fna -> GCF_000123456.1

df <- df %>% 
  mutate(accession_clean = str_extract(accession, "GC[AF]_\\d+\\.\\d+"))

if (any(is.na(df$accession_clean))) {
  warning("⚠️ metadata 中有 accession 无法提取标准编号，请检查这些行：")
  print(df %>% filter(is.na(accession_clean)) %>% select(accession) %>% head(20))
}

# 物种标签：优先用 s，没有就退回 accession_clean
# 你也可以改成别的列，比如 species_name

df <- df %>%
  mutate(label_name = ifelse(is.na(s) | s == "", accession_clean, s))

# 从树 tip 中粗略提取 accession
# 关键点：iTOL 文件第一列必须是树里的原始 tip 名，而不是 accession_clean

tree_map <- tibble(tree_id = tree$tip.label) %>%
  mutate(accession_clean = str_extract(tree_id, "GC[AF]_\\d+\\.\\d+"))

if (any(is.na(tree_map$accession_clean))) {
  warning("⚠️ 树里有 tip 无法提取出标准 accession，这些 tip 将保留原名：")
  print(tree_map %>% filter(is.na(accession_clean)) %>% head(20))
}

# 用粗略提取出的 accession_clean 去 metadata 里匹配
# 如果同一个 accession 出现多次，只保留第一条

df_key <- df %>%
  distinct(accession_clean, .keep_all = TRUE)

itol_df <- tree_map %>%
  left_join(df_key, by = "accession_clean") %>%
  mutate(
    label_name = ifelse(is.na(label_name) | label_name == "", tree_id, label_name),
    genus      = ifelse(is.na(genus) | genus == "", "Unclassified", genus),
    checkm2_completeness = ifelse(is.na(checkm2_completeness), NA, checkm2_completeness),
    checkm2_contamination = ifelse(is.na(checkm2_contamination), NA, checkm2_contamination)
  ) %>%
  distinct(tree_id, .keep_all = TRUE)

# 检查是否仍有重复 tree_id
# 正常情况下这里应为空；若不为空，说明上游 metadata 仍存在异常一对多匹配

dup_tree_ids <- itol_df %>%
  count(tree_id) %>%
  filter(n > 1)

if (nrow(dup_tree_ids) > 0) {
  warning("⚠️ 仍检测到重复 tree_id，iTOL 可能会跳过重复定义：")
  print(dup_tree_ids)
}

# 输出检查表，方便核对
output_dir <- "itol_files_with_heatmaps"
if (dir.exists(output_dir)) unlink(output_dir, recursive = TRUE)
dir.create(output_dir)

check_file <- file.path(output_dir, "rename_check_table.tsv")
write_tsv(
  itol_df %>%
    transmute(tree_id, accession_clean, matched_accession = accession, label_name, genus,
              checkm2_completeness, checkm2_contamination),
  check_file
)

matched_n <- sum(!is.na(itol_df$accession))
unmatched_n <- sum(is.na(itol_df$accession))
message("✅ 匹配成功: ", matched_n, " 个 tip")
message("⚠️ 未匹配到 metadata: ", unmatched_n, " 个 tip")

# ==============================================================================
# 3. 生成文件 A: ID 替换 (Labels)
# ==============================================================================
message("🏷️ 生成标签替换文件...")
outfile_labels <- file.path(output_dir, "iTOL_labels_rename.txt")
cat("LABELS\nSEPARATOR TAB\nDATA\n", file = outfile_labels)

itol_df %>%
  transmute(line = paste(tree_id, label_name, sep = "\t")) %>%
  pull(line) %>% write_lines(outfile_labels, append = TRUE)

# ==============================================================================
# 4. 生成文件 B: 树枝颜色 (Branch Colors)
# ==============================================================================
message("🎨 生成树枝颜色文件...")
df_color <- itol_df %>%
  distinct(tree_id, .keep_all = TRUE) %>%
  mutate(color = ifelse(genus %in% names(genus_colors), genus_colors[genus], "#808080"))

outfile_branch <- file.path(output_dir, "iTOL_branch_colors.txt")
cat("TREE_COLORS\nSEPARATOR TAB\n", file = outfile_branch)
cat("LEGEND_TITLE\tGenus\n", file = outfile_branch, append = TRUE)
cat(paste0("LEGEND_SHAPES\t", paste(rep("1", length(genus_colors)), collapse="\t"), "\n"), file = outfile_branch, append = TRUE)
cat(paste0("LEGEND_COLORS\t", paste(unname(genus_colors), collapse="\t"), "\n"), file = outfile_branch, append = TRUE)
cat(paste0("LEGEND_LABELS\t", paste(names(genus_colors), collapse="\t"), "\n"), file = outfile_branch, append = TRUE)
cat("DATA\n", file = outfile_branch, append = TRUE)

df_color %>%
  transmute(line = paste(tree_id, "branch", color, "normal", sep = "\t")) %>%
  pull(line) %>% write_lines(outfile_branch, append = TRUE)

# ==============================================================================
# 5. 生成文件 C: 背景填充 (Genus Background - Range)
# ==============================================================================
message("🖌️ 生成背景填充文件...")
outfile_range <- file.path(output_dir, "iTOL_genus_filled.txt")
cat("TREE_COLORS\nSEPARATOR TAB\nDATASET_LABEL\tGenus_Background\nCOLOR\t#000000\n", file = outfile_range)
cat("DATA\n", file = outfile_range, append = TRUE)

df_color %>%
  transmute(line = paste(tree_id, "range", color, genus, sep = "\t")) %>%
  pull(line) %>% write_lines(outfile_range, append = TRUE)


# ============================================================================== 
# 5b. 生成文件 C2: 属颜色条带圆环 (Genus Color Strip Ring)
# ============================================================================== 
message("🌈 生成属颜色条带圆环文件...")
outfile_strip <- file.path(output_dir, "iTOL_genus_colorstrip.txt")

cat("DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tGenus_ColorStrip\nCOLOR\t#000000\n", file = outfile_strip)
cat("LEGEND_TITLE\tGenus\n", file = outfile_strip, append = TRUE)
cat(paste0("LEGEND_SHAPES\t", paste(rep("1", length(genus_colors)), collapse="\t"), "\n"), file = outfile_strip, append = TRUE)
cat(paste0("LEGEND_COLORS\t", paste(unname(genus_colors), collapse="\t"), "\n"), file = outfile_strip, append = TRUE)
cat(paste0("LEGEND_LABELS\t", paste(names(genus_colors), collapse="\t"), "\n"), file = outfile_strip, append = TRUE)
cat("STRIP_WIDTH\t40\nMARGIN\t20\nBORDER_WIDTH\t0.5\nBORDER_COLOR\t#ffffff\n", file = outfile_strip, append = TRUE)
cat("DATA\n", file = outfile_strip, append = TRUE)

df_color %>%
  transmute(line = paste(tree_id, color, genus, sep = "\t")) %>%
  pull(line) %>% write_lines(outfile_strip, append = TRUE)

# ==============================================================================
# 6. 生成文件 D: 完整度热图 (Completeness Heatmap)
# ==============================================================================
message("📊 生成完整度热图...")
outfile_comp <- file.path(output_dir, "iTOL_heatmap_completeness.txt")

cat("DATASET_HEATMAP\nSEPARATOR TAB\nDATASET_LABEL\tCompleteness\nCOLOR\t#000000\n", file = outfile_comp)
cat("FIELD_LABELS\tCompleteness\n", file = outfile_comp, append = TRUE)
cat("COLOR_MIN\t#ffffff\nCOLOR_MAX\t#b6b3d6\n", file = outfile_comp, append = TRUE)
cat("MARGIN\t10\nSTRIP_WIDTH\t30\n", file = outfile_comp, append = TRUE)
cat("DATA\n", file = outfile_comp, append = TRUE)

itol_df %>%
  filter(!is.na(checkm2_completeness)) %>%
  transmute(line = paste(tree_id, checkm2_completeness, sep = "\t")) %>%
  pull(line) %>% write_lines(outfile_comp, append = TRUE)

# ==============================================================================
# 7. 生成文件 E: 污染度热图 (Contamination Heatmap)
# ==============================================================================
message("📊 生成污染度热图...")
outfile_cont <- file.path(output_dir, "iTOL_heatmap_contamination.txt")

cat("DATASET_HEATMAP\nSEPARATOR TAB\nDATASET_LABEL\tContamination\nCOLOR\t#000000\n", file = outfile_cont)
cat("FIELD_LABELS\tContamination\n", file = outfile_cont, append = TRUE)
cat("COLOR_MIN\t#ffffff\nCOLOR_MAX\t#e9687a\n", file = outfile_cont, append = TRUE)
cat("MARGIN\t5\nSTRIP_WIDTH\t30\n", file = outfile_cont, append = TRUE)
cat("DATA\n", file = outfile_cont, append = TRUE)

itol_df %>%
  filter(!is.na(checkm2_contamination)) %>%
  transmute(line = paste(tree_id, checkm2_contamination, sep = "\t")) %>%
  pull(line) %>% write_lines(outfile_cont, append = TRUE)

# ==============================================================================
# 结束
# ==============================================================================
message("\n🎉 生成完毕！请去工作目录下的: itol_files_with_heatmaps 文件夹查看")
message("包含以下 7 个文件：")
message("1. iTOL_labels_rename.txt            (ID 变物种名)")
message("2. iTOL_branch_colors.txt            (树枝按属变色)")
message("3. iTOL_genus_filled.txt             (背景填充)")
message("4. iTOL_genus_colorstrip.txt          (属颜色条带圆环)
")
message("5. iTOL_heatmap_completeness.txt     (完整度热图)")
message("6. iTOL_heatmap_contamination.txt    (污染度热图)")
message("7. rename_check_table.tsv            (匹配检查表)")
