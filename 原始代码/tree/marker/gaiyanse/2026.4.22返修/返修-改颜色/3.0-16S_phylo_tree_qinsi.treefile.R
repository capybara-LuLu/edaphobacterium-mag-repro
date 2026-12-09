if (!requireNamespace("tidyverse", quietly = TRUE)) install.packages("tidyverse")
if (!requireNamespace("ape", quietly = TRUE)) install.packages("ape")
library(tidyverse)
library(ape)

# ==============================================================================
# 0. 准备工作
# ==============================================================================
tree_file    <- "16S_phylo_tree_qinsi.treefile"
mapping_file <- "16S_tree_label_to_full_id_mapping.csv"
meta_file    <- "s_change_cleaned_metadata.csv"

output_dir <- "itol_files_with_heatmaps"
if (dir.exists(output_dir)) unlink(output_dir, recursive = TRUE)
dir.create(output_dir)

message("✅ 当前工作目录: ", getwd())
message("🚀 开始读取 metadata: ", meta_file)
df <- read_csv(meta_file, show_col_types = FALSE)

message("🚀 开始读取树文件: ", tree_file)
tree <- read.tree(tree_file)
if (is.null(tree$tip.label)) stop("❌ 树文件读取失败，未找到 tip labels。")

message("🚀 开始读取 mapping 文件: ", mapping_file)
map_df <- read_csv(mapping_file, show_col_types = FALSE)

# --- 🎨 保留你原来的专属配色 (Genus) ---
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
# 1. 安全检查
# ==============================================================================
if (!"accession" %in% names(df)) stop("❌ metadata 里没找到 'accession' 列！")
if (!"s" %in% names(df)) {
  message("⚠️ 没找到 's' 列，自动使用 accession 代替。")
  df$s <- df$accession
}
if (!"checkm2_completeness" %in% names(df) | !"checkm2_contamination" %in% names(df)) {
  stop("❌ metadata 里没找到 'checkm2_completeness' 或 'checkm2_contamination' 列！")
}
if (!"genus" %in% names(df)) stop("❌ metadata 里没找到 'genus' 列！")
if (!all(c("tree_label", "full_id") %in% names(map_df))) {
  stop("❌ mapping 文件必须包含 'tree_label' 和 'full_id' 两列！")
}

# ==============================================================================
# 2. 清洗 metadata
# ==============================================================================
message("🧹 清洗 metadata ...")

extract_accession <- function(x) {
  str_extract(x, "GC[AF]_\\d+\\.\\d+|SRR\\d+_bin\\.\\d+")
}

df <- df %>%
  mutate(
    accession = str_trim(as.character(accession)),
    accession_clean = extract_accession(accession),
    genus = str_trim(as.character(genus)),
    s = str_trim(as.character(s)),
    p = if ("p" %in% names(.)) str_trim(as.character(p)) else NA_character_,
    c = if ("c" %in% names(.)) str_trim(as.character(c)) else NA_character_,
    o = if ("o" %in% names(.)) str_trim(as.character(o)) else NA_character_,
    f = if ("f" %in% names(.)) str_trim(as.character(f)) else NA_character_,
    checkm2_completeness = suppressWarnings(as.numeric(checkm2_completeness)),
    checkm2_contamination = suppressWarnings(as.numeric(checkm2_contamination))
  ) %>%
  mutate(
    label_name = ifelse(is.na(s) | s == "", accession_clean, s)
  )

if (any(is.na(df$accession_clean))) {
  warning("⚠️ metadata 中有 accession 无法提取标准编号，请检查：")
  print(df %>% filter(is.na(accession_clean)) %>% select(accession) %>% head(20))
}

df_key <- df %>%
  filter(!is.na(accession_clean), accession_clean != "") %>%
  distinct(accession_clean, .keep_all = TRUE)

# ==============================================================================
# 3. 处理 mapping：树残缺 tip -> full_id -> accession_clean
# ==============================================================================
message("🔗 用 mapping 补全树 tip ...")

map_df2 <- map_df %>%
  mutate(
    tree_label = as.character(tree_label),
    full_id = str_trim(as.character(full_id)),
    accession_clean = extract_accession(full_id)
  )

if (any(is.na(map_df2$accession_clean))) {
  warning("⚠️ mapping 中有 full_id 无法提取 accession_clean，请检查：")
  print(map_df2 %>% filter(is.na(accession_clean)) %>% head(20))
}

# ==============================================================================
# 4. 树 tip -> mapping -> metadata
# ==============================================================================
tree_map <- tibble(tree_id = tree$tip.label) %>%
  left_join(map_df2, by = c("tree_id" = "tree_label")) %>%
  left_join(df_key, by = "accession_clean") %>%
  mutate(
    label_name = ifelse(is.na(label_name) | label_name == "", 
                        ifelse(!is.na(full_id), full_id, tree_id), 
                        label_name),
    genus = ifelse(is.na(genus) | genus == "", "Unclassified", genus),
    p = ifelse(is.na(p) | p == "", "Unknown", p),
    c = ifelse(is.na(c) | c == "", "Unknown", c),
    o = ifelse(is.na(o) | o == "", "Unknown", o),
    f = ifelse(is.na(f) | f == "", "Unknown", f)
  ) %>%
  distinct(tree_id, .keep_all = TRUE)

dup_tree_ids <- tree_map %>%
  count(tree_id) %>%
  filter(n > 1)

if (nrow(dup_tree_ids) > 0) {
  warning("⚠️ 检测到重复 tree_id：")
  print(dup_tree_ids)
}

matched_n <- sum(!is.na(tree_map$accession))
unmatched_n <- sum(is.na(tree_map$accession))
message("✅ 匹配成功: ", matched_n, " 个 tip")
message("⚠️ 未匹配到 metadata: ", unmatched_n, " 个 tip")

# 输出核对表
check_file <- file.path(output_dir, "rename_check_table.tsv")
write_tsv(
  tree_map %>%
    transmute(
      tree_id,
      full_id,
      accession_clean,
      matched_accession = accession,
      label_name,
      genus,
      p, c, o, f,
      checkm2_completeness,
      checkm2_contamination
    ),
  check_file
)

# ==============================================================================
# 5. 颜色映射：严格沿用你原来的 genus_colors
# ==============================================================================
df_color <- tree_map %>%
  distinct(tree_id, .keep_all = TRUE) %>%
  mutate(
    color = ifelse(genus %in% names(genus_colors), genus_colors[genus], "#808080")
  )

# 检查哪些 genus 没有预设颜色
missing_genus <- sort(unique(df_color$genus[!df_color$genus %in% names(genus_colors)]))
if (length(missing_genus) > 0) {
  message("⚠️ 以下 genus 不在预设颜色表中，将使用灰色 #808080：")
  print(missing_genus)
}

# ==============================================================================
# 6. 生成文件 A: ID 替换 (Labels)
# ==============================================================================
message("🏷️ 生成标签替换文件...")
outfile_labels <- file.path(output_dir, "iTOL_labels_rename.txt")
cat("LABELS\nSEPARATOR TAB\nDATA\n", file = outfile_labels)

df_color %>%
  transmute(line = paste(tree_id, label_name, sep = "\t")) %>%
  pull(line) %>%
  write_lines(outfile_labels, append = TRUE)

# ==============================================================================
# 7. 生成文件 B: 树枝颜色 (Branch Colors)
# ==============================================================================
message("🎨 生成树枝颜色文件...")
outfile_branch <- file.path(output_dir, "iTOL_branch_colors.txt")

cat("TREE_COLORS\nSEPARATOR TAB\n", file = outfile_branch)
cat("LEGEND_TITLE\tGenus\n", file = outfile_branch, append = TRUE)
cat(paste0("LEGEND_SHAPES\t", paste(rep("1", length(genus_colors)), collapse = "\t"), "\n"),
    file = outfile_branch, append = TRUE)
cat(paste0("LEGEND_COLORS\t", paste(unname(genus_colors), collapse = "\t"), "\n"),
    file = outfile_branch, append = TRUE)
cat(paste0("LEGEND_LABELS\t", paste(names(genus_colors), collapse = "\t"), "\n"),
    file = outfile_branch, append = TRUE)
cat("DATA\n", file = outfile_branch, append = TRUE)

df_color %>%
  transmute(line = paste(tree_id, "branch", color, "normal", sep = "\t")) %>%
  pull(line) %>%
  write_lines(outfile_branch, append = TRUE)

# ==============================================================================
# 8. 生成文件 C: 背景填充 (Genus Background - Range)
# ==============================================================================
message("🖌️ 生成背景填充文件...")
outfile_range <- file.path(output_dir, "iTOL_genus_filled.txt")

cat("TREE_COLORS\nSEPARATOR TAB\nDATASET_LABEL\tGenus_Background\nCOLOR\t#000000\n",
    file = outfile_range)
cat("DATA\n", file = outfile_range, append = TRUE)

df_color %>%
  transmute(line = paste(tree_id, "range", color, genus, sep = "\t")) %>%
  pull(line) %>%
  write_lines(outfile_range, append = TRUE)

# ==============================================================================
# 9. 生成文件 C2: 属颜色条带圆环 (Genus Color Strip Ring)
# ==============================================================================
message("🌈 生成属颜色条带圆环文件...")
outfile_strip <- file.path(output_dir, "iTOL_genus_colorstrip.txt")

cat("DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tGenus_ColorStrip\nCOLOR\t#000000\n",
    file = outfile_strip)
cat("LEGEND_TITLE\tGenus\n", file = outfile_strip, append = TRUE)
cat(paste0("LEGEND_SHAPES\t", paste(rep("1", length(genus_colors)), collapse = "\t"), "\n"),
    file = outfile_strip, append = TRUE)
cat(paste0("LEGEND_COLORS\t", paste(unname(genus_colors), collapse = "\t"), "\n"),
    file = outfile_strip, append = TRUE)
cat(paste0("LEGEND_LABELS\t", paste(names(genus_colors), collapse = "\t"), "\n"),
    file = outfile_strip, append = TRUE)
cat("STRIP_WIDTH\t40\nMARGIN\t20\nBORDER_WIDTH\t0.5\nBORDER_COLOR\t#ffffff\n",
    file = outfile_strip, append = TRUE)
cat("DATA\n", file = outfile_strip, append = TRUE)

df_color %>%
  transmute(line = paste(tree_id, color, genus, sep = "\t")) %>%
  pull(line) %>%
  write_lines(outfile_strip, append = TRUE)

# ==============================================================================
# 10. 生成文件 D: 完整度热图
# ==============================================================================
message("📊 生成完整度热图...")
outfile_comp <- file.path(output_dir, "iTOL_heatmap_completeness.txt")

cat("DATASET_HEATMAP\nSEPARATOR TAB\nDATASET_LABEL\tCompleteness\nCOLOR\t#000000\n",
    file = outfile_comp)
cat("FIELD_LABELS\tCompleteness\n", file = outfile_comp, append = TRUE)
cat("COLOR_MIN\t#ffffff\nCOLOR_MAX\t#b6b3d6\n", file = outfile_comp, append = TRUE)
cat("MARGIN\t10\nSTRIP_WIDTH\t30\n", file = outfile_comp, append = TRUE)
cat("DATA\n", file = outfile_comp, append = TRUE)

df_color %>%
  filter(!is.na(checkm2_completeness)) %>%
  transmute(line = paste(tree_id, checkm2_completeness, sep = "\t")) %>%
  pull(line) %>%
  write_lines(outfile_comp, append = TRUE)

# ==============================================================================
# 11. 生成文件 E: 污染度热图
# ==============================================================================
message("📊 生成污染度热图...")
outfile_cont <- file.path(output_dir, "iTOL_heatmap_contamination.txt")

cat("DATASET_HEATMAP\nSEPARATOR TAB\nDATASET_LABEL\tContamination\nCOLOR\t#000000\n",
    file = outfile_cont)
cat("FIELD_LABELS\tContamination\n", file = outfile_cont, append = TRUE)
cat("COLOR_MIN\t#ffffff\nCOLOR_MAX\t#e9687a\n", file = outfile_cont, append = TRUE)
cat("MARGIN\t5\nSTRIP_WIDTH\t30\n", file = outfile_cont, append = TRUE)
cat("DATA\n", file = outfile_cont, append = TRUE)

df_color %>%
  filter(!is.na(checkm2_contamination)) %>%
  transmute(line = paste(tree_id, checkm2_contamination, sep = "\t")) %>%
  pull(line) %>%
  write_lines(outfile_cont, append = TRUE)

# ==============================================================================
# 结束
# ==============================================================================
message("\n🎉 生成完毕！请去工作目录下的: ", output_dir, " 文件夹查看")
message("包含以下文件：")
message("1. iTOL_labels_rename.txt")
message("2. iTOL_branch_colors.txt")
message("3. iTOL_genus_filled.txt")
message("4. iTOL_genus_colorstrip.txt")
message("5. iTOL_heatmap_completeness.txt")
message("6. iTOL_heatmap_contamination.txt")
message("7. rename_check_table.tsv")