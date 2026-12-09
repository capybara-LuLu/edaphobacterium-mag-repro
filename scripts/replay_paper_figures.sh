#!/usr/bin/env bash
# Run the complete figure & table exercises against the study's archived inputs.
set -euo pipefail
pkg=$(cd "$(dirname "$0")/.." && pwd -P)
raw="$pkg/原始代码"
out=${1:-"$pkg/results/整套练习"}
if [[ $# -gt 1 ]]; then echo '用法：bash replay_paper_figures.sh [新结果目录]' >&2; exit 2; fi
for command in python3 Rscript; do command -v "$command" >/dev/null || { echo "找不到 $command，请先激活 eda-plot。" >&2; exit 1; }; done
python3 -c 'import pandas'
Rscript --vanilla -e 'p <- c("ape","circlize","ComplexHeatmap","ggplot2","sf","rnaturalearth","rnaturalearthdata","dplyr","stringr","RColorBrewer"); m <- p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)]; if(length(m)) stop(paste("缺少 R 包",paste(m,collapse=", ")))'
mkdir -p "$(dirname "$out")"
mkdir "$out" || { echo '请给本轮练习换一个新的结果目录。' >&2; exit 1; }
out=$(cd "$out" && pwd -P)
scripts="$pkg/scripts"
step='参考基因组来源、表 1 与五个 MAG 的质量'
trap 'echo "中断于：$step。已有结果在 $out，修正后可按手册重跑这一步。" >&2' ERR
printf '\n%s\n' "$step"
python3 "$scripts/check_reference_sources.py" "$raw/参考来源" "$out/reference_sources.tsv"
python3 "$scripts/archive_check.py" "$raw"
python3 "$scripts/summarize_table1.py" archive "$raw" "$out/table1_verified.tsv"
step='图 1 · 整理树叶名、导出带双支持度的树与全部 6 份 iTOL 注释'
printf '\n%s\n' "$step"
clean="$out/plot_inputs"
python3 "$scripts/clean_plot_inputs.py" "$raw" "$clean"
Rscript --vanilla "$scripts/tree_replay.R" "$raw" "$out/trees" "$clean"
Rscript --vanilla "$scripts/compare_fig1_subset.R" "$out/trees" "$pkg/metadata/selected_117.txt" "$out/trees/S2_subset117.nwk"
step='图 2 · ANI / AAI 主图与补图（已移除多余图例并添加顶部属色条）'
printf '\n%s\n' "$step"
for n in 17 186; do Rscript --vanilla "$scripts/heatmap_replay.R" "$raw" "$out/heatmap$n" "$n" "$clean"; done
step='图 3 · 由两批注释恢复 KO 矩阵，并核对 S2、S7 与模式菌 KO_collapsed'
printf '\n%s\n' "$step"
k="$raw/kegg"
jan="$out/kegg_january"
apr="$out/kegg_revision"
merge="$out/kegg_candidate_merge"
mkdir -p "$jan" "$apr" "$merge"
if [[ -f "$k/new_genus_func_45.emapper.annotations" ]]; then
  awk -F '\t' '!/^#/ {print $1 "\t" $12}' "$k/new_genus_func_45.emapper.annotations" > "$jan/gene_to_KO_45.txt"
else
  gzip -dc "$k/new_genus_func_45.emapper.annotations.gz" | awk -F '\t' '!/^#/ {print $1 "\t" $12}' > "$jan/gene_to_KO_45.txt"
fi
(cd "$jan" && python3 "$k/py/KO.py")
cp "$k/2026.4.22 返修/gene_to_KO_45.txt" "$apr/"
(cd "$apr" && python3 "$k/2026.4.22 返修/ko_V2.py")
python3 "$scripts/compare_pathway_tables.py" "$apr/KEGG_KO_Matrix_Sorted.csv" "$raw/5.27提交的/Supplementary materials" "$apr" --early-matrix "$jan/KEGG_KO_Matrix_Sorted.csv"
python3 "$scripts/build_ko_collapsed.py" verify "$raw/5.27提交的/Supplementary materials" "$apr/S2_KO_collapsed_verified.tsv"
cp "$jan/KEGG_KO_Matrix_Sorted.csv" "$k/merge/to be merge.csv" "$merge/"
(cd "$merge" && python3 "$k/merge/merge_ko.py")
step='图 4 · 按样本合表、划分生境、核对生态统计并绘制地图、雨云图和环图'
printf '\n%s\n' "$step"
python3 "$scripts/rebuild_habitats.py" "$raw" "$out/habitats"
Rscript --vanilla "$scripts/plot_habitat_panels.R" "$raw/distribution" "$out/habitats" "$out/habitat_figures"
printf '\n整套练习完成，结果目录：%s\n' "$out"
