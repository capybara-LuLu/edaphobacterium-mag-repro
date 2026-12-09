# *Edaphobacterium genomatis* MAG Taxonomy & Reproducibility Workflow
# 黑土新种 *Edaphobacterium* MAG 挖掘与论文复现流程

[![Paper DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.syapm.2026.126735-blue)](https://doi.org/10.1016/j.syapm.2026.126735)
[![SeqCode Genus](https://img.shields.io/badge/SeqCode_Genus-i%3A55805-2e7d32)](https://seqco.de/i:55805)
[![SeqCode Species](https://img.shields.io/badge/SeqCode_Species-i%3A56046-2e7d32)](https://seqco.de/i:56046)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

> **Published in *Systematic and Applied Microbiology*, 49 (2026), 126735**  
> *Proposal of Edaphobacterium genomatis gen. nov., sp. nov. within the family Casimicrobiaceae from metagenome-assembled genomes in accordance with the SeqCode*  
> Luyao Xia, Luotian Lu, Manchun Liu, Jianyu Jiao, Lan Liu, Liqiang Meng, Yalong Liu, Wenjun Li\*, Caiyu Lu\*\*, Bin Ma\*\*

---

## Overview | 项目简介

This repository provides the complete, end-to-end **bioinformatics workflow, reproducibility scripts, archived intermediate inputs, and step-by-step illustrated tutorial** accompanying our SeqCode proposal of the novel soil-associated genus and species ***Edaphobacterium genomatis*** gen. nov., sp. nov. (*Casimicrobiaceae*, formerly GTDB placeholder `g__PALSA-1003`), recovered from five metagenome-assembled genomes (MAGs) in Southern Brazilian Highland Grassland soils.

本仓库完整整理了论文 ***Edaphobacterium genomatis***（隶属 *Casimicrobiaceae* 科，原 GTDB 占位属 `g__PALSA-1003`）新属新种挖掘与 SeqCode 命名的**全套生信分析脚本、归档作图输入、核对程序及图文复现手册**，支持：

- **一键离线复现论文图表与统计核验（第 1–7 节）**：无需计算集群，本地直接完成 181 个参考基因组来源核对、表 1 质量指标（CheckM2 / GUNC / rRNA / tRNA / MIMAG）验证、图 1 / 补图 S1–S2 的双支持度（`SH-aLRT/UFBoot`）树剪枝与全部 6 份 iTOL 注释导出、图 2 / 补图 S3 的 ANI/AAI 组合热图、图 3 / 补表 S2 & S7 的 KEGG 通路拷贝数与模式 MAG 证据（`KO_collapsed`）逐格核查，以及图 4 / 补图 S4 的全球分布地图、雨云图与生境占比环图。
- **集群序列级从头重算入口（第 8 节）**：提供从原始 FASTA / SRA 读段出发的 CheckM2、GUNC、Barrnap（5S/16S/23S）+ tRNAscan-SE、GTDB-Tk v2.6.1 + IQ-TREE 2 v2.4.0（`Q.insect+F+I+R10` / `TIM+F+R3`）、FastANI / EzAAI、Prodigal `-p single` + eggNOG-mapper v2 以及新树直出 iTOL 6 文件的完整脚本。

---

## Interactive Illustrated Manual | 图文保姆教程

- **Interactive HTML Manual（推荐，浏览器打开）**: [`打开手册.html`](打开手册.html) · [在线网页版（GitHub Pages）](https://capybara-lulu.github.io/edaphobacterium-mag-repro/)
- **Printable A4 PDF Manual（19 页打印版）**: [`论文复现图文手册.pdf`](论文复现图文手册.pdf)

---

## Visual Previews | 复现效果预览

| Fig. 2 · Pairwise ANI / AAI Composite Heatmap (17 Representative Genomes) | Fig. 4 · Global Distribution & Habitat Raincloud Plot (*g__PALSA-1003*, n = 22,978) |
| :---: | :---: |
| ![Fig. 2 ANI/AAI Heatmap](assets/tree-heatmap17-replay.png) | ![Fig. 4 Global Map & Raincloud](assets/eco-map-rerun.png) |

---

## Quick Start | 快速一键复现

### 1. Clone the repository | 克隆仓库

```bash
git clone https://github.com/capybara-LuLu/edaphobacterium-mag-repro.git
cd edaphobacterium-mag-repro
```

### 2. Create the plotting & verification environment | 配置 Conda 环境

```bash
conda create -n eda-plot -c conda-forge -c bioconda \
  python=3.11 pandas openpyxl r-base r-ape r-circlize \
  bioconductor-complexheatmap r-dplyr r-ggplot2 r-sf \
  r-stringr r-rcolorbrewer r-rnaturalearth r-rnaturalearthdata r-gghalves
conda activate eda-plot
```

> If `r-gghalves` is unavailable for your platform on conda-forge, omit it during `conda create` and install it inside the activated environment via `Rscript -e 'install.packages("gghalves")'`. Built-in [`scripts/_xlsx_io.py`](scripts/_xlsx_io.py) also provides a pure Python stdlib XML fallback if `openpyxl` is absent.

### 3. Run the complete offline figure & table replay | 一键跑通全套离线复现

```bash
RUN="$PWD/results/replay_$(date +%Y%m%d_%H%M%S)"
bash scripts/replay_paper_figures.sh "$RUN"
```

This command verifies reference provenance, Table 1 / CheckM2 / GUNC metrics, generates 4 trees (including `fig1_dual_support/tree.nwk` preserving all 115 `SH-aLRT/UFBoot` support values) + 6 iTOL annotation files per tree, renders the 17- and 186-genome ANI/AAI heatmaps, audits S2 (`-p meta`) vs. S7 (`-p single`) and `KO_collapsed`, and reproduces the global map, raincloud plot, habitat pie charts, and `habitat_summary.tsv`.

---

## Repository Structure | 目录结构

```text
edaphobacterium-mag-repro/
├── README.md                  # Bilingual overview & quickstart (this file)
├── LICENSE                    # MIT License (for code and scripts)
├── index.html                 # GitHub Pages entry redirecting to 打开手册.html
├── 打开手册.html               # Interactive 8-chapter step-by-step HTML tutorial
├── 论文复现图文手册.pdf         # Printable A4 PDF edition of the tutorial (19 pages)
├── scripts/                   # Cleaned, verified Bash / Python / R workflows
│   ├── replay_paper_figures.sh    # One-click offline replay for Tables & Figs. 1–4, S1–S4
│   ├── archive_check.py           # CheckM2 (S1) & GUNC (S8) QC verification
│   ├── summarize_table1.py        # Table 1 verification (archive) & rebuilding (recomputed)
│   ├── clean_plot_inputs.py       # Versioned accession & display-name alignment
│   ├── tree_replay.R              # 4 trees (incl. dual-support Fig. 1) + all 6 iTOL files
│   ├── compare_fig1_subset.R      # 186 -> 117 topology check preserving dual supports
│   ├── itol_from_new_tree.R       # Generate all 6 iTOL files for any newly built tree
│   ├── heatmap_replay.R           # Pairwise ANI/AAI composite heatmap (17 / 117 / 186)
│   ├── compare_pathway_tables.py  # Cell-by-cell audit of S2 vs. S7 & 5-MAG coverage
│   ├── build_ko_collapsed.py      # Build / verify type-genome KO_collapsed table (S2 Sheet 2)
│   ├── rebuild_habitats.py        # Sandpiper merge, habitat classification & S6/stats audit
│   ├── plot_habitat_panels.R      # Global map, raincloud plot, and habitat pie charts
│   ├── rna.sh                     # Barrnap (5S/16S/23S) + tRNAscan-SE + longest 16S extraction
│   ├── extract_16s_barrnap.sh     # Generic Barrnap + SeqKit (>=400 bp) 16S extractor
│   ├── prepare_16s.py             # Coordinate-locked 46-sequence 16S preparation
│   ├── phylogeny.sh               # GTDB-Tk + IQ-TREE 2 (bac120 & 16S) HPC runner
│   ├── relatedness.sh             # FastANI & EzAAI HPC runner
│   ├── annotation.sh              # Prodigal (-p single) + eggNOG-mapper batch runner
│   ├── type_genome.sh             # Type MAG (SRR32466021_bin.8) independent annotation
│   └── reassemble_one.sh          # Optional SRA-to-bin reassembly reference pipeline
├── metadata/                  # Curated MAG/reference lists, Table 1 summary, 16S ID maps
├── assets/                    # Verified previews and walkthrough screenshots
├── 示例数据/                   # Offline outgroup genome FASTA (GCF_039536745.1)
└── 原始代码/                   # Archived submission tables, intermediate inputs & original scripts
```

---

## Key Software & Models | 主要软件与模型口径

| Analysis Step | Software & Version | Key Parameters / Database |
| :--- | :--- | :--- |
| Quality, RNA & Chimerism | CheckM2; Barrnap v0.9; tRNAscan-SE v2.0; GUNC | Barrnap `-k bac` (5S/16S/23S); GUNC ProGenomes 2.1 |
| Phylogenomic Tree (Fig. 1 / S2) | GTDB-Tk v2.6.1; IQ-TREE 2 v2.4.0 | GTDB R226 (`align --skip_trimming`); **`Q.insect+F+I+R10`**; 1000 SH-aLRT + 1000 UFBoot + BNNI |
| 16S rRNA Tree (Fig. S1) | Barrnap v0.9; MAFFT v7.525 + RNAfold 2.3.3; IQ-TREE 2 v2.4.0 | MAFFT Q-INS-i; **`TIM+F+R3`** (46 sequences × 1,247 sites) |
| Genomic Relatedness (Fig. 2 / S3) | FastANI 1.33; EzAAI 1.2.1 (Prodigal v2.6.3) | 186 × 186 all-vs-all; Prodigal `-p single` |
| Metabolic Annotation (Fig. 3 / S2 / S7) | Prodigal v2.6.3; eggNOG-mapper v2 (DIAMOND) | Prodigal `-p single`; eggNOG v5.0; `ko00001.json` (2025-09-25) |
| Global Distribution & Assembly (Fig. 4 / S4) | Sandpiper v1.1.9 (`per_acc_summary` v1.1.0); R; iTOL v6 | iTOL branch support cutoff 80%/85%; final layout in Adobe Illustrator v30.0 |

---

## Citation & Links | 引用方式与登记号

If you use the scripts or workflow from this repository, please cite our published article:

```bibtex
@article{Xia2026Edaphobacterium,
  title   = {Proposal of Edaphobacterium genomatis gen. nov., sp. nov. within the family Casimicrobiaceae from metagenome-assembled genomes in accordance with the SeqCode},
  author  = {Xia, Luyao and Lu, Luotian and Liu, Manchun and Jiao, Jianyu and Liu, Lan and Meng, Liqiang and Liu, Yalong and Li, Wenjun and Lu, Caiyu and Ma, Bin},
  journal = {Systematic and Applied Microbiology},
  volume  = {49},
  pages   = {126735},
  year    = {2026},
  doi     = {10.1016/j.syapm.2026.126735}
}
```

- **Article**: https://doi.org/10.1016/j.syapm.2026.126735
- **SeqCode Registry**: Genus *Edaphobacterium* ([seqco.de/i:55805](https://seqco.de/i:55805)) · Species *Edaphobacterium genomatis* ([seqco.de/i:56046](https://seqco.de/i:56046))
- **NCBI BioProject (MAGs)**: [PRJNA1457780](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1457780) (Type MAG `SRR32466021_bin.8` / `SAMN57475136` / `GWHHOSX00000000.1`)

---

## Notes on Excluded Files | 关于排除文件的说明

To respect publisher copyright, artwork originality, and server security, the following items are intentionally excluded from this public repository:
- The Elsevier published article PDF (access via the official DOI above).
- Original editable Adobe Illustrator (`.ai`) vector artwork files (only flattened non-editable previews are included for tutorial reference).
- Private cluster working notes and peer-review correspondence.
- Two large plain-text archived tables (`new_genus_func_45.emapper.annotations.gz` and `sandpiper1.1.0.per_acc_summary.csv.gz`) are gzip-compressed so every file stays under 20 MB without requiring Git LFS; all scripts handle them transparently.
