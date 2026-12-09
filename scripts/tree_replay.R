# Inspect the archived trees and prepare full 6-layer iTOL annotation files and preview PDFs.
# Also derives fig1_dual_support (117 tips pruned from S2 while preserving SH-aLRT/UFBoot).
# Usage: Rscript tree_replay.R RAW new_output_dir [cleaned_input_dir]
args <- commandArgs(trailingOnly=TRUE)
if(!length(args) %in% c(2L,3L)) stop("Use: Rscript tree_replay.R RAW new_output_dir [cleaned_input_dir]")
library(ape)
raw <- normalizePath(args[1]); out <- args[2]
dir.create(dirname(out),recursive=TRUE,showWarnings=FALSE)
if(!dir.create(out,showWarnings=FALSE)) stop("Choose a new output directory.")
revdir <- file.path(raw,"tree/marker/gaiyanse/2026.4.22返修/返修-改颜色")
mini <- file.path(raw,"tree/16s/mini-heatmap")
metadata_src <- if (length(args)==3L) normalizePath(args[3],mustWork=TRUE) else mini
meta <- read.csv(file.path(metadata_src,"s_change_cleaned_metadata.csv"),stringsAsFactors=FALSE)
meta$genus <- trimws(meta$genus)
meta$checkm2_completeness <- suppressWarnings(as.numeric(meta$checkm2_completeness))
meta$checkm2_contamination <- suppressWarnings(as.numeric(meta$checkm2_contamination))
short <- read.csv(file.path(revdir,"16S_tree_label_to_full_id_mapping.csv"),stringsAsFactors=FALSE)
script_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
meta_dir <- file.path(script_dir, "..", "metadata")
verified <- read.delim(file.path(meta_dir, "16S_比对核实映射.tsv"), stringsAsFactors=FALSE)
selected_117 <- readLines(file.path(meta_dir, "selected_117.txt"), warn=FALSE)
selected_117 <- selected_117[nzchar(selected_117)]
if (nrow(verified)!=46L || anyDuplicated(verified$tree_tip) || anyDuplicated(verified$accession)) {
  stop("Expected 46 verified sequence matches")
}
if (length(selected_117)!=117L || anyDuplicated(selected_117)) {
  stop("Expected 117 unique accessions in metadata/selected_117.txt")
}
if (anyDuplicated(meta$accession) || anyDuplicated(short$tree_label)) stop("Duplicate source key")
strip <- readLines(file.path(revdir,"itol_files_with_heatmaps/iTOL_genus_colorstrip.txt"),warn=FALSE)
h <- match("DATA",strip)
style <- read.table(text=paste(tail(strip,-h),collapse="\n"),sep="\t",quote="",comment.char="")
palette <- setNames(as.character(style$V2[!duplicated(style$V3)]),as.character(style$V3[!duplicated(style$V3)]))
legend_genera <- names(palette)
legend_colors <- unname(palette)

get_accession <- function(label) {
  sub("^(GC[AF]_[0-9]+[.][0-9]+|SRR[0-9]+_bin[.][0-9]+).*","\\1",label)
}

classify_supports <- function(tree, raw_file) {
  nl <- tree$node.label
  if (!is.null(nl) && any(grepl("/", nl, fixed=TRUE))) {
    n_dual <- sum(grepl("/", nl, fixed=TRUE))
    return(sprintf("SH-aLRT/UFBoot (%d nodes)", n_dual))
  }
  txt <- paste(readLines(raw_file, warn=FALSE), collapse="")
  m <- gregexpr("\\[[^\\]]+\\]", txt, perl=TRUE)[[1]]
  n_br <- if (length(m)==1L && m[1]==-1L) 0L else length(m)
  if (n_br > 0L) return(sprintf("iTOL single-value [UFBoot] (%d nodes)", n_br))
  "none"
}

write_itol_bundle <- function(path, tree, k, raw_file) {
  tips <- tree$tip.label
  focal <- grepl("^SRR", tips)
  if (k=="s1") {
    full <- short$full_id[match(tips,short$tree_label)]
    if (anyNA(full)) stop("No 16S label mapping")
    j <- match(tips, verified$tree_tip)
    if (anyNA(j)) stop("16S tree tips differ from the sequence-verified map")
    accession <- verified$accession[j]
    confirmed_full <- verified$full_id[j]
    outgroup <- accession == "GCF_039536745.1"
    if (sum(outgroup)!=1 || sum(focal)!=2) stop("16S study or outgroup membership changed")
  } else {
    full <- tips
    confirmed_full <- full
    accession <- get_accession(tips)
    outgroup <- accession=="GCF_039536745.1"
  }
  pos <- match(accession,meta$accession)
  if (anyNA(pos)) stop("Unmatched metadata: ",k)
  label <- as.character(meta$s[pos])
  genus <- meta$genus[pos]
  comp <- meta$checkm2_completeness[pos]
  cont <- meta$checkm2_contamination[pos]
  status <- if (k=="s1") ifelse(full==confirmed_full,"sequence match","archive label corrected by sequence") else rep("accession",length(tips))
  colour <- unname(palette[genus])
  if (anyNA(colour) || sum(outgroup)!=1 || anyDuplicated(label)) stop("Check genus, outgroup or labels")

  mapping <- data.frame(tree_tip=tips, archived_full_id=full, accession=accession,
                        verified_full_id=confirmed_full, display=label, genus=genus,
                        checkm2_completeness=comp, checkm2_contamination=cont,
                        study_MAG=focal, outgroup=outgroup, status=status)
  write.table(mapping, file.path(path,"tip_map.tsv"), sep="\t", quote=FALSE, row.names=FALSE, na="NA")

  # 1. LABELS
  writeLines(c("LABELS","SEPARATOR TAB","DATA",paste(tips,label,sep="\t")), file.path(path,"labels.txt"))
  # 2. TREE_COLORS (branch colors - used in Fig. S1 and revision iTOL workflow)
  writeLines(c(
    "TREE_COLORS", "SEPARATOR TAB",
    "LEGEND_TITLE\tGenus",
    paste0("LEGEND_SHAPES\t", paste(rep("1", length(legend_genera)), collapse="\t")),
    paste0("LEGEND_COLORS\t", paste(legend_colors, collapse="\t")),
    paste0("LEGEND_LABELS\t", paste(legend_genera, collapse="\t")),
    "DATA",
    paste(tips, "branch", colour, "normal", sep="\t")
  ), file.path(path,"branch_colors.txt"))
  # 3. DATASET_COLORSTRIP (outer genus ring)
  writeLines(c(strip[seq_len(h)], paste(tips,colour,genus,sep="\t")), file.path(path,"genus_strip.txt"))
  # 4. TREE_COLORS (range background fill)
  writeLines(c("TREE_COLORS","SEPARATOR TAB","DATASET_LABEL\tGenus_Background","COLOR\t#000000","DATA",
               paste(tips,"range",colour,genus,sep="\t")), file.path(path,"genus_ranges.txt"))
  # 5. DATASET_HEATMAP (CheckM2 completeness)
  ok_comp <- !is.na(comp)
  writeLines(c(
    "DATASET_HEATMAP", "SEPARATOR TAB", "DATASET_LABEL\tCompleteness", "COLOR\t#000000",
    "FIELD_LABELS\tCompleteness", "COLOR_MIN\t#ffffff", "COLOR_MAX\t#b6b3d6",
    "MARGIN\t10", "STRIP_WIDTH\t30", "DATA",
    paste(tips[ok_comp], comp[ok_comp], sep="\t")
  ), file.path(path,"heatmap_completeness.txt"))
  # 6. DATASET_HEATMAP (CheckM2 contamination)
  ok_cont <- !is.na(cont)
  writeLines(c(
    "DATASET_HEATMAP", "SEPARATOR TAB", "DATASET_LABEL\tContamination", "COLOR\t#000000",
    "FIELD_LABELS\tContamination", "COLOR_MIN\t#ffffff", "COLOR_MAX\t#e9687a",
    "MARGIN\t5", "STRIP_WIDTH\t30", "DATA",
    paste(tips[ok_cont], cont[ok_cont], sep="\t")
  ), file.path(path,"heatmap_contamination.txt"))

  writeLines(tips[focal], file.path(path,"study_tips.txt"))
  writeLines(tips[outgroup], file.path(path,"outgroup.txt"))

  display <- if (is.rooted(tree)) tree else root(tree, outgroup=tips[outgroup], resolve.root=TRUE)
  pdf(file.path(path,"topology_preview.pdf"), width=if(k=="s1") 10 else 12, height=if(k=="s1") 10 else 12)
  plot(display, type=if(k=="s1") "phylogram" else "fan", cex=if(k=="s1") 0.5 else 0.31,
       tip.color=ifelse(focal,"#b90026","#333333"), no.margin=FALSE)
  tiplabels(pch=20, cex=0.35, tip=which(focal), col="#b90026", frame="none")
  title(sprintf("%s | %d tips | %s", k, length(tips), classify_supports(tree, raw_file)))
  dev.off()

  data.frame(tree=k, tips=length(tips), study_tips=sum(focal), outgroup=tips[outgroup],
             support_format=classify_supports(tree, raw_file), itol_files=6L, stringsAsFactors=FALSE)
}

inputs <- c(fig1=file.path(mini,"117片叶子大树.txt"),
            s2=file.path(revdir,"gtdbtk.bac120.user_msa.fasta.gz.treefile"),
            s1=file.path(revdir,"16S_phylo_tree_qinsi.treefile"))
expected <- c(fig1=117L, s2=186L, s1=46L)
stats <- list()
for (k in names(inputs)) {
  tree <- read.tree(inputs[[k]])
  if (length(tree$tip.label)!=expected[k] || anyDuplicated(tree$tip.label)) stop("Unexpected leaf set: ",k)
  path <- file.path(out, k)
  dir.create(path)
  if (!file.copy(inputs[[k]], file.path(path,"tree.nwk"))) stop("Could not copy the tree")
  stats[[k]] <- write_itol_bundle(path, tree, k, file.path(path,"tree.nwk"))
}

# Derive fig1_dual_support directly from S2 (186 tips) by rooting on outgroup and pruning to selected_117
# while preserving SH-aLRT/UFBoot node labels for iTOL rendering of Fig. 1.
s2_tree <- read.tree(inputs[["s2"]])
s2_acc <- get_accession(s2_tree$tip.label)
outgroup_tip <- s2_tree$tip.label[s2_acc == "GCF_039536745.1"]
stopifnot(length(outgroup_tip) == 1L)
s2_rooted <- root(s2_tree, outgroup=outgroup_tip, resolve.root=TRUE)
keep_tips <- s2_rooted$tip.label[get_accession(s2_rooted$tip.label) %in% selected_117]
stopifnot(length(keep_tips) == 117L)
fig1_dual <- keep.tip(s2_rooted, keep_tips)
dual_dir <- file.path(out, "fig1_dual_support")
dir.create(dual_dir)
dual_file <- file.path(dual_dir, "tree.nwk")
write.tree(fig1_dual, file=dual_file)
stats[["fig1_dual_support"]] <- write_itol_bundle(dual_dir, fig1_dual, "fig1_dual_support", dual_file)

write.table(do.call(rbind, stats), file.path(out,"summary.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
