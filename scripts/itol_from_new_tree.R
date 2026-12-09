# Generate all 6 iTOL annotation files for ANY newly built Newick tree from Section 8
# (bac120 or 16S), including trees with S01_1..S46_46 tip IDs mapped via source_map.tsv
# or sequence_id_map.tsv.
#
# Usage:
#   Rscript itol_from_new_tree.R TREE_FILE METADATA_CSV NEW_OUTPUT_DIR [--map ID_MAP_TSV]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L || length(args) > 5L) {
  stop("Usage: Rscript itol_from_new_tree.R TREE_FILE METADATA_CSV NEW_OUTPUT_DIR [--map ID_MAP_TSV]")
}
tree_file <- normalizePath(args[1], mustWork = TRUE)
meta_file <- normalizePath(args[2], mustWork = TRUE)
out <- args[3]
map_file <- NULL
if (length(args) == 5L) {
  if (args[4] != "--map") stop("Only optional flag supported is --map ID_MAP_TSV")
  map_file <- normalizePath(args[5], mustWork = TRUE)
} else if (length(args) == 4L) {
  stop("Expected --map ID_MAP_TSV")
}

library(ape)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
if (!dir.create(out, showWarnings = FALSE)) stop("Choose a new output directory: ", out)

tree <- read.tree(tree_file)
tips <- tree$tip.label
if (is.null(tips) || !length(tips) || anyDuplicated(tips)) stop("Invalid or duplicate tip labels in ", tree_file)

meta <- read.csv(meta_file, stringsAsFactors = FALSE)
meta$accession <- trimws(as.character(meta$accession))
meta$s <- trimws(as.character(meta$s))
meta$genus <- trimws(as.character(meta$genus))
meta$checkm2_completeness <- if ("checkm2_completeness" %in% names(meta)) suppressWarnings(as.numeric(meta$checkm2_completeness)) else NA_real_
meta$checkm2_contamination <- if ("checkm2_contamination" %in% names(meta)) suppressWarnings(as.numeric(meta$checkm2_contamination)) else NA_real_

extract_acc <- function(x) {
  m <- regexpr("GC[AF]_[0-9]+\\.[0-9]+|SRR[0-9]+_bin\\.[0-9]+", x, perl = TRUE)
  res <- rep(NA_character_, length(x))
  ok <- m > 0L
  res[ok] <- regmatches(x, m)
  res
}

meta$acc_clean <- extract_acc(meta$accession)
meta$acc_clean[is.na(meta$acc_clean)] <- meta$accession[is.na(meta$acc_clean)]
meta <- meta[!duplicated(meta$acc_clean), , drop = FALSE]

# Resolve tip -> accession
resolved_genome <- tips
if (!is.null(map_file)) {
  mp <- read.delim(map_file, stringsAsFactors = FALSE)
  if (!all(c("sequence_id", "genome") %in% names(mp))) {
    stop("ID map must contain columns 'sequence_id' and 'genome': ", map_file)
  }
  mp <- mp[!is.na(mp$sequence_id) & mp$sequence_id != "NA", , drop = FALSE]
  # phylogeny.sh 16s appends _{nr}, e.g. S01_1 -> strip trailing _<digits> to match sequence_id
  base_tip <- sub("_[0-9]+$", "", tips)
  idx <- match(base_tip, mp$sequence_id)
  if (anyNA(idx)) {
    # Fallback: direct match on sequence_id without stripping
    idx2 <- match(tips, mp$sequence_id)
    idx[is.na(idx)] <- idx2[is.na(idx)]
  }
  if (anyNA(idx)) stop("Some tree tips did not match sequence_id in ", map_file, ": ", paste(tips[is.na(idx)], collapse = ", "))
  resolved_genome <- mp$genome[idx]
}

accession <- extract_acc(resolved_genome)
accession[is.na(accession)] <- resolved_genome[is.na(accession)]
pos <- match(accession, meta$acc_clean)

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

label <- ifelse(!is.na(pos) & nzchar(meta$s[pos]), meta$s[pos], accession)
genus <- ifelse(!is.na(pos) & nzchar(meta$genus[pos]), meta$genus[pos], "Unclassified")
comp <- ifelse(!is.na(pos), meta$checkm2_completeness[pos], NA_real_)
cont <- ifelse(!is.na(pos), meta$checkm2_contamination[pos], NA_real_)
colour <- ifelse(genus %in% names(genus_colors), unname(genus_colors[genus]), "#808080")
focal <- grepl("^SRR", accession)
outgroup <- accession == "GCF_039536745.1"

if (!file.copy(tree_file, file.path(out, "tree.nwk"))) stop("Failed to copy tree")

mapping <- data.frame(
  tree_tip = tips, resolved_genome = resolved_genome, accession = accession,
  display = label, genus = genus, checkm2_completeness = comp,
  checkm2_contamination = cont, study_MAG = focal, outgroup = outgroup,
  stringsAsFactors = FALSE
)
write.table(mapping, file.path(out, "tip_map.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# 1. LABELS
writeLines(c("LABELS", "SEPARATOR TAB", "DATA", paste(tips, label, sep = "\t")),
           file.path(out, "labels.txt"))
# 2. TREE_COLORS (branch)
writeLines(c(
  "TREE_COLORS", "SEPARATOR TAB",
  "LEGEND_TITLE\tGenus",
  paste0("LEGEND_SHAPES\t", paste(rep("1", length(genus_colors)), collapse = "\t")),
  paste0("LEGEND_COLORS\t", paste(unname(genus_colors), collapse = "\t")),
  paste0("LEGEND_LABELS\t", paste(names(genus_colors), collapse = "\t")),
  "DATA",
  paste(tips, "branch", colour, "normal", sep = "\t")
), file.path(out, "branch_colors.txt"))
# 3. DATASET_COLORSTRIP
writeLines(c(
  "DATASET_COLORSTRIP", "SEPARATOR TAB", "DATASET_LABEL\tGenus_ColorStrip", "COLOR\t#000000",
  "LEGEND_TITLE\tGenus",
  paste0("LEGEND_SHAPES\t", paste(rep("1", length(genus_colors)), collapse = "\t")),
  paste0("LEGEND_COLORS\t", paste(unname(genus_colors), collapse = "\t")),
  paste0("LEGEND_LABELS\t", paste(names(genus_colors), collapse = "\t")),
  "STRIP_WIDTH\t40", "MARGIN\t20", "BORDER_WIDTH\t0.5", "BORDER_COLOR\t#ffffff",
  "DATA",
  paste(tips, colour, genus, sep = "\t")
), file.path(out, "genus_strip.txt"))
# 4. TREE_COLORS (range)
writeLines(c(
  "TREE_COLORS", "SEPARATOR TAB", "DATASET_LABEL\tGenus_Background", "COLOR\t#000000", "DATA",
  paste(tips, "range", colour, genus, sep = "\t")
), file.path(out, "genus_ranges.txt"))
# 5. DATASET_HEATMAP (completeness)
ok_comp <- !is.na(comp)
writeLines(c(
  "DATASET_HEATMAP", "SEPARATOR TAB", "DATASET_LABEL\tCompleteness", "COLOR\t#000000",
  "FIELD_LABELS\tCompleteness", "COLOR_MIN\t#ffffff", "COLOR_MAX\t#b6b3d6",
  "MARGIN\t10", "STRIP_WIDTH\t30", "DATA",
  if (any(ok_comp)) paste(tips[ok_comp], comp[ok_comp], sep = "\t") else character(0)
), file.path(out, "heatmap_completeness.txt"))
# 6. DATASET_HEATMAP (contamination)
ok_cont <- !is.na(cont)
writeLines(c(
  "DATASET_HEATMAP", "SEPARATOR TAB", "DATASET_LABEL\tContamination", "COLOR\t#000000",
  "FIELD_LABELS\tContamination", "COLOR_MIN\t#ffffff", "COLOR_MAX\t#e9687a",
  "MARGIN\t5", "STRIP_WIDTH\t30", "DATA",
  if (any(ok_cont)) paste(tips[ok_cont], cont[ok_cont], sep = "\t") else character(0)
), file.path(out, "heatmap_contamination.txt"))

writeLines(tips[focal], file.path(out, "study_tips.txt"))
writeLines(tips[outgroup], file.path(out, "outgroup.txt"))
cat(sprintf("Generated 6 iTOL annotation files for %d tips (%d matched metadata, %d study MAGs) in %s\n",
            length(tips), sum(!is.na(pos)), sum(focal), out))
