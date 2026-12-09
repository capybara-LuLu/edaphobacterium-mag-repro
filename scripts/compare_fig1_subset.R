# Prune the 186-tip S2 tree to the 117 tips in Fig. 1 while preserving SH-aLRT/UFBoot supports,
# and verify unrooted topology and branch-length differences against archived Fig. 1.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: Rscript compare_fig1_subset.R TREES_DIR SELECTED_117_TSV OUTPUT_NEWICK")
library(ape)
pattern <- "^(GC[AF]_[0-9]+\\.[0-9]+|SRR[0-9]+_bin\\.[0-9]+)(?:_|$).*"
to_acc <- function(labels, src) {
  if (!all(grepl(pattern, labels, perl = TRUE))) stop("Unexpected tree label in ", src)
  out <- sub(pattern, "\\1", labels, perl = TRUE)
  if (anyDuplicated(out)) stop("Duplicate accession in ", src)
  out
}

s2_file <- file.path(args[1], "s2", "tree.nwk")
fig1_file <- file.path(args[1], "fig1", "tree.nwk")
full_orig <- read.tree(s2_file)
archived_orig <- read.tree(fig1_file)
selected <- readLines(args[2], warn = FALSE)
selected <- selected[nzchar(selected)]

full_acc <- to_acc(full_orig$tip.label, s2_file)
arch_acc <- to_acc(archived_orig$tip.label, fig1_file)
stopifnot(Ntip(full_orig) == 186L, length(selected) == 117L, !anyDuplicated(selected),
          setequal(arch_acc, selected), all(selected %in% full_acc))

# Root on Actimicrobium antarcticum outgroup and prune while KEEPING full SH-aLRT/UFBoot node labels
out_tip <- full_orig$tip.label[full_acc == "GCF_039536745.1"]
stopifnot(length(out_tip) == 1L)
full_rooted <- root(full_orig, outgroup = out_tip, resolve.root = TRUE)
keep_tips <- full_rooted$tip.label[to_acc(full_rooted$tip.label, s2_file) %in% selected]
subset_with_supports <- keep.tip(full_rooted, keep_tips)
write.tree(subset_with_supports, file = args[3])

n_dual_out <- sum(grepl("/", subset_with_supports$node.label, fixed = TRUE))
n_dual_arch <- if (is.null(archived_orig$node.label)) 0L else sum(grepl("/", archived_orig$node.label, fixed = TRUE))

# Compare unrooted topology & patristic distances on accession-labeled copies
sub_cmp <- subset_with_supports
sub_cmp$tip.label <- to_acc(sub_cmp$tip.label, args[3])
sub_cmp$node.label <- NULL
arch_cmp <- archived_orig
arch_cmp$tip.label <- arch_acc
arch_cmp$node.label <- NULL

same_topology <- isTRUE(all.equal(unroot(sub_cmp), unroot(arch_cmp), use.edge.length = FALSE))
subset_distance <- cophenetic.phylo(sub_cmp)[selected, selected]
figure_distance <- cophenetic.phylo(arch_cmp)[selected, selected]
max_difference <- max(abs(subset_distance - figure_distance))

cat(sprintf("Full tree: %d tips; selected: %d tips\n", Ntip(full_orig), Ntip(subset_with_supports)))
cat("Unrooted topology matches archived Fig. 1:", same_topology, "\n")
cat(sprintf("Preserved SH-aLRT/UFBoot internal labels in output: %d (archived 117 tree has %d; iTOL export keeps single [UFBoot])\n",
            n_dual_out, n_dual_arch))
cat(sprintf("Largest difference in pairwise patristic distance: %.7f\n", max_difference))
