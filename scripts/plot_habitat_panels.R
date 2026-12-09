# Use the original plotting scripts in a separate directory with their expected input names.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: Rscript plot_habitat_panels.R ORIGINAL_DISTRIBUTION REBUILT_TABLES OUTPUT_DIR")
src <- normalizePath(file.path(args[1], "shengtaifenbu"), mustWork=TRUE)
tables <- normalizePath(args[2], mustWork=TRUE)
dir.create(args[3], showWarnings=FALSE, recursive=TRUE)
setwd(args[3])
packages <- c("ggplot2", "sf", "rnaturalearth", "rnaturalearthdata", "dplyr", "stringr", "RColorBrewer")
missing <- packages[!vapply(packages, requireNamespace, quietly=TRUE, FUN.VALUE=logical(1))]
if (length(missing)) stop(paste("Install required R packages:", paste(missing, collapse=", ")))
stage <- function(from, to) {
  if (!file.copy(file.path(tables, from), to, overwrite=TRUE)) stop(paste("Cannot stage",from))
}
stage("xly_clean_classified.csv","xly_clean_classified.csv")
stage("trim_for_raincloud.csv","去掉最大值-xly_clean_classified.csv")
stage("habitat_abundance_sum.csv","habitat_abundance_sum.csv")
stage("soil_for_pie.csv","soil_subcategories_details.csv")
if (requireNamespace("gghalves", quietly=TRUE)) {
  message("Using the original half-violin branch.")
} else {
  message("Using the original fallback with a full violin.")
}
set.seed(2026)
for (script in c("3.R","yunyu1.R","bing1.R","bing2.R")) {
  message("Running ", script)
  source(file.path(src, script), local=new.env(parent=globalenv()), encoding="UTF-8")
}
