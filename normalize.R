#!/usr/bin/env Rscript
# Normalization (scrapper-backed) for omnibenchmark.
#
# Normalizes scRNA-seq data using scrapper::normalizeRnaCounts.se() on a
# cell-subsetted H5AD object

suppressPackageStartupMessages({
  library(HDF5Array)
  library(scrapper)
  library(SingleCellExperiment)
  library(anndataR)
})

# arg parsing
source("src/common/cli.R")
source("src/read_counts.R")
p <- arg_parser("NORM module")
p <- add_base_args(p)                      # --output_dir, --name
p <- add_stage_args(p, "NORM")  # the stage I/O contract
# your own method params — argparser directly (its add_argument requires `help`):
#p <- add_argument(p, "--param", type = "integer", help = "number of PCs")
p <- add_argument(p, "--backend", type = "character", default = "memory",
                  help = "counts backend: memory (anndataR, in-RAM) or delayed (H5SparseMatrix, out-of-core)")
args <- parse_args_outputs(p)                      # argparser, minus --output id=PATH (api 0.8)

# logging
cat(sprintf("Full command: %s\n", paste(commandArgs(trailingOnly = FALSE), collapse = " ")))

cat(sprintf("LOG: command line args\n----------------------------------\n"))
for (i in 1:length(args)) {
  if(names(args)[i]=="outputs") next
  cat(sprintf("  %s: %s\n", names(args)[i], args[[i]]))
}
for (i in 1:length(args$outputs)) {
  cat(sprintf("[args$outputs] %s: %s\n", names(args$outputs)[i], args$outputs[[i]]))
}
cat(sprintf("----------------------------------\n"))

# TODO: throw error when args are not right

# read cellids to subset on
cellids <- readLines(gzfile(args$filtered_cellids))
cat("length(cellids):", length(cellids), "\n")

# read featureids to subset on
featureids <- readLines(gzfile(args$filtered_featureids))
cat("length(featureids):", length(featureids), "\n")

# read H5AD into SCE
sce <- read_counts(args$rawdata_h5ad, args$backend)
sce <- sce[featureids,cellids]
#sce <- normalizeRnaCounts.se(sce)
#d <- Matrix(logcounts(sce), sparse = TRUE)

# only really valid for 4.5.x
cnts <- counts(sce)
d <- normalizeCounts(cnts, centerSizeFactors(colSums(cnts)))

output_file <- args$outputs[["normalized_h5"]]

# level=0: no gzip. Left at the default NULL, writeTENxMatrix uses
# getHDF5DumpCompressionLevel() == 6, paid on every write here and again on
# every read downstream. These are pipeline intermediates, not artifacts to
# ship, so disk is the cheap axis to spend.
writeTENxMatrix(d, output_file, group="matrix", level=0)
cat(sprintf("wrote: %s\n", output_file))
file.info(output_file)[,c("size", "ctime")]

