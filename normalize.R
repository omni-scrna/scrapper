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
  library(obkit)
})

source("src/read_counts.R")

ob <- cli_schema("src/common/schema/NORM.json") |>
  cli_params(
    # counts backend: memory (anndataR, in-RAM) or delayed (H5SparseMatrix, out-of-core)
    backend = cli_param("character", choices = c("memory", "delayed"))
  ) |>
  cli_outputs("normalized_h5")
args <- cli_parse(ob)

# logging
print_cmdline()
print_args(args)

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

