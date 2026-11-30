#!/usr/bin/env Rscript
# Filtering cells (scrapper-backed) for omnibenchmark.
#
# Does cell-level filtering of raw single-cell RNA-seq data,
# hopefully adapting to the 'Sample' column of the metadata

suppressPackageStartupMessages({
  library(HDF5Array)
  library(scrapper)
  library(SingleCellExperiment)
  library(DelayedArray)
  library(argparser)
  library(jsonlite)
  library(anndataR)
  library(yaml)
})

# arg parsing
source("src/common/cli.R")
source("src/read_counts.R")
p <- arg_parser("FILT module")
p <- add_base_args(p)                    # --output_dir, --name
p <- add_stage_args(p, "FILT")     # the stage I/O contract
# your own method params — argparser directly (its add_argument requires `help`):
p <- add_argument(p, "--backend", type = "character", default = "memory",
                  help = "counts backend: memory (anndataR, in-RAM) or delayed (H5SparseMatrix, out-of-core)")
p <- add_argument(p, "--min_cells", type = "integer", default = 5,
                   help = "minimum number of cells a feature must be detected in to be kept")
args <- parse_args_outputs(p)                    # argparser, minus --output id=PATH (api 0.8)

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

# read input H5AD
sce <- read_counts(args$rawdata_h5ad, args$backend)

# read input H5AD
props <- read_yaml(args$properties_info)
cat(sprintf("LOG: props: \n%s\n", paste0(capture.output(print(props)),collapse="\n")))
if(!is.null(props$batch_var)) batch <- sce[[props$batch_var]] else batch <- NULL

# do sample-wise filtering scrapper-style
is.mito <- grepl("^[Mm][Tt]-", rownames(sce))
rna.qc.metrics <- computeRnaQcMetrics(assay(sce), 
                                      subsets = list(mt = is.mito))

rna.qc.thresholds <- suggestRnaQcThresholds(rna.qc.metrics, block = batch)
keep <- filterRnaQcMetrics(rna.qc.thresholds, rna.qc.metrics, block = batch)
cat(sprintf("LOG: keeping %d / %d cells\n", sum(keep), length(keep)))
if(!is.null(batch)) {
  tt <- table(keep, batch)
  cat(sprintf("LOG: filtered cells by block (batch): \n%s\n", paste0(capture.output(print(tt)), collapse="\n")))
}

# do feature-wise filtering
keep_features <- rowSums(assay(sce[, keep], "counts") > 0) >= args$min_cells
cat(sprintf("LOG: keeping %d / %d features (min_cells = %d)\n",
            sum(keep_features), length(keep_features), args$min_cells))

# calculate size factors from the filtered raw counts
X_filtered <- assay(sce[keep_features, keep], "counts")
library_size <- colSums(X_filtered)
mean_library_size <- mean(library_size)

if (!is.finite(mean_library_size) || mean_library_size <= 0) {
  stop("mean library size must be finite and greater than zero")
}

size_factor <- library_size / mean_library_size
cat(sprintf("LOG: size factor range: [%g, %g]\n", min(size_factor), max(size_factor)))

# write selected cellids
output_file <- args$outputs[["filtered_cellids"]]
writeLines(colnames(sce)[keep], gzfile(output_file))

# write selected feature ids
features_output_file <- args$outputs[["filtered_featureids"]]
writeLines(rownames(sce)[keep_features], gzfile(features_output_file))

# write size factors
size_factor_output_file <- args$outputs[["size_factor_tsv"]]
write.table(data.frame(cell_id = colnames(sce)[keep],
                       size_factor = as.numeric(size_factor)),
            file = size_factor_output_file, sep = "\t", quote = FALSE,
            row.names = FALSE)

cat("LOG: cellids output file info\n")
print(file.info(output_file)[,c("size", "ctime")])

cat("LOG: featureids output file info\n")
print(file.info(features_output_file)[,c("size", "ctime")])
