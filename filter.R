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

# arg parsing, using schema
library(obkit)

ob <- cli_schema("src/common/schema/_base.json") |>
  cli_schema("src/common/schema/FILT.json") |>
  cli_params(backend = "character", min_cells = "integer") |>
  cli_outputs("filtered_cellids", "filtered_featureids",
              "size_factor_tsv")

args <- cli_parse(ob)

# logging
obkit::print_cmdline()
obkit::print_args(args)

# source accessory code
source("src/read_counts.R")

# read input H5AD
sce <- read_counts(args$rawdata_h5ad, args$backend)

# read input H5AD
props <- read_yaml(args$properties_info)
obkit::print_message(sprintf("propertiess: \n%s\n", paste0(capture.output(print(props)),collapse="\n")))
if(!is.null(props$batch_var)) batch <- sce[[props$batch_var]] else batch <- NULL

# do sample-wise filtering scrapper-style
is.mito <- grepl("^[Mm][Tt]-", rownames(sce))
rna.qc.metrics <- computeRnaQcMetrics(assay(sce), 
                                      subsets = list(mt = is.mito))

rna.qc.thresholds <- suggestRnaQcThresholds(rna.qc.metrics, block = batch)
keep <- filterRnaQcMetrics(rna.qc.thresholds, rna.qc.metrics, block = batch)
obkit::print_message( sprintf("keeping %d / %d cells", sum(keep), length(keep)))
if(!is.null(batch)) {
  tt <- table(keep, batch)
  obkit::print_message( sprintf("filtered cells by block (batch): \n%s\n", 
                                paste0(capture.output(print(tt)), collapse="\n")) )
}

# do feature-wise filtering
keep_features <- rowSums(assay(sce[, keep], "counts") > 0) >= args$min_cells
obkit::print_message( sprintf("keeping %d / %d features (min_cells = %d)\n",
                              sum(keep_features), length(keep_features), args$min_cells) )

# calculate size factors from the filtered raw counts
X_filtered <- assay(sce[keep_features, keep], "counts")
library_size <- colSums(X_filtered)
mean_library_size <- mean(library_size)

if (!is.finite(mean_library_size) || mean_library_size <= 0) {
  stop("mean library size must be finite and greater than zero")
}

size_factor <- library_size / mean_library_size
obkit::print_message( sprintf("size factor range: [%g, %g]\n", min(size_factor), max(size_factor)) )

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
 
obkit::print_message("cellids output file info")
print(file.info(output_file)[,c("size", "ctime")])

obkit::print_message("featureids output file info")
print(file.info(features_output_file)[,c("size", "ctime")])
