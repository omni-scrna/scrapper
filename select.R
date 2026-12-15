#!/usr/bin/env Rscript
# Gene selection module (scrapper-backed) for omnibenchmark.
#
# Selects highly variable genes using scrapper::modelGeneVariances() on a
# TENx-format normalized expression matrix.

suppressPackageStartupMessages({
  library(HDF5Array)
  library(scrapper)
  library(obkit)
})

args <- cli_schema("src/common/schema/FEAT.json") |>
  cli_params(
    # matrix backend: memory (dgCMatrix) or delayed (TENxMatrix, out-of-core)
    backend = cli_param("character", choices = c("memory", "delayed")),
    number_selected = "integer"   # number of features to keep
  ) |>
  cli_outputs("normalized_selected_h5") |>
  cli_parse()

# logging
print_cmdline()
print_args(args)


main <- function() {
  mat <- TENxMatrix(args$normalized_h5, group = "matrix")
  # TENxMatrix is already a DelayedArray; "memory" is the coercion, not the read.
  if (args$backend == "memory") mat <- as(mat, "dgCMatrix")
  print_message(sprintf("matrix (genes x cells): %d x %d\n", nrow(mat), ncol(mat)))

  gene_var <- modelGeneVariances(mat)
  hvgs <- chooseHighlyVariableGenes(
    gene_var$statistics$residuals,
    top = args$number_selected
    )
  sel_feats <- rownames(mat)[hvgs]
  print_message(sprintf("selected %d features\n", length(sel_feats)))

  out <- args$outputs[["normalized_selected_h5"]]
  print_message(sprintf("output_file:", out, "\n"))
  # level=0: no gzip. Left at the default NULL, writeTENxMatrix uses
  # getHDF5DumpCompressionLevel() == 6, paid on every write here and again on
  # every read downstream. These are pipeline intermediates, not artifacts to
  # ship, so disk is the cheap axis to spend.
  writeTENxMatrix(mat[sel_feats, ], out, group = "matrix", level = 0)
  print_message(sprintf("  wrote: %s\n", out))
}

if (sys.nframe() == 0L) {
  main()
}
