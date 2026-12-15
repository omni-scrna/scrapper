#!/usr/bin/env Rscript
# PCA module (scrapper-backed) for omnibenchmark.
#
# scrapper wraps libscran, which ships one PCA: a C++ irlba over a sparse matrix.


suppressPackageStartupMessages({
  library(Matrix)
  library(HDF5Array)
  library(scrapper)
  library(data.table)
  library(obkit)
})

args <- cli_schema("src/common/schema/PCA.json") |>
  cli_params(
    solver       = cli_param("character", choices = c("irlba")),  # libscran ships one PCA
    n_components = "integer",
    random_seed  = "integer",
    # materialise the matrix dense before PCA: switches the tatami representation
    # handed to irlba
    dense        = "logical"
  ) |>
  cli_outputs("embedding_tsv", "loadings_tsv") |>
  cli_parse()

# Thread count: not a method param. ob exports the stage's cores as
# OMP_NUM_THREADS, which we inherit. scrapper's PCA is a C++ irlba over Eigen
# (assorthead), built without EIGEN_USE_BLAS, so it never enters R's BLAS.
num_threads <- as.integer(Sys.getenv("OMP_NUM_THREADS", "1"))

# logging
print_cmdline()
print_args(args)


run_pca <- function(X, args) {
  # X: gene-by-cell sparse matrix (rows = genes).
  # runPca ignores R's RNG (its Rcpp export is rng=false); the seed it takes is for
  # irlba's initial random vector, so it goes in as an argument, not via set.seed().
  print_message(sprintf("runPca seed = %d, num.threads = %d\n", args$random_seed, num_threads))
  pca <- runPca(X, number = args$n_components, seed = args$random_seed,
                num.threads = num_threads)
  # scrapper::runPca returns components (n_components x n_cells), rotation (n_genes x n_components)
  embedding <- t(pca$components)
  loadings  <- pca$rotation
  variance  <- as.numeric(pca$variance.explained)
  total_var <- if (!is.null(pca$total.variance)) as.numeric(pca$total.variance) else sum(variance)

  variance_ratio <- variance / total_var
  # decorate embeddings/loadings w/ row/colnames
  rownames(embedding) <- colnames(X) 
  colnames(embedding) <- paste0("PC", seq_len(ncol(embedding)))
  rownames(loadings)  <- rownames(X)
  colnames(loadings)  <- paste0("PC", seq_len(ncol(loadings)))

  # loadings, etc are here in case needed as output later
  list(
    embedding      = embedding, 
    loadings       = loadings,
    variance       = as.double(variance),
    variance_ratio = as.double(variance_ratio)
  )
}


main <- function() {
  m <- TENxMatrix(args$normalized_selected_h5, group = "matrix")
  # Coerce straight from the DelayedArray to the target representation, so peak
  # memory reflects the format under test rather than a sparse copy plus a
  # dense one.
  if (args$dense) {
    m <- as(m, "matrix")
    print_message(sprintf("dense matrix: %.0f MB\n", as.numeric(object.size(m)) / 1e6))
  } else {
    m <- as(m, "dgCMatrix")
  }
  print_message(sprintf("  matrix (genes x cells): %d x %d\n", nrow(m), ncol(m)))

  res <- run_pca(m, args)
  print_message(sprintf("  embedding: %d x %d, loadings: %d x %d\n",
    nrow(res$embedding), ncol(res$embedding),
    nrow(res$loadings),  ncol(res$loadings)))

  out_embeddings_tsv <- args$outputs[["embedding_tsv"]]
  fwrite(data.frame(cell_id = rownames(res$embedding), res$embedding), out_embeddings_tsv,
    sep = "\t", quote = FALSE, row.names = FALSE)
  print_message(sprintf("  wrote: %s\n", out_embeddings_tsv))

  out_loadings_tsv <- args$outputs[["loadings_tsv"]]
  fwrite(data.frame(gene = rownames(res$loadings), res$loadings), out_loadings_tsv,
    sep = "\t", quote = FALSE, row.names = FALSE)
  print_message(sprintf("  wrote: %s\n", out_loadings_tsv))
}

if (sys.nframe() == 0L) {
  main()
}
