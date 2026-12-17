#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(rhdf5)
  library(scrapper)
  library(obkit)
})

# read_neighbors(): load a CSR neighbors graph from a *_neighbors.h5 file.
source("src/read_neighbors.R")

args <- cli_schema("src/common/schema/CLUST.json") |>
  cli_params(
    flavor         = cli_param("character",
                               choices = c("multilevel", "leiden_modularity", "leiden_cpm", "walktrap")),
    resolution     = cli_param("numeric", default = NULL),
    walktrap_steps = cli_param("integer", default = NULL),
    random_seed    = cli_param("integer", default = NULL)
  ) |>
  cli_outputs("clusters_tsv") |>
  cli_parse()

# logging
print_cmdline()
print_args(args)

# add some assertions
stopifnot(
  "--walktrap_steps is required for walktrap" =
    args$flavor != "walktrap" || !is.null(args$walktrap_steps),
  "--resolution is required for this flavor" =
    args$flavor == "walktrap" || !is.null(args$resolution),
  "--random_seed is required for this flavor" =
    args$flavor == "walktrap" || !is.null(args$random_seed)
)

# Reproducibility
set.seed(args$random_seed)

# Load neighbors graph
neighbors <- read_neighbors(args$neighbors_h5, group = "connectivities")

neighbors_graph <- neighbors$graph
cell_id <- neighbors$cell_ids


# Run clustering
if (args$flavor == "multilevel") {
  
  clustering_result <- scrapper::clusterGraph(
    neighbors_graph,
    method = "multilevel",
    multilevel.resolution = args$resolution,
    seed = args$random_seed
  )
  
} else if (args$flavor == "leiden_modularity") {
  
  clustering_result <- scrapper::clusterGraph(
    neighbors_graph,
    method = "leiden",
    leiden.resolution = args$resolution,
    leiden.objective = "modularity",
    seed = args$random_seed
  )
  
}  else if (args$flavor == "leiden_cpm") {
    
    clustering_result <- scrapper::clusterGraph(
      neighbors_graph,
      method = "leiden",
      leiden.resolution = args$resolution,
      leiden.objective = "cpm",
      seed = args$random_seed
    )
  
} else if (args$flavor == "walktrap") {
  
  clustering_result <- scrapper::clusterGraph(
    neighbors_graph,
    method = "walktrap",
    walktrap.steps = args$walktrap_steps
  )
  
} else {
  stop("Unknown --flavor: ", args$flavor)
}


# Extract clusters matrix
m_clusters <- data.frame(
  cell_id = cell_id,
  cluster = as.character(clustering_result$membership)
)

print_message(sprintf("Cluster matrix dimensions: %d x %d", 
                      nrow(m_clusters), ncol(m_clusters)))


# Save cluster matrix as .tsv
output_file <- args$outputs[["clusters_tsv"]]
print_message(sprintf("Writing output to: %s.", output_file))
write.table(
  m_clusters,
  file = output_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

