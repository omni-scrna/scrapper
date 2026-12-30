#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(rhdf5)
  library(scrapper)
  library(obkit)
})

# read_neighbors(): load a CSR neighbors graph from a *_neighbors.h5 file.
source("src/read_neighbors.R")

# --flavor is the algorithm: leiden, louvain (igraph's "multilevel") or walktrap.
# --objective is the quality function Leiden optimizes, with the same values and
# meaning as scanpy's --objective: modularity (with resolution) or cpm.
# Leiden takes --objective, --resolution and --random_seed; louvain takes
# --resolution and --random_seed; walktrap takes only --walktrap_steps.
args <- cli_schema("src/common/schema/CLUST.json") |>
  cli_params(
    flavor         = cli_param("character",
                               choices = c("leiden", "louvain", "walktrap")),
    objective      = cli_param("character", default = NULL,
                               choices = c("modularity", "cpm")),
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
  "--objective is required for leiden" =
    args$flavor != "leiden" || !is.null(args$objective),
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
if (args$flavor == "louvain") {
  
  clustering_result <- scrapper::clusterGraph(
    neighbors_graph,
    method = "multilevel",
    multilevel.resolution = args$resolution,
    seed = args$random_seed
  )
  
} else if (args$flavor == "leiden") {
  
  clustering_result <- scrapper::clusterGraph(
    neighbors_graph,
    method = "leiden",
    leiden.resolution = args$resolution,
    leiden.objective = args$objective,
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

