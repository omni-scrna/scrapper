#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(rhdf5)
  library(scrapper)
  library(obkit)
})

# read_neighbors(): load a CSR neighbors graph from a *_neighbors.h5 file.
source("src/read_neighbors.R")

ob <- cli_schema("src/common/schema/CLUST.json") |>
  cli_params(
    flavor         = cli_param("character",
                               choices = c("multilevel", "leiden_modularity", "leiden_cpm", "walktrap")),
    resolution     = "numeric",
    walktrap_steps = "integer",   # only used by walktrap; required anyway (no defaults)
    random_seed    = "integer"
  ) |>
  cli_outputs("clusters_tsv")
args <- cli_parse(ob)

# logging
print_cmdline()
print_args(args)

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


cat("Cluster matrix dimensions:\n")
print(dim(m_clusters))
cat("\n")


# Save cluster matrix as .tsv
output_file <- args$outputs[["clusters_tsv"]]

cat("Writing output to:\n")
cat(output_file, "\n\n")

write.table(
  m_clusters,
  file = output_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(file.info(output_file)[, c("size", "ctime")])
