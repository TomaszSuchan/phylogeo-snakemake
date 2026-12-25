# Which splits of the NeighborNet network have the highest weights?
#
#     Rscript check_neighbornet.R results/diploid        (in the environment of workflow/envs/neighbornet.yaml)
#
# A split divides the individuals into two groups; its weight is the length of its edges in the
# network. In the simulated data the split between the two regions should be the strongest one, and
# each of the six sites should be split from all others. One-individual splits are the outer branches
# and are left out.
suppressPackageStartupMessages(library(igraph))

for (folder in commandArgs(TRUE)) {
  network <- readRDS(list.files(file.path(folder, "neighbornet"), "neighbornet[.]rds$", full.names = TRUE)[1])
  samples <- read.delim(file.path(folder, "indpopdata.txt"))
  labels <- network$tip.label
  site <- samples$Site[match(labels, samples$Ind)]
  region <- samples$Region[match(labels, samples$Ind)]

  # All parallel edges of the network belong to one split. Without them it falls into two parts.
  graph <- graph_from_edgelist(network$edge, directed = FALSE)
  index <- network$splitIndex
  splits <- lapply(sort(unique(index)), function(i) {
    part <- components(delete_edges(graph, which(index == i)))$membership[seq_along(labels)]
    which(part == part[1])
  })
  weight <- vapply(sort(unique(index)), function(i) network$edge.length[index == i][1], numeric(1))
  size <- lengths(splits)
  inner <- size > 1 & size < length(labels) - 1

  weight_of <- function(members) {
    same <- vapply(splits, function(s) setequal(s, members) || setequal(s, setdiff(seq_along(labels), members)), logical(1))
    if (any(same)) max(weight[same]) else 0
  }
  region_weight <- weight_of(which(region == region[1]))
  site_weight <- vapply(split(seq_along(labels), site), weight_of, numeric(1))
  expected <- c(region_weight, site_weight)
  other <- which(inner & !(weight %in% expected))
  other <- other[which.max(weight[other])]
  members <- labels[splits[[other]]]
  if (length(members) > length(labels) / 2) members <- setdiff(labels, members)
  cat(sprintf("%s: split between the regions has rank %d of %d (weight %.4f); splits of sites found: %d/%d (%s); strongest other split: %.4f (%s)\n",
              basename(folder), sum(weight[inner] > region_weight) + 1L, sum(inner), region_weight, sum(site_weight > 0),
              length(site_weight), paste(sprintf("%.4f", site_weight), collapse = ", "), weight[other],
              if (length(members) < 6) paste(members, collapse = ", ") else paste(length(members), "individuals")))
}
