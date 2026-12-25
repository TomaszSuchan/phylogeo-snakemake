# DAPC Analysis Script
# Discriminant Analysis of Principal Components for a single K.
# Reads a shared genlight RDS from dapc_genotypes (not the VCF).

Sys.setenv(R_INSTALL_PKG = "")
options(device = function(file = NULL, ...) {
  if (is.null(file)) {
    pdf(NULL)
  } else {
    pdf(file, ...)
  }
})

log_file <- snakemake@log[[1]]
dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
log_con <- file(log_file, open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")
on.exit({
  while (sink.number(type = "message") > 0) sink(type = "message")
  while (sink.number(type = "output") > 0) sink(type = "output")
  close(log_con)
}, add = TRUE)

suppressPackageStartupMessages({
  library(adegenet)
})

cat("=== DAPC Analysis (K =", snakemake@params[["k"]], ") ===\n")
cat("genlight RDS:", snakemake@input[["genlight_rds"]], "\n")
out_dir <- if ("bic" %in% names(snakemake@output) && !("results_rds" %in% names(snakemake@output))) {
  dirname(snakemake@output[["bic"]])
} else {
  dirname(snakemake@output[["results_rds"]])
}
cat("Output directory:", out_dir, "\n\n")

k <- as.numeric(snakemake@params[["k"]])
n_pca <- snakemake@params[["n_pca"]]
n_da <- snakemake@params[["n_da"]]
criterion <- snakemake@params[["criterion"]]
bic_only <- "bic_only" %in% names(snakemake@params) && isTRUE(snakemake@params[["bic_only"]])

if (k < 1 || (k < 2 && !bic_only)) {
  stop("DAPC requires K >= 2. The K = 1 BIC is computed by the dapc_bic_k1 rule.")
}

cat("Parameters:\n")
cat("  K:", k, "\n")
cat("  n_pca:", n_pca, "\n")
cat("  n_da:", n_da, "\n")
cat("  criterion:", criterion, "\n\n")

cat("Loading genlight...\n")
x <- readRDS(snakemake@input[["genlight_rds"]])
if (!inherits(x, "genlight")) {
  stop("Expected a genlight object in ", snakemake@input[["genlight_rds"]])
}
cat("genlight:", nInd(x), "individuals x", nLoc(x), "loci\n\n")

n_pca_used <- ifelse(n_pca == "retained", min(nInd(x) - 1L, nLoc(x)), as.numeric(n_pca))
n_pca_used <- max(1L, min(as.integer(n_pca_used), nInd(x) - 1L, nLoc(x)))

criterion_value <- NA

cat("Finding clusters for K =", k, "...\n")
if (bic_only) {
  grp <- list(grp = factor(rep("1", nInd(x))))
  cat("K = 1: one group; computing BIC only.\n")
} else {
  grp <- find.clusters(
    x,
    n.clust = k,
    choose.n.clust = FALSE,
    n.pca = n_pca_used,
    criterion = criterion
  )
}

# BIC from PCA scores via glPca (avoids expanding genlight to a full allele matrix).
tryCatch({
  n_pca_final <- n_pca_used
  if (n_pca_final < 1) {
    cat("WARNING: Cannot perform PCA (n_pca_final =", n_pca_final, ")\n")
    criterion_value <- NA
  } else {
    cat("Running glPca with", n_pca_final, "axes...\n")
    pca <- glPca(x, center = TRUE, scale = FALSE, nf = n_pca_final, loadings = FALSE)
    pca_coords <- pca$scores
    n_individuals <- nrow(pca_coords)
    n_pca_axes <- ncol(pca_coords)
    cat("PCA coordinates:", n_individuals, "individuals x", n_pca_axes, "axes\n")

    wss <- 0
    n_clusters_with_data <- 0
    for (cluster_id in unique(grp$grp)) {
      cluster_indices <- which(grp$grp == cluster_id)
      if (length(cluster_indices) > 1 && n_pca_axes > 0) {
        valid_indices <- cluster_indices[cluster_indices <= n_individuals]
        if (length(valid_indices) > 1) {
          cluster_coords <- pca_coords[valid_indices, , drop = FALSE]
          cluster_center <- colMeans(cluster_coords)
          if (all(is.finite(cluster_center))) {
            cluster_distances <- rowSums(
              (cluster_coords -
                matrix(cluster_center, nrow = nrow(cluster_coords),
                       ncol = ncol(cluster_coords), byrow = TRUE))^2
            )
            wss <- wss + sum(cluster_distances)
            n_clusters_with_data <- n_clusters_with_data + 1
          }
        }
      }
    }

    cat("WSS:", wss, ", Clusters with data:", n_clusters_with_data, "\n")
    if (wss > 0 && is.finite(wss) && n_individuals > 0) {
      criterion_value <- n_individuals * log(wss / n_individuals) + k * log(n_individuals)
      cat("BIC value:", criterion_value, "\n")
    } else {
      criterion_value <- NA
      cat("WARNING: Could not calculate BIC (WSS =", wss, ", n =", n_individuals, ")\n")
    }
  }
}, error = function(e) {
  cat("ERROR calculating BIC:", e$message, "\n")
  criterion_value <<- NA
})

if (bic_only) {
  if (!is.finite(criterion_value)) {
    stop("BIC at K = 1 could not be calculated")
  }
  bic_file <- snakemake@output[["bic"]]
  dir.create(dirname(bic_file), recursive = TRUE, showWarnings = FALSE)
  write.table(
    data.frame(K = k, BIC = criterion_value),
    bic_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  cat("BIC table saved to:", bic_file, "\n")
  cat("\n=== DAPC Analysis Complete (K =", k, ") ===\n")
} else {

cat("Performing DAPC...\n")
n_pca_dapc <- ifelse(n_pca == "retained", n_pca_used, as.numeric(n_pca))
# With too many axes any clusters separate perfectly. adegenet advises at most N/3.
if (n_pca_dapc > nInd(x) / 3) {
  n_pca_dapc <- max(1, floor(nInd(x) / 3))
  cat("n_pca lowered to", n_pca_dapc, "(a third of the individuals)\n")
}
n_da_dapc <- ifelse(n_da == "all", k - 1, as.numeric(n_da))
dapc_result <- dapc(
  x,
  grp$grp,
  n.pca = n_pca_dapc,
  n.da = n_da_dapc
)

cat("DAPC completed:\n")
cat("  ", ncol(dapc_result$ind.coord), "discriminant axes\n")
cat("  ", length(unique(grp$grp)), "clusters\n\n")

cluster_assignments <- data.frame(
  Ind = indNames(x),
  Cluster = as.character(grp$grp)
)

membership_probs <- as.data.frame(dapc_result$posterior)
membership_probs$Ind <- indNames(x)
membership_probs <- membership_probs[, c("Ind", setdiff(names(membership_probs), "Ind"))]

da_eig <- dapc_result$eig
da_var_exp <- da_eig / sum(da_eig) * 100

cat("Variance explained by DA axes:\n")
for (i in seq_len(min(5L, length(da_var_exp)))) {
  cat("  DA", i, ":", round(da_var_exp[i], 2), "%\n")
}
cat("\n")

cat("Creating scatter plot using native adegenet scatter()...\n")
dir.create(dirname(snakemake@output[["scatter_plot"]]), recursive = TRUE, showWarnings = FALSE)
scatter_width <- as.numeric(snakemake@params[["width"]])
scatter_height <- as.numeric(snakemake@params[["height"]])
if (is.na(scatter_width)) scatter_width <- 8
if (is.na(scatter_height)) scatter_height <- 6
pdf(snakemake@output[["scatter_plot"]], width = scatter_width, height = scatter_height)
scatter(dapc_result)
invisible(dev.off())
cat("Scatter plot saved to:", snakemake@output[["scatter_plot"]], "\n")

saveRDS(dapc_result, snakemake@output[["scatter_plot_rds"]])
cat("DAPC result saved to RDS:", snakemake@output[["scatter_plot_rds"]], "\n")

cat("\nSaving results...\n")
results <- list(
  dapc_result = dapc_result,
  cluster_assignments = cluster_assignments,
  membership_probs = membership_probs,
  k = k,
  criterion_value = criterion_value,
  criterion_type = "BIC",
  da_var_exp = da_var_exp
)

dir.create(dirname(snakemake@output[["results_rds"]]), recursive = TRUE, showWarnings = FALSE)
saveRDS(results, snakemake@output[["results_rds"]])
cat("Results RDS saved to:", snakemake@output[["results_rds"]], "\n")

write.table(
  cluster_assignments,
  snakemake@output[["cluster_assignments"]],
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
cat("Cluster assignments saved to:", snakemake@output[["cluster_assignments"]], "\n")

write.table(
  membership_probs,
  snakemake@output[["membership_probs"]],
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
cat("Membership probabilities saved to:", snakemake@output[["membership_probs"]], "\n")

cat("\n=== DAPC Analysis Complete (K =", k, ") ===\n")

}

if (file.exists("Rplots.pdf")) {
  tryCatch(file.remove("Rplots.pdf"), error = function(e) NULL)
}
