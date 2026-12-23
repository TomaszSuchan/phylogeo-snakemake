# Plots of the f3, f4, D and f-branch tables. The wildcard {plot} says which one.
source("workflow/scripts/plot_ggsave_utils.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})
log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

table <- read.delim(snakemake@input[["table"]], check.names = FALSE)
populations <- read.delim(snakemake@input[["populations"]], colClasses = "character")
alpha <- as.numeric(snakemake@params[["alpha"]])
tree <- ape::read.tree(snakemake@input[["tree"]])
tips <- tree$tip.label[tree$edge[tree$edge[, 2] <= length(tree$tip.label), 2]]   # populations in the order of the tree
heat <- scale_fill_gradient(low = "#FEE8C8", high = "#EF6548", na.value = "grey92")
theme_set(theme_bw())

if (snakemake@wildcards[["plot"]] == "f3") {
  # The three pairs of sources with the lowest f3 for every target
  best <- table %>%
    filter(!target %in% populations$population[populations$code == "Outgroup"]) %>%
    group_by(target) %>%
    slice_min(z, n = 3, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(target = factor(target, tips), sources = paste(source1, "+", source2),
           row = factor(row_number()))
  plot <- ggplot(best, aes(f3, reorder(row, -z), colour = mixture)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_errorbar(aes(xmin = f3 - 1.96 * se, xmax = f3 + 1.96 * se), width = 0.3, orientation = "y") +
    geom_point() +
    facet_grid(target ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_y_discrete(labels = setNames(best$sources, best$row)) +
    scale_colour_manual(values = c(`FALSE` = "grey40", `TRUE` = "#B30000"),
                        labels = c(`FALSE` = "not significant", `TRUE` = "mixture"), name = NULL) +
    labs(x = "f3 (target; source 1, source 2)", y = NULL,
         caption = "The three lowest values of each target with 95% intervals. Negative: the target is a mixture.") +
    theme(strip.text.y.left = element_text(angle = 0), strip.placement = "outside")
} else if (snakemake@wildcards[["plot"]] == "f4") {
  # For every pair of populations: in how many of the tests in which it could share excess alleles does it do so?
  if (nrow(table) == 0) {
    plot <- ggplot() + annotate("text", 0, 0, label = "f4 needs at least four populations") + theme_void()
  } else {
    # The sets of four populations that deviate most from a tree
    best <- table %>%
      slice_max(abs(z), n = 20, with_ties = FALSE) %>%
      mutate(set = sprintf("(%s, %s) (%s, %s)", A, B, C, D))
    plot <- ggplot(best, aes(f4, reorder(set, abs(z)), colour = gene_flow)) +
      geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
      geom_errorbar(aes(xmin = f4 - 1.96 * se, xmax = f4 + 1.96 * se), width = 0.3, orientation = "y") +
      geom_point() +
      scale_colour_manual(values = c(`FALSE` = "grey40", `TRUE` = "#B30000"),
                          labels = c(`FALSE` = "not significant", `TRUE` = "gene flow"), name = NULL) +
      labs(x = "f4 (A, B; C, D)", y = "Pairs of the best tree: (A, B) (C, D)",
           caption = sprintf("%d of %d sets of four populations fit no tree without gene flow (adjusted p < %g); 20 strongest with 95%% intervals.\nf4 > 0: A shares more alleles with C, or B with D. f4 < 0: A with D, or B with C.",
                             sum(table$gene_flow), nrow(table), alpha))
  }
} else if (snakemake@wildcards[["plot"]] == "dtrios") {
  # Highest D of every pair P2-P3 over all P1
  best <- table %>%
    group_by(P2, P3) %>%
    slice_max(z, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(P2 = factor(P2, tips), P3 = factor(P3, tips))
  plot <- ggplot(best, aes(P3, P2, fill = ifelse(gene_flow, D, NA))) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f\n(%s)", D, P1)), size = 2.5) +
    heat + coord_equal() +
    labs(x = "P3", y = "P2", fill = "D",
         caption = sprintf("Highest D of each pair, with the P1 of that test in brackets. Grey: adjusted p of at least %g.", alpha))
} else {
  # f-branch: excess sharing between a branch of the tree (row) and a population (column)
  columns <- setdiff(names(table), c("branch", "branch_descendants"))
  rows <- rev(unique(table$branch_descendants))
  long <- data.frame(
    branch = factor(rep(table$branch_descendants, length(columns)), rows),
    population = factor(rep(columns, each = nrow(table)), tips),
    f = suppressWarnings(as.numeric(unlist(table[columns])))
  )
  plot <- ggplot(long, aes(population, branch, fill = ifelse(f > 0, 100 * f, NA))) +
    geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(is.na(f), "", ifelse(f > 0, sprintf("%.1f", 100 * f), "0"))), size = 3) +
    heat + coord_equal() +
    labs(x = "Population", y = "Branch above", fill = "f-branch (%)",
         caption = "Percentage of the genome with excess allele sharing. Empty: cannot be tested in this tree.")
}
plot <- plot + axis_size_theme()
if (snakemake@wildcards[["plot"]] %in% c("dtrios", "fbranch")) plot <- plot + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())

dir.create(dirname(snakemake@output[["pdf"]]), recursive = TRUE, showWarnings = FALSE)
ggsave_pdf(snakemake@output[["pdf"]], plot, width = as.numeric(snakemake@params[["width"]]),
           height = as.numeric(snakemake@params[["height"]]))
saveRDS(plot, snakemake@output[["rds"]])
