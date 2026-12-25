# f3 and f4 statistics of all populations with ADMIXTOOLS 2, and a neighbour-joining tree of f2 distances.
#
# f3(target; source1, source2) < 0 shows that the target is a mixture related to the two sources. A
#   positive value does not exclude a mixture, because drift in the target hides it.
# f4(A, B; C, D) is 0 if A-B and C-D are pairs of the tree and exchanged no genes. Of the three ways
#   to pair four populations, the one closest to 0 is tested. If even this one differs from 0, no
#   tree without gene flow fits the four populations.
log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")
suppressPackageStartupMessages({
  library(admixtools)
  library(dplyr)
})

prefix <- sub("[.]bed$", "", snakemake@input[["bed"]])
populations <- read.delim(snakemake@input[["populations"]], colClasses = "character")
name_of <- setNames(populations$population, populations$code)
alpha <- as.numeric(snakemake@params[["alpha"]])

# Blocks of equal numbers of SNPs, in the order of the genome
n_snps <- length(readLines(snakemake@input[["bim"]]))
n_blocks <- min(as.integer(snakemake@params[["n_blocks"]]), n_snps)
blocks <- as.integer(table(cut(seq_len(n_snps), n_blocks, labels = FALSE)))
cat(nrow(populations), "populations,", n_snps, "SNPs,", n_blocks, "blocks of about", blocks[1], "SNPs\n")

# ── f3: every population as target, every pair of others as sources ──────────
sets <- bind_rows(lapply(populations$code, function(target) {
  sources <- t(combn(setdiff(populations$code, target), 2))
  tibble(pop1 = target, pop2 = sources[, 1], pop3 = sources[, 2])
}))
f3 <- f3blockdat_from_geno(prefix, sets, auto_only = FALSE, block_lengths = blocks, allsnps = TRUE,
                           adjust_pseudohaploid = FALSE, verbose = FALSE) %>%
  admixtools:::f3blockdat_to_f3out(FALSE) %>%
  transmute(
    target = name_of[pop1], source1 = name_of[pop2], source2 = name_of[pop3],
    f3 = est, se, z, p = pnorm(z), p_adjusted = p.adjust(p, "BH"),   # one-sided: only f3 < 0 shows a mixture
    n_snps = n, mixture = p_adjusted < alpha
  ) %>%
  arrange(z)
write.table(f3, snakemake@output[["f3"]], sep = "\t", quote = FALSE, row.names = FALSE)

# ── f4: all sets of four populations ─────────────────────────────────────────
columns <- c("A", "B", "C", "D", "f4", "se", "z", "p", "p_adjusted", "n_snps", "gene_flow", "more_shared", "z_other_pairings")
f4 <- setNames(data.frame(matrix(nrow = 0, ncol = length(columns))), columns)
if (nrow(populations) >= 4) {
  four <- t(combn(populations$code, 4))
  pairings <- bind_rows(lapply(list(c(1, 2, 3, 4), c(1, 3, 2, 4), c(1, 4, 2, 3)), function(i) {
    tibble(set = seq_len(nrow(four)), pop1 = four[, i[1]], pop2 = four[, i[2]], pop3 = four[, i[3]], pop4 = four[, i[4]])
  }))
  f4 <- qpdstat(prefix, pairings$pop1, pairings$pop2, pairings$pop3, pairings$pop4, comb = FALSE, auto_only = FALSE,
                block_lengths = blocks, allsnps = TRUE, verbose = FALSE) %>%
    left_join(pairings, by = paste0("pop", 1:4)) %>%
    group_by(set) %>%
    arrange(abs(z), .by_group = TRUE) %>%
    mutate(z_other_pairings = paste(sprintf("%.1f", z[-1]), collapse = ", ")) %>%
    slice(1) %>%
    ungroup() %>%
    transmute(
      A = name_of[pop1], B = name_of[pop2], C = name_of[pop3], D = name_of[pop4],
      f4 = est, se, z, p, p_adjusted = p.adjust(p, "BH"), n_snps = n, gene_flow = p_adjusted < alpha,
      more_shared = ifelse(f4 > 0, paste0(A, "-", C, " or ", B, "-", D), paste0(A, "-", D, " or ", B, "-", C)),
      z_other_pairings
    ) %>%
    arrange(desc(abs(z)))
}
write.table(f4, snakemake@output[["f4"]], sep = "\t", quote = FALSE, row.names = FALSE)

# ── tree for Dsuite: from the settings, or neighbour-joining of f2 ───────────
if (is.null(snakemake@params[["tree"]]) || !nzchar(snakemake@params[["tree"]])) {
  data <- plink_to_afs(prefix, pops = populations$code, verbose = FALSE)
  frequency <- data$afs[, populations$code]
  copies <- data$counts[, populations$code]
  noise <- frequency * (1 - frequency) / (copies - 1)      # sampling error of the frequencies
  n <- nrow(populations)
  f2 <- matrix(0, n, n, dimnames = list(populations$code, populations$code))
  for (i in seq_len(n)) for (j in seq_len(n)) if (i != j) {
    f2[i, j] <- mean((frequency[, i] - frequency[, j])^2 - noise[, i] - noise[, j], na.rm = TRUE)
  }
  tree <- ape::nj(as.dist(f2))
} else {
  tree <- ape::read.tree(snakemake@params[["tree"]])
  unknown <- setdiff(name_of, tree$tip.label)
  if (length(unknown)) stop("fstats.tree: populations missing in the tree: ", paste(unknown, collapse = ", "))
  tree <- ape::keep.tip(tree, name_of)
  tree$tip.label <- names(name_of)[match(tree$tip.label, name_of)]
}
if ("Outgroup" %in% tree$tip.label) tree <- ape::root(tree, "Outgroup", resolve.root = TRUE)
topology <- tree
topology$edge.length <- topology$node.label <- NULL
ape::write.tree(topology, snakemake@output[["tree_codes"]])
tree$tip.label <- name_of[tree$tip.label]
ape::write.tree(tree, snakemake@output[["tree"]])
