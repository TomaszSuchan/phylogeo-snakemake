# genind object with the ploidy of each individual taken from its genotypes, so that
# tab(freq = TRUE) gives correct allele frequencies in diploids, polyploids and mixtures of them.
vcf_to_genind <- function(vcf) {
  gt <- vcf@gt[, -1, drop = FALSE]
  gt <- sub(":.*", "", gt)
  copies <- nchar(gsub("[^/|]", "", gt)) + 1
  ploidy <- apply(copies, 2, max, na.rm = TRUE)
  cat("Ploidy of the individuals:", paste(names(table(ploidy)), table(ploidy), sep = "x in ", collapse = ", "), "\n")
  vcfR::vcfR2genind(vcf, sep = "[|/]", ploidy = ploidy)
}
