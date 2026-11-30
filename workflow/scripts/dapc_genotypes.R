#!/usr/bin/env Rscript
# Stream VCF genotypes into an adegenet genlight RDS (no vcfR full-VCF load).
#
# Large SNP panels OOM under read.vcfR + vcfR2genind. Dosages are streamed with
# bcftools+awk into a temp matrix, then wrapped as genlight for find.clusters/dapc.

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

vcf_file <- snakemake@input[["vcf"]]
out_rds <- snakemake@output[["genlight_rds"]]
ploidy <- as.integer(snakemake@params[["ploidy"]])

dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
tmpdir <- snakemake@resources[["tmpdir"]]
if (is.null(tmpdir) || !nzchar(tmpdir)) {
  tmpdir <- tempdir()
}
dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)

cat("=== DAPC genotype conversion (streaming → genlight) ===\n")
cat("VCF:", vcf_file, "\n")
cat("ploidy:", ploidy, "\n")

sample_names <- system2("bcftools", c("query", "-l", vcf_file), stdout = TRUE)
if (length(sample_names) == 0L || any(!nzchar(sample_names))) {
  stop("bcftools query -l returned no samples for ", vcf_file)
}
n_samples <- length(sample_names)
cat("VCF samples:", n_samples, "\n")

dosage_file <- tempfile(pattern = "dapc_dosage_", tmpdir = tmpdir, fileext = ".txt")
on.exit(unlink(dosage_file), add = TRUE)

# Missing → NA; ploidy=1 collapses diploid-encoded haploid/pseudohaploid to 0/1.
awk_script <- paste0(
  "BEGIN { FS = \"\\t\"; OFS = \" \"; n_var = 0; n_miss = 0; max_d = 0 }\n",
  "{\n",
  "  out = \"\"; scored = 0; first = 1\n",
  "  for (i = 1; i <= NF; i++) {\n",
  "    gt = $i\n",
  "    if (gt == \"\") continue\n",
  "    scored++\n",
  "    d = \"NA\"\n",
  "    if (!(gt == \".\" || gt == \"./.\") && !(gt == \".|.\")) {\n",
  "      nalleles = split(gt, a, \"[/|]\"); missing = 0; dosage = 0\n",
  "      for (j = 1; j <= nalleles; j++) {\n",
  "        if (a[j] == \".\") { missing = 1; break }\n",
  "        if ((a[j] + 0) > 0) dosage++\n",
  "      }\n",
  "      if (!missing) {\n",
  "        if (ploidy == 1 && nalleles > 1) d = (dosage > 0) ? 1 : 0\n",
  "        else {\n",
  "          if (dosage > ploidy) {\n",
  "            printf(\"Genotype dosages exceed ploidy (%d). GT=%s dosage=%d\\n\", ploidy, gt, dosage) > \"/dev/stderr\"\n",
  "            exit 1\n",
  "          }\n",
  "          d = dosage\n",
  "        }\n",
  "        if ((d + 0) > max_d) max_d = d + 0\n",
  "      } else n_miss++\n",
  "    } else n_miss++\n",
  "    if (!first) out = out OFS\n",
  "    out = out d; first = 0\n",
  "  }\n",
  "  if (scored != nsamples) {\n",
  "    printf(\"GT field count %d != sample count %d\\n\", scored, nsamples) > \"/dev/stderr\"\n",
  "    exit 1\n",
  "  }\n",
  "  print out\n",
  "  n_var++\n",
  "}\n",
  "END {\n",
  "  printf(\"VCF variants: %d\\n\", n_var) > \"/dev/stderr\"\n",
  "  printf(\"Missing genotypes: %d\\n\", n_miss) > \"/dev/stderr\"\n",
  "  printf(\"Max dosage written: %d\\n\", max_d) > \"/dev/stderr\"\n",
  "}\n"
)
awk_file <- tempfile(pattern = "dapc_gt_", tmpdir = tmpdir, fileext = ".awk")
on.exit(unlink(awk_file), add = TRUE)
writeLines(awk_script, awk_file)

cat("Streaming dosages with bcftools + awk...\n")
status <- system2(
  "bash",
  c(
    "-c",
    paste(
      "set -euo pipefail;",
      "bcftools", "query", "-f", "'[%GT\\t]\\n'", shQuote(vcf_file), "|",
      "awk", "-v", paste0("ploidy=", ploidy), "-v", paste0("nsamples=", n_samples),
      "-f", shQuote(awk_file),
      ">", shQuote(dosage_file)
    )
  ),
  stdout = TRUE,
  stderr = TRUE
)
cat(paste(status, collapse = "\n"), "\n")
if (!is.null(attr(status, "status")) && attr(status, "status") != 0L) {
  stop("Dosage streaming failed")
}

cat("Reading dosage matrix...\n")
vals <- scan(dosage_file, what = integer(), quiet = TRUE, na.strings = "NA")
if (length(vals) %% n_samples != 0L) {
  stop("Dosage file length ", length(vals), " is not a multiple of ", n_samples)
}
n_var <- as.integer(length(vals) / n_samples)
cat("VCF variants:", n_var, "\n")
dosage_mat <- matrix(vals, nrow = n_var, ncol = n_samples, byrow = TRUE)
rm(vals)
invisible(gc())

cat("Building genlight...\n")
gl <- new(
  "genlight",
  lapply(seq_len(n_samples), function(j) as.integer(dosage_mat[, j]))
)
indNames(gl) <- sample_names
ploidy(gl) <- as.integer(ploidy)
locNames(gl) <- paste0("L", seq_len(n_var))

rm(dosage_mat)
invisible(gc())

cat("genlight:", nInd(gl), "individuals x", nLoc(gl), "loci\n")
saveRDS(gl, out_rds)
cat("Wrote:", out_rds, "\n")
