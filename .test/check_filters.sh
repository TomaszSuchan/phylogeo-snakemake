#!/usr/bin/env bash
# Run filtering and QC on the fixture and compare the results with vcftools and bcftools.
# Needs snakemake, bcftools, vcftools, vcfpy, pandas and numpy on PATH. Run from the repository root.
set -euo pipefail

d=results/test/filtered_data
snakemake --cores 2 --rerun-triggers mtime --configfile .test/config_filters.yaml -- \
  results/test/stats_vcf/test.filter_ledger.tsv \
  results/test/stats_vcf/original/test.subset.imiss \
  $d/test.allsites.filtered.vcf.gz

fail() { echo "FAILED: $1"; exit 1; }

# Individual missingness agrees with vcftools, and the filter removes the right samples.
truth=$(mktemp)
vcftools --vcf .test/data/Doc_WestCarp.vcf --missing-indv --stdout 2> /dev/null > "$truth"
diff <(cut -f1,5 "$truth") <(cut -f1,4 results/test/stats_vcf/original/test.subset.imiss) \
  || fail "imiss table differs from vcftools"
diff <(awk 'NR > 1 && $5 <= 0.16 {print $1}' "$truth" | sort) \
     <(sort $d/test.samples_after_ind_missing.txt) \
  || fail "max_ind_missing kept the wrong samples"

# The ledger reports a count for every stage.
! grep -P "^n_sites.*\tNA" results/test/stats_vcf/test.filter_ledger.tsv || fail "ledger has NA counts"

# The all-sites filter keeps every invariant site and only biallelic SNPs with MAC > 1.
n() { bcftools view -H "$@" | wc -l; }
# Sites with MAC 0 became invariant when samples were removed.
for expr in 'INFO/INVARIANT=1' 'INFO/INVARIANT=0 && MAC==0'; do
  [ "$(n -i "$expr" $d/test.allsites.vcf.gz)" = "$(n -i "$expr" $d/test.allsites.filtered.vcf.gz)" ] \
    || fail "all-sites filter dropped sites with $expr"
done
[ "$(n -i 'INFO/INVARIANT=0 && MAC==1' $d/test.allsites.filtered.vcf.gz)" = 0 ] || fail "all-sites filter kept singletons"

echo "All checks passed."
