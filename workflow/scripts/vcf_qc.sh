#!/usr/bin/env bash
# Per-sample and per-site missingness and mean depth in one pass, for any ploidy.
# Usage: vcf_qc.sh in.vcf.gz out_prefix
# Writes <prefix>.imiss, .lmiss, .idepth and .ldepth.mean with vcftools column names.
set -euo pipefail

vcf="$1"
prefix="$2"

# LD pruning goes through PLINK, which drops FORMAT/DP.
dp="."
if bcftools view -h "$vcf" | grep -q '^##FORMAT=<ID=DP,'; then
    dp="%DP"
fi

{ bcftools query -l "$vcf" | paste -sd'\t'; bcftools query -f "%CHROM\t%POS[\t$dp:%GT]\n" "$vcf"; } |
awk -F'\t' -v OFS='\t' -v prefix="$prefix" '
NR == 1 {
    n = split($0, sample, FS)
    lmiss = prefix ".lmiss"
    ldepth = prefix ".ldepth.mean"
    print "CHR", "POS", "N_DATA", "N_MISS", "F_MISS" > lmiss
    print "CHROM", "POS", "MEAN_DEPTH", "VAR_DEPTH" > ldepth
    next
}
{
    sites++
    miss = called = sum = sumsq = 0
    for (i = 1; i <= n; i++) {
        # Field is DP:GT, e.g. 12:0/1 or .:./.
        field = $(i + 2)
        if (substr(field, length(field)) == ".") { miss++; imiss[i]++ }
        if (substr(field, 1, 1) != ".") {
            d = field + 0
            called++; sum += d; sumsq += d * d
            dsum[i] += d; dsites[i]++
        }
    }
    print $1, $2, n, miss, miss / n > lmiss
    print $1, $2, (called ? sum / called : "nan"), \
        (called > 1 ? (sumsq - sum * sum / called) / (called - 1) : "nan") > ldepth
}
END {
    print "INDV", "N_DATA", "N_MISS", "F_MISS" > (prefix ".imiss")
    print "INDV", "N_SITES", "MEAN_DEPTH" > (prefix ".idepth")
    for (i = 1; i <= n; i++) {
        print sample[i], sites, imiss[i] + 0, (sites ? imiss[i] / sites : "nan") > (prefix ".imiss")
        print sample[i], dsites[i] + 0, (dsites[i] ? dsum[i] / dsites[i] : "nan") > (prefix ".idepth")
    }
}'
