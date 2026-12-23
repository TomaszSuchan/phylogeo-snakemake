#!/usr/bin/env python3
"""Write biallelic SNPs in STRUCTURE format: one row per allele copy, PLOIDY rows per individual.

Individuals with fewer copies than PLOIDY get missing values (-9) in the remaining rows, as the
STRUCTURE manual advises for samples of different ploidy.
"""
import argparse
import re
import subprocess

CODES = {"A": "1", "C": "2", "T": "3", "G": "4"}

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--vcf", required=True)
parser.add_argument("--out", required=True)
parser.add_argument("--ploidy", type=int, required=True)
args = parser.parse_args()


def bcftools_query(*options):
    return subprocess.run(["bcftools", "query", *options, args.vcf], check=True, capture_output=True, text=True).stdout


def copies(genotype):
    """STRUCTURE codes of all allele copies of a genotype such as A/A/C/C."""
    alleles = re.split(r"[/|]", genotype)
    if args.ploidy == 1 and len(set(alleles)) == 1:
        alleles = alleles[:1]  # haploids written as 0/0 and 1/1
    if len(alleles) > args.ploidy and "." not in alleles:
        raise SystemExit(f"Genotype {genotype} has more than {args.ploidy} allele copies. Check parameters.ploidy.")
    codes = [CODES.get(allele, "-9") for allele in alleles[: args.ploidy]]
    return codes + ["-9"] * (args.ploidy - len(codes))


samples = bcftools_query("-l").split()
known = {}
columns = []
for row in bcftools_query("-f", r"[%TGT ]\n").splitlines():
    genotypes = row.split()
    for genotype in set(genotypes) - known.keys():
        known[genotype] = copies(genotype)
    columns.append([known[genotype] for genotype in genotypes])

with open(args.out, "w") as out:
    for i, sample in enumerate(samples):
        for copy in range(args.ploidy):
            # The 0 fills the extra column declared in data/mainparams.
            out.write("\t".join([sample, "0", *(site[i][copy] for site in columns)]) + "\n")
print(f"{len(samples)} samples, {len(columns)} SNPs, {args.ploidy} rows per sample")
