#!/usr/bin/env python3
# pyright: reportMissingImports=false, reportUndefinedVariable=false
"""
Pairwise genetic distances between individuals from biallelic SNPs, for any ploidy.

A genotype is twice the frequency of the alternate allele within the individual. In diploids this
is the usual dosage 0, 1, 2; in tetraploids it is 0, 0.5, 1, 1.5, 2. Each genotype uses its own
number of allele copies, so samples of different ploidy can be compared.

- Kosman & Leonard (2005): mean of |g_i - g_j| / 2 over the sites genotyped in both individuals,
  which is the share of allele copies that differ
- Euclidean: missing genotypes are replaced by the mean of the site
- average squared difference (bed2diffs_v2 of EEMS): squared Euclidean distance / number of sites
"""

import re
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform

sys.stdout = sys.stderr = open(snakemake.log[0], "w")


class Genotypes(dict):
    """GT string -> genotype value; each distinct string is parsed once."""

    def __missing__(self, gt):
        alleles = re.split(r"[/|]", gt)
        value = np.nan if "." in alleles else 2 * sum(a != "0" for a in alleles) / len(alleles)
        self[gt] = value
        return value


def bcftools_query(*args):
    return subprocess.run(["bcftools", "query", *args, snakemake.input.vcf], check=True, capture_output=True, text=True).stdout


samples = bcftools_query("-l").split()
values = Genotypes()
rows = bcftools_query("-f", r"[%GT ]\n").splitlines()
genotypes = np.array([[values[gt] for gt in row.split()] for row in rows], dtype=np.float32).T
missing = np.isnan(genotypes)
n, n_sites = genotypes.shape
print(f"{n} samples, {n_sites} biallelic SNPs, {missing.sum()} missing genotypes")
print("Genotypes found:", ", ".join(sorted(values)))


def write(matrix, path):
    pd.DataFrame(matrix, index=samples, columns=samples).to_csv(path, sep="\t")


kosman = np.zeros((n, n))
for i in range(n - 1):
    shared = ~(missing[i] | missing[i + 1:])
    difference = np.where(shared, np.abs(genotypes[i] - genotypes[i + 1:]) / 2, 0)
    n_shared = shared.sum(axis=1)
    if (n_shared == 0).any():
        other = samples[i + 1 + int(np.argmin(n_shared))]
        raise ValueError(f"{samples[i]} and {other} have no genotyped site in common")
    kosman[i, i + 1:] = kosman[i + 1:, i] = difference.sum(axis=1, dtype=np.float64) / n_shared
write(kosman, snakemake.output.kosman)

genotypes = np.where(missing, np.nanmean(genotypes, axis=0), genotypes)
euclidean = squareform(pdist(genotypes))
write(euclidean, snakemake.output.euclidean)
write(euclidean**2 / n_sites, snakemake.output.avgsquared)
