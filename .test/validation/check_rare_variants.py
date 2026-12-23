#!/usr/bin/env python3
"""What happens to diversity statistics when rare variants are removed first?

    python check_rare_variants.py

Three populations of ten diploids are simulated (12,000 loci of 150 bp, theta = 0.0028). Nucleotide
diversity, Watterson's theta and Tajima's D of the first population are calculated from all variants,
from variants with MAC > 1, and from variants with MAC > 1 and MAF >= 0.05. This is why the all-sites
dataset has no MAC or MAF filter by default. Needs msprime and numpy; takes about half a minute.
"""
from concurrent.futures import ProcessPoolExecutor

import msprime
import numpy as np

NE, MU, LOCI, WIDTH, COPIES = 100_000, 7e-9, 1500, 150, 20
FILTERS = {"no filter": lambda minor, copies: True,
           "MAC > 1": lambda minor, copies: minor > 1,
           "MAC > 1 and MAF >= 0.05": lambda minor, copies: minor > 1 and minor / copies >= 0.05}


def replicate(seed):
    """{filter: [sum of pairwise differences, segregating sites]} of population A in 1,500 loci."""
    demography = msprime.Demography()
    for name in "ABCX":
        demography.add_population(name=name, initial_size=NE)
    demography.add_population_split(time=40_000, derived=["A", "B", "C"], ancestral="X")
    result = {name: [0.0, 0] for name in FILTERS}
    loci = msprime.sim_ancestry({p: COPIES // 2 for p in "ABC"}, demography=demography, sequence_length=WIDTH,
                                num_replicates=LOCI, random_seed=seed)
    for i, locus in enumerate(loci):
        for variant in msprime.sim_mutations(locus, rate=MU, random_seed=seed * 100_000 + i + 1).variants():
            alleles = len(variant.alleles)
            total = np.bincount(variant.genotypes, minlength=alleles)          # all three populations
            first = np.bincount(variant.genotypes[:COPIES], minlength=alleles)  # population A
            minor = total.sum() - total.max()
            if minor == 0:
                continue
            for name, keep in FILTERS.items():
                if keep(minor, total.sum()):
                    result[name][0] += 1 - (first * (first - 1)).sum() / (COPIES * (COPIES - 1))
                    result[name][1] += (first > 0).sum() > 1
    return result


def tajima_d(differences, segregating, n=COPIES):
    i = np.arange(1, n)
    a1, a2 = (1 / i).sum(), (1 / i**2).sum()
    b1, b2 = (n + 1) / (3 * (n - 1)), 2 * (n * n + n + 3) / (9 * n * (n - 1))
    e1 = (b1 - 1 / a1) / a1
    e2 = (b2 - (n + 2) / (a1 * n) + a2 / a1**2) / (a1**2 + a2)
    return (differences - segregating / a1) / np.sqrt(e1 * segregating + e2 * segregating * (segregating - 1))


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool:
        replicates = list(pool.map(replicate, range(1, 9)))
    theta, sites = 4 * NE * MU, LOCI * WIDTH * len(replicates)
    harmonic = (1 / np.arange(1, COPIES)).sum()
    for name in FILTERS:
        differences = sum(r[name][0] for r in replicates) / sites
        watterson = sum(r[name][1] for r in replicates) / harmonic / sites
        d = np.mean([tajima_d(*r[name]) for r in replicates])
        print(f"{name:<26} pi {100 * (differences / theta - 1):+.0f}%, Watterson's theta {100 * (watterson / theta - 1):+.0f}%, Tajima's D {d:.2f}")
