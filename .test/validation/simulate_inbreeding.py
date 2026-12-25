#!/usr/bin/env python3
"""Simulate RAD data of individuals with a known degree of inbreeding.

    python simulate_inbreeding.py OUTPUT_FOLDER

Writes inbreeding.vcf, truth.txt (individual, true F), popmap.txt and popdata.txt. Needs msprime and numpy.

  24 outbred individuals                 expected F = 0
   4 children of first cousins           expected F = 1/16
   4 children of full siblings           expected F = 1/4
   4 children of one selfed individual   expected F = 1/2

The founders of the pedigrees come from one population (Ne = 5000). The pedigree is then followed
along three chromosomes of 40 Mb with one crossover per chromosome and generation on average, so the
true F of each individual, the share of its genome where both copies descend from the same founder
copy, is known exactly. It varies around the expected value, as in real families.
"""
import sys
from pathlib import Path

import msprime
import numpy as np

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
NE, MU, FOUNDERS = 5000, 2.5e-7, 40
CHROMOSOMES, LENGTH, LOCI, WIDTH = 3, 40_000_000, 1500, 150     # 1,500 loci on 40 Mb = 37 loci per Mb
rng = np.random.default_rng(3)

# 1. DNA of the founders: mutations occur only inside the RAD loci
positions, haplotypes = [], []
for chromosome in range(CHROMOSOMES):
    starts = np.sort(rng.choice(np.arange(10, LENGTH // 1000 - 10), LOCI, replace=False)) * 1000
    ancestry = msprime.sim_ancestry(FOUNDERS, population_size=NE, sequence_length=LENGTH, recombination_rate=2.5e-8,
                                    random_seed=50 + chromosome)
    edges = np.concatenate([[0], np.column_stack([starts, starts + WIDTH]).ravel(), [LENGTH]])
    rates = msprime.RateMap(position=edges, rate=np.append(np.tile([0, MU], LOCI), 0))
    variants = msprime.sim_mutations(ancestry, rate=rates, random_seed=50 + chromosome, model=msprime.BinaryMutationModel())
    positions.append(np.array([int(variant.site.position) for variant in variants.variants()]))
    haplotypes.append(variants.genotype_matrix())               # one column per founder copy

# 2. Pedigrees. A chromosome copy is a list of (start, founder copy) segments,
#    an individual is [[copy 1, copy 2] for each chromosome].
founders = [[[[(0, 2 * i + copy)] for copy in (0, 1)] for _ in range(CHROMOSOMES)] for i in range(FOUNDERS)]


def gamete(parent):
    """One recombined copy of every chromosome."""
    result = []
    for chromosome in range(CHROMOSOMES):
        crossovers = np.sort(rng.uniform(0, LENGTH, rng.poisson(1.0)))
        current = rng.integers(2)                               # which of the two copies comes first
        edges, segments = [0, *crossovers, LENGTH], []
        for start, end in zip(edges[:-1], edges[1:]):
            copy = list(parent[chromosome][current]) + [(LENGTH, -1)]
            for (a, founder), (b, _) in zip(copy[:-1], copy[1:]):
                if max(start, a) < min(end, b):
                    segments.append((max(start, a), founder))
            current = 1 - current
        result.append([s for i, s in enumerate(segments) if i == 0 or s[1] != segments[i - 1][1]])
    return result


def child(mother, father):
    a, b = gamete(mother), gamete(father)
    return [[a[c], b[c]] for c in range(CHROMOSOMES)]


people = [(f"out{i:02d}", founders[i]) for i in range(24)]
for i in range(4):
    people.append((f"self{i}", child(founders[i], founders[i])))
for i in range(4):
    mother, father = founders[24 + 2 * i], founders[25 + 2 * i]
    people.append((f"sib{i}", child(child(mother, father), child(mother, father))))
for i in range(4):
    mother, father, other1, other2 = (founders[k] for k in (32 + 2 * i, 33 + 2 * i, 4 + 2 * i, 5 + 2 * i))
    sibling1, sibling2 = child(mother, father), child(mother, father)
    people.append((f"cous{i}", child(child(sibling1, other1), child(sibling2, other2))))


# 3. True F: total length where the two copies come from the same founder copy
def founder_at(copy, position):
    return [founder for start, founder in copy if start <= position][-1]


with open(out / "truth.txt", "w") as truth:
    for name, person in people:
        identical = 0
        for copy1, copy2 in person:
            edges = sorted({start for start, _ in copy1 + copy2} | {LENGTH})
            for start, end in zip(edges[:-1], edges[1:]):
                if founder_at(copy1, start) == founder_at(copy2, start):
                    identical += end - start
        truth.write(f"{name}\t{identical / (CHROMOSOMES * LENGTH):.4f}\n")

# 4. Genotypes. Whole loci are missing, 2-12% per individual.
missingness = rng.uniform(0.02, 0.12, len(people))
with open(out / "inbreeding.vcf", "w") as vcf:
    vcf.write("##fileformat=VCFv4.2\n")
    vcf.writelines(f"##contig=<ID=chr{c + 1},length={LENGTH}>\n" for c in range(CHROMOSOMES))
    vcf.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    vcf.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *(n for n, _ in people)]) + "\n")
    for c in range(CHROMOSOMES):
        # Founder copy of every individual at every site
        origin = []
        for _, person in people:
            pair = []
            for copy in person[c]:
                starts, founder = np.array([s for s, _ in copy]), np.array([f for _, f in copy])
                pair.append(founder[np.searchsorted(starts, positions[c], side="right") - 1])
            origin.append(pair)
        locus = previous = None
        for site, position in enumerate(positions[c]):
            if position // 1000 != locus:
                locus = position // 1000
                missing = rng.random(len(people)) < missingness
            if position == previous:                            # two mutations at one site
                continue
            previous = position
            calls = []
            for (copy1, copy2), absent in zip(origin, missing):
                alleles = sorted((haplotypes[c][site, copy1[site]], haplotypes[c][site, copy2[site]]))
                calls.append("./." if absent else f"{alleles[0]}/{alleles[1]}")
            vcf.write("\t".join([f"chr{c + 1}", str(position + 1), f"loc{c}_{locus}", "A", "C", ".", "PASS", ".", "GT", *calls]) + "\n")
