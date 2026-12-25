#!/usr/bin/env python3
"""Simulate RAD data in ipyrad format for a full test run. Needs msprime and numpy.

    python .test/simulate_rad.py OUTPUT_PREFIX [LOCI_PER_CHROMOSOME] [PLOIDY]

Writes PREFIX.vcf, .loci, .popmap.txt and .popdata.txt: 48 individuals from 6 sites in 2 regions,
3 chromosomes of 40 Mb, missing data, sites with three alleles, one badly genotyped individual,
one clone pair (12, 13) and, in diploids, one pair of full siblings (25, 27).
PLOIDY is 2 (default), 4, or 2,4 for alternating diploids and tetraploids in every site.
"""
import sys

import msprime
import numpy as np

prefix = sys.argv[1]
n_loci = int(sys.argv[2]) if len(sys.argv) > 2 else 1800
ploidies = [int(p) for p in sys.argv[3].split(",")] if len(sys.argv) > 3 else [2]
SITES = [
    ("Dolina-A", "Západ (W)", 49.23, 19.98), ("Dolina-B", "Západ (W)", 49.20, 20.05),
    ("Dolina-C", "Západ (W)", 48.90, 19.40), ("Hora_D", "East", 48.95, 21.50),
    ("Hora_E", "East", 49.02, 21.90), ("Hora_F", "East", 48.60, 22.30),
]
PER_SITE, LENGTH, WIDTH, NE = 8, 40_000_000, 150, 5000
IUPAC = {frozenset(k): v for k, v in (("AG", "R"), ("CT", "Y"), ("CG", "S"), ("AT", "W"), ("GT", "K"), ("AC", "M"))}
HEADER = """##fileformat=VCFv4.0
##source=ipyrad_v.0.9.107
##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of Samples With Data">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
##FORMAT=<ID=CATG,Number=1,Type=String,Description="Base Counts (CATG)">
"""

rng = np.random.default_rng(11)
names = [f"{site}-{i + 1:02d}" for site, *_ in SITES for i in range(PER_SITE)]
n = len(names)
missingness = rng.uniform(0.02, 0.12, n)
missingness[5] = 0.6
copies = [ploidies[i % len(ploidies)] for i in range(n)]

demography = msprime.Demography()
for population in ("A", "B", "C", "D", "E", "F", "West", "East", "Root"):
    demography.add_population(name=population, initial_size=NE)
demography.add_population_split(time=600, derived=["A", "B", "C"], ancestral="West")
demography.add_population_split(time=600, derived=["D", "E", "F"], ancestral="East")
demography.add_population_split(time=2500, derived=["West", "East"], ancestral="Root")


def consensus(alleles):
    """IUPAC code as in the .loci file; N for more than two alleles, as in ipyrad."""
    different = set(alleles)
    return alleles[0] if len(different) == 1 else IUPAC.get(frozenset(different), "N")


def add_relatives(genotype, position):
    if copies[12] == copies[13]:
        genotype[13] = genotype[12]
    if ploidies != [2]:
        return genotype
    phase = (position // 13_000_000) % 2
    genotype[25] = genotype[24][phase], genotype[26][1 - phase]
    genotype[27] = genotype[24][phase], genotype[26][phase]
    return genotype


locus = 0
with open(prefix + ".vcf", "w") as vcf, open(prefix + ".loci", "w") as loci:
    vcf.write(HEADER + "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *names]) + "\n")
    for chrom in range(1, 4):
        starts = np.sort(rng.choice(np.arange(10, LENGTH // 1000 - 10), n_loci, replace=False)) * 1000
        starts += rng.integers(0, 700, n_loci)
        trees = msprime.sim_ancestry(
            [msprime.SampleSet(1, population="ABCDEF"[i // PER_SITE], ploidy=copies[i]) for i in range(n)],
            demography=demography, sequence_length=LENGTH,
            recombination_rate=2.5e-8, random_seed=chrom,
        )
        # Mutations only inside the RAD loci
        breaks = np.concatenate([[0], np.column_stack([starts, starts + WIDTH]).ravel(), [LENGTH]])
        rates = msprime.RateMap(position=breaks, rate=np.append(np.tile([0, 2.5e-7], n_loci), 0))
        variants = {}
        for v in msprime.sim_mutations(trees, rate=rates, random_seed=chrom, model=msprime.JC69()).variants():
            variants[int(v.site.position)] = np.split(np.array(v.alleles)[v.genotypes], np.cumsum(copies)[:-1])
        for start in starts:
            missing = rng.random(n) < missingness
            sequences = np.tile(rng.choice(list("ACGT"), WIDTH), (n, 1))
            marks = [" "] * WIDTH
            for column in range(WIDTH):
                if start + column not in variants:
                    continue
                genotype = add_relatives(variants[start + column], start)
                sequences[:, column] = [consensus(alleles) for alleles in genotype]
                alleles, counts = np.unique(np.concatenate([g for g, absent in zip(genotype, missing) if not absent]), return_counts=True)
                if len(alleles) < 2:
                    continue
                order = list(alleles[np.argsort(-counts)])
                marks[column] = "*" if counts.min() > 1 else "-"
                depth = rng.poisson(20, n) + 6
                calls = [
                    "/".join("." * len(pair)) + ":0:0,0,0,0" if absent
                    else "/".join(map(str, sorted(order.index(a) for a in pair))) + f":{dp}:0,0,0,0"
                    for pair, absent, dp in zip(genotype, missing, depth)
                ]
                info = f"NS={n - missing.sum()};DP={depth[~missing].sum()}"
                vcf.write("\t".join([
                    f"chr{chrom}", str(start + column), f"loc{locus}_pos{column}", order[0], ",".join(order[1:]),
                    "13", "PASS", info, "GT:DP:CATG", *calls,
                ]) + "\n")
            for name, sequence, absent in zip(names, sequences, missing):
                if not absent:
                    loci.write(f"{name:<20}{''.join(sequence)}\n")
            loci.write(f"{'//':<20}{''.join(marks)}|{locus}:chr{chrom}:{start}-{start + WIDTH - 1}|\n")
            locus += 1

with open(prefix + ".popmap.txt", "w") as out:
    out.writelines(f"{name}\t{SITES[i // PER_SITE][0]}\n" for i, name in enumerate(names))
with open(prefix + ".popdata.txt", "w") as out:
    out.write("Site\tLat\tLon\tRegion\n")
    out.writelines(f"{site}\t{lat}\t{lon}\t{region}\n" for site, region, lat, lon in SITES)
