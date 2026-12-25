#!/usr/bin/env python3
"""Simulate RAD data with and without gene flow, to test f3, f4, D and the f-branch statistic.

    python simulate_gene_flow.py OUTPUT_PREFIX SCENARIO [REPLICATE]

Writes PREFIX.vcf, .popmap.txt and .popdata.txt in ipyrad format. Needs msprime and numpy.

Seven populations of eight diploids, Ne = 5000. The rooted tree is (((W1,W2),W3),((E1,E2),E3)),Out:

    W1-W2 split 1000, W3 2000 generations ago; the same for E1-E2 and E3
    West and East split 5000, the outgroup 20,000 generations ago

SCENARIO is one of
    none       no gene flow: nothing should be significant
    pulse      200 generations ago 10% of W1 came from E1
    ancestral  1500 generations ago 10% of the ancestor of W1 and W2 came from E3
    hybrid     W2 was founded 100 generations ago by a 50:50 mixture of W3 and E3
"""
import sys

import msprime
import numpy as np

prefix, scenario = sys.argv[1], sys.argv[2]
replicate = int(sys.argv[3]) if len(sys.argv) > 3 else 0
POPULATIONS = ["W1", "W2", "W3", "E1", "E2", "E3", "Out"]
PER_POPULATION, NE, LENGTH, LOCI, WIDTH = 8, 5000, 40_000_000, 1500, 150
COORDINATES = [(49.2, 19.2), (49.3, 19.6), (49.0, 19.9), (48.9, 21.2), (49.0, 21.6), (48.7, 21.9), (48.5, 20.5)]

d = msprime.Demography()
for name in [*POPULATIONS, "W12", "West", "E12", "East", "In", "Root"]:
    d.add_population(name=name, initial_size=NE)
if scenario == "pulse":
    d.add_mass_migration(time=200, source="W1", dest="E1", proportion=0.1)       # backwards in time: W1 -> E1
if scenario == "hybrid":
    d.add_admixture(time=100, derived="W2", ancestral=["W3", "E3"], proportions=[0.5, 0.5])
    d.add_population_split(time=1000, derived=["W1"], ancestral="W12")
else:
    d.add_population_split(time=1000, derived=["W1", "W2"], ancestral="W12")
d.add_population_split(time=1000, derived=["E1", "E2"], ancestral="E12")
if scenario == "ancestral":
    d.add_mass_migration(time=1500, source="W12", dest="E3", proportion=0.1)
d.add_population_split(time=2000, derived=["W12", "W3"], ancestral="West")
d.add_population_split(time=2000, derived=["E12", "E3"], ancestral="East")
d.add_population_split(time=5000, derived=["West", "East"], ancestral="In")
d.add_population_split(time=20_000, derived=["In", "Out"], ancestral="Root")
d.sort_events()

rng = np.random.default_rng(5 + replicate)
names = [f"{population}-{i + 1:02d}" for population in POPULATIONS for i in range(PER_POPULATION)]
missingness = rng.uniform(0.02, 0.12, len(names))
with open(prefix + ".vcf", "w") as vcf:
    vcf.write('##fileformat=VCFv4.0\n##source=ipyrad_v.0.9.107\n'
              '##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of Samples With Data">\n'
              '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">\n'
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
              '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">\n')
    vcf.write("\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split() + names) + "\n")
    locus = 0
    for chromosome in (1, 2, 3):
        starts = np.sort(rng.choice(np.arange(10, LENGTH // 1000 - 10), LOCI, replace=False)) * 1000
        trees = msprime.sim_ancestry({p: PER_POPULATION for p in POPULATIONS}, demography=d, sequence_length=LENGTH,
                                     recombination_rate=2.5e-8, random_seed=chromosome + 10 * replicate)
        edges = np.concatenate([[0], np.column_stack([starts, starts + WIDTH]).ravel(), [LENGTH]])
        rates = msprime.RateMap(position=edges, rate=np.append(np.tile([0, 2.5e-7], LOCI), 0))
        sites = {}
        for v in msprime.sim_mutations(trees, rate=rates, random_seed=chromosome + 10 * replicate, model=msprime.JC69()).variants():
            sites.setdefault(int(v.site.position) // 1000 * 1000, []).append((int(v.site.position), np.array(v.alleles)[v.genotypes].reshape(-1, 2)))
        for start in starts:
            missing = rng.random(len(names)) < missingness
            for position, genotypes in sites.get(start, []):
                alleles, counts = np.unique(genotypes[~missing], return_counts=True)
                if len(alleles) < 2:
                    continue
                order = list(alleles[np.argsort(-counts)])
                calls = ["./.:0" if absent else "/".join(map(str, sorted(order.index(a) for a in pair))) + ":20"
                         for pair, absent in zip(genotypes, missing)]
                vcf.write("\t".join([f"chr{chromosome}", str(position), f"loc{locus}_pos{position - start}", order[0],
                                     ",".join(order[1:]), "13", "PASS", f"NS={(~missing).sum()};DP=1000", "GT:DP", *calls]) + "\n")
            locus += 1
with open(prefix + ".popmap.txt", "w") as out:
    out.writelines(f"{name}\t{name[:-3]}\n" for name in names)
with open(prefix + ".popdata.txt", "w") as out:
    out.write("Site\tLat\tLon\tRegion\n")
    out.writelines(f"{p}\t{lat}\t{lon}\t{'West' if p[0] == 'W' else 'East' if p[0] == 'E' else 'Outgroup'}\n"
                   for p, (lat, lon) in zip(POPULATIONS, COORDINATES))
