#!/usr/bin/env python3
"""What does ipyrad's limit of two haplotypes per individual (max_alleles_consens = 2) remove in polyploids?

    python check_haplotypes.py

Individuals of six sites with the history and diversity of simulate_rad.py are simulated at 3,000 loci of
150 bp. A locus is lost for an individual that has more than two different haplotypes there. The script
counts these losses, how often every SNP of such a locus had at most two alleles in the individual, and
the heterozygous sites that remain. ipyrad itself is not run, and sequencing errors are not simulated.
Needs msprime and numpy; takes about half a minute.
"""
import msprime
import numpy as np

NE, MU, LOCI, WIDTH, PER_SITE = 5000, 2.5e-7, 3000, 150, 8

demography = msprime.Demography()
for population in ("A", "B", "C", "D", "E", "F", "West", "East", "Root"):
    demography.add_population(name=population, initial_size=NE)
demography.add_population_split(time=600, derived=["A", "B", "C"], ancestral="West")
demography.add_population_split(time=600, derived=["D", "E", "F"], ancestral="East")
demography.add_population_split(time=2500, derived=["West", "East"], ancestral="Root")

for ploidy in (2, 3, 4, 6):
    samples = [msprime.SampleSet(PER_SITE, population=p, ploidy=ploidy) for p in "ABCDEF"]
    lost, two_alleles, heterozygous = [], [], []
    loci = msprime.sim_ancestry(samples, demography=demography, sequence_length=WIDTH, recombination_rate=2.5e-8,
                                num_replicates=LOCI, random_seed=ploidy)
    for i, locus in enumerate(loci):
        genotypes = msprime.sim_mutations(locus, rate=MU, random_seed=i + 1, model=msprime.JC69()).genotype_matrix()
        for copies in np.split(genotypes, PER_SITE * 6, axis=1):               # SNPs in rows, copies in columns
            alleles = np.array([len(set(snp)) for snp in copies])
            lost.append(len({tuple(haplotype) for haplotype in copies.T}) > 2)
            two_alleles.append((alleles <= 2).all())
            heterozygous.append((alleles > 1).sum())
    lost, two_alleles, heterozygous = map(np.array, (lost, two_alleles, heterozygous))
    text = f"{ploidy}x: more than two haplotypes at {100 * lost.mean():.0f}% of the loci of an individual"
    if lost.any():
        text += (f", {100 * two_alleles[lost].mean():.1f}% of them with at most two alleles at every SNP; "
                 f"heterozygous sites per remaining locus {100 * (heterozygous[~lost].mean() / heterozygous.mean() - 1):+.0f}%")
    print(text)
