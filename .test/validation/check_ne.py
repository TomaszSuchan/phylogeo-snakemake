#!/usr/bin/env python3
"""How many individuals do the linkage disequilibrium methods need?

    python check_ne.py FOLDER CURRENTNE2 GONE2       (paths of the two programs)

One population of constant size (Ne = 500 or 5000) is simulated twice with the genome and the RAD loci
of the other tests. currentNe2 is run with 10 and 30 individuals, GONE2 with 30. The workflow installs
the programs in .snakemake/currentne2 and .snakemake/gone2. GONE2 needs 4 GB of memory.
Needs msprime and numpy.
"""
import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import msprime
import numpy as np

folder, currentne2, gone2 = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
LENGTH, LOCI, WIDTH, INDIVIDUALS = 40_000_000, 1500, 150, 30


def simulate(ne, seed):
    """Write VCFs with 10 and 30 individuals; SNPs need more than one copy of the rarer allele."""
    rng, sites = np.random.default_rng(seed), []
    # In small populations the last 100 generations are simulated exactly (Wright-Fisher model),
    # because the coalescent underestimates linkage between distant loci there.
    model = [msprime.DiscreteTimeWrightFisher(duration=100), msprime.StandardCoalescent()] if ne < 2000 else None
    for chromosome in (1, 2, 3):
        starts = np.sort(rng.choice(np.arange(10, LENGTH // 1000 - 10), LOCI, replace=False)) * 1000
        ancestry = msprime.sim_ancestry(INDIVIDUALS, population_size=ne, sequence_length=LENGTH, model=model,
                                        recombination_rate=2.5e-8, random_seed=10 * seed + chromosome)
        edges = np.concatenate([[0], np.column_stack([starts, starts + WIDTH]).ravel(), [LENGTH]])
        mu = 0.005 / (4 * ne)                                   # the same diversity for both sizes
        rates = msprime.RateMap(position=edges, rate=np.append(np.tile([0, mu], LOCI), 0))
        mutated = msprime.sim_mutations(ancestry, rate=rates, random_seed=10 * seed + chromosome,
                                        model=msprime.BinaryMutationModel())
        sites += [(chromosome, int(v.site.position) + 1, v.genotypes.reshape(INDIVIDUALS, 2).copy()) for v in mutated.variants()]
    for n in (10, 30):
        with open(folder / f"Ne{ne}_{seed}_{n}.vcf", "w") as vcf:
            vcf.write("##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID=chr{c},length={LENGTH}>\n" for c in (1, 2, 3)))
            vcf.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            vcf.write("\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split() + [f"i{i}" for i in range(n)]) + "\n")
            previous = None
            for chromosome, position, genotypes in sites:
                copies = genotypes[:n].sum()
                if min(copies, 2 * n - copies) > 1 and (chromosome, position) != previous:
                    previous = chromosome, position
                    calls = [f"{min(g)}/{max(g)}" for g in genotypes[:n]]
                    vcf.write("\t".join([f"chr{chromosome}", str(position), ".", "A", "C", ".", "PASS", ".", "GT", *calls]) + "\n")


def run_currentne2(ne, seed, n):
    name = folder / f"Ne{ne}_{seed}_{n}"
    subprocess.run([currentne2, "-r", "2.5", "-t", "1", "-o", f"{name}.current.txt", f"{name}.vcf"], capture_output=True, check=True)
    text = Path(f"{name}.current.txt").read_text()
    estimate = float(re.search(r"Ne point estimate.*\n([\d.]+)", text)[1])
    low, high = (float(re.search(rf"{side} (?:limit|bound) of 90%.*\n([\d.]+)", text)[1]) for side in ("Lower", "Upper"))
    return f"currentNe2, {n} individuals, simulation {seed}: Ne expected {ne}, found {estimate:.0f} (90% interval {low:.0f}-{high:.0f})"


def run_gone2(ne):
    name = folder / f"Ne{ne}_1_30"
    subprocess.run([gone2, "-g", "0", "-r", "2.5", "-t", "4", "-S", "1", "-o", str(name), f"{name}.vcf"], capture_output=True, check=True)
    rows = [line.split() for line in Path(f"{name}_GONE2_Ne").read_text().splitlines()[1:]]
    found = {int(row[0]): float(row[1]) for row in rows}
    return f"GONE2, 30 individuals: Ne expected {ne}, found " + ", ".join(f"{found[g]:.0f} (generation {g})" for g in (1, 20, 50, 100, 150))


if __name__ == "__main__":
    folder.mkdir(parents=True, exist_ok=True)
    cases = [(ne, seed) for ne in (500, 5000) for seed in (1, 2)]
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(simulate, *zip(*cases)))
        for line in pool.map(run_currentne2, *zip(*[(ne, seed, n) for ne, seed in cases for n in (10, 30)])):
            print(line)
    for ne in (500, 5000):
        print(run_gone2(ne))
