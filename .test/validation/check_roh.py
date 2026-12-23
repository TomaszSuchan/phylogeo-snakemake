#!/usr/bin/env python3
"""Compare F_ROH with the true inbreeding of the individuals from simulate_inbreeding.py.

    python check_roh.py FOLDER          (the output folder of simulate_inbreeding.py)

The same command as in the workflow is run (bcftools roh, workflow/rules/roh.smk), and F_ROH is
calculated from runs above different minimum lengths. The test is repeated with genotyping errors and
with one third of the loci. PLINK is run for comparison. Needs numpy, bcftools and plink in PATH.
"""
import random
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np

folder, GENOME = Path(sys.argv[1]), 120e6
truth = dict(line.split() for line in open(folder / "truth.txt"))
truth = {name: float(f) for name, f in truth.items()}
groups = {"outbred": "out", "cousins": "cous", "siblings": "sib", "selfed": "self"}


def report(label, f):
    """Mean F of each group and mean absolute error over all individuals."""
    means = [np.mean([f.get(name, 0) for name in truth if name.startswith(prefix)]) for prefix in groups.values()]
    error = np.mean([abs(f.get(name, 0) - true) for name, true in truth.items()])
    print(f"{label:<62}" + "".join(f"{m:>10.3f}" for m in means) + f"{error:>12.3f}")


def with_errors(name, lost=0.0, false=0.0, kept_loci=1.0):
    """Copy of the VCF in which some heterozygotes look homozygous, some homozygotes look
    heterozygous, or only a part of the loci is left."""
    random.seed(1)
    keep = {}
    with open(folder / f"{name}.vcf", "w") as copy:
        for line in open(folder / "inbreeding.vcf"):
            if not line.startswith("#"):
                fields = line.rstrip().split("\t")
                if not keep.setdefault(fields[2], random.random() < kept_loci):
                    continue
                for i in range(9, len(fields)):
                    if fields[i] == "0/1" and random.random() < lost:
                        fields[i] = random.choice(["0/0", "1/1"])
                    elif fields[i] in ("0/0", "1/1") and random.random() < false:
                        fields[i] = "0/1"
                line = "\t".join(fields) + "\n"
            copy.write(line)
    return name


def runs(name, mac=1, extra=""):
    """[(individual, length)] of the runs that bcftools roh finds."""
    command = (f"bcftools +fill-tags {folder}/{name}.vcf -- -t AF,AC,AN | "
               f"bcftools view -i 'INFO/AC>{mac} && INFO/AN-INFO/AC>{mac}' | bcftools roh --AF-dflt 0.5 -G 30 {extra} -Or -")
    lines = subprocess.run(command, shell=True, capture_output=True, text=True, check=True).stdout.splitlines()
    return [(line.split("\t")[1], float(line.split("\t")[5])) for line in lines if line.startswith("RG")]


def f_roh(found, minimum):
    f = Counter()
    for name, length in found:
        if length >= minimum * 1e6:
            f[name] += length / GENOME
    return f


print(f"{'':<62}" + "".join(f"{g:>10}" for g in groups) + f"{'mean error':>12}")
report("true F", truth)
for label, name, minima in (
    ("37 loci per Mb", "inbreeding", (0, 1, 2)),
    ("10% of heterozygotes read as homozygotes", with_errors("lost", lost=0.1), (0, 1, 2)),
    ("0.2% of homozygotes read as heterozygotes", with_errors("false", false=0.002), (0, 1, 2)),
    ("both errors", with_errors("both", lost=0.1, false=0.002), (0, 1, 2)),
    ("one third of the loci, 12 per Mb", with_errors("third", kept_loci=1 / 3), (0, 1, 2, 4)),
):
    found = runs(name)
    for minimum in minima:
        report(f"{label}, " + (f"runs of at least {minimum} Mb" if minimum else "all runs"), f_roh(found, minimum))
report("37 loci per Mb, all runs, with the true recombination rate", f_roh(runs("inbreeding", extra="-M 2.5e-8"), 0))
report("37 loci per Mb, all runs, singletons kept", f_roh(runs("inbreeding", mac=0), 0))

# PLINK: runs of homozygosity, and F from the excess of homozygous genotypes
plink = f"plink --vcf {folder}/inbreeding.vcf --double-id --allow-extra-chr --out {folder}/plink"
subprocess.run(f"{plink} --homozyg --homozyg-window-snp 20 --homozyg-snp 20 --homozyg-kb 1000 --homozyg-density 500 "
               f"--homozyg-gap 1000 --homozyg-window-het 0", shell=True, capture_output=True, check=True)
rows = [line.split() for line in open(folder / "plink.hom")][1:]
report("PLINK --homozyg, runs of at least 1 Mb", f_roh([(row[1], float(row[8]) * 1000) for row in rows], 1))
subprocess.run(f"{plink} --het", shell=True, capture_output=True, check=True)
report("PLINK --het", {row[1]: float(row[5]) for row in [line.split() for line in open(folder / "plink.het")][1:]})
