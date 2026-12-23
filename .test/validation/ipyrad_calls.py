#!/usr/bin/env python3
"""Rewrite complete polyploid genotypes as ipyrad would write them.

    python ipyrad_calls.py tetraploid.vcf > tetraploid_ipyrad.vcf

ipyrad reports the two alleles it finds in an individual, not their dosage. A tetraploid 0/0/0/1
therefore becomes 0/1, and 0/0/0/0 becomes 0/0. If an individual has three alleles at a site, the
two most common are kept (ipyrad itself may discard such a locus, depending on its settings).
The simulated genotypes have no sequencing errors, so any difference between the results of the
two files comes from the lost dosage alone.
"""
import sys
from collections import Counter

for line in open(sys.argv[1]):
    if line.startswith("#"):
        print(line, end="")
        continue
    fields = line.rstrip("\n").split("\t")
    for i, call in enumerate(fields[9:], start=9):
        genotype, _, depth = call.partition(":")
        alleles = genotype.split("/")
        if "." in alleles:
            diploid = "./."
        else:
            present = sorted(int(allele) for allele, _ in Counter(alleles).most_common(2))
            diploid = f"{present[0]}/{present[-1]}"          # one allele -> 0/0, two alleles -> 0/1
        fields[i] = f"{diploid}:{depth}"
    print("\t".join(fields))
