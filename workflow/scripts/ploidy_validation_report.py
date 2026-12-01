#!/usr/bin/env python3
"""Diagnostic: compare observed GT allele counts to configured analysis ploidy."""

from __future__ import annotations

import argparse
import subprocess
from collections import Counter
from pathlib import Path


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--vcf", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--snmf-ploidy", type=int, default=None)
    p.add_argument("--dapc-ploidy", type=int, default=None)
    p.add_argument("--max-loci", type=int, default=5000)
    args = p.parse_args()

    cmd = [
        "bash",
        "-c",
        f"bcftools query -f '[%GT\\t]\\n' {args.vcf} | head -n {args.max_loci}",
    ]
    out = subprocess.check_output(cmd, text=True)
    allele_counts = Counter()
    diploid_hom_only = True
    n_gt = 0
    for line in out.splitlines():
        for gt in line.strip().split("\t"):
            if not gt or gt in {".", "./.", ".|."}:
                continue
            alleles = [a for a in gt.replace("|", "/").split("/") if a != ""]
            if not alleles:
                continue
            n_gt += 1
            allele_counts[len(alleles)] += 1
            if len(alleles) == 2 and alleles[0] != alleles[1]:
                diploid_hom_only = False

    observed = sorted(allele_counts)
    notes = []
    for label, ploidy in (("snmf", args.snmf_ploidy), ("dapc", args.dapc_ploidy)):
        if ploidy is None:
            continue
        if ploidy == 1 and 2 in allele_counts and diploid_hom_only:
            notes.append(
                f"{label}.ploidy={ploidy} but GT fields are diploid-homozygous "
                f"(0/0,1/1); conversion collapses these to 0/1"
            )
        elif ploidy not in observed and observed:
            notes.append(
                f"{label}.ploidy={ploidy} not among observed allele-counts {observed}"
            )
        else:
            notes.append(f"{label}.ploidy={ploidy} compatible with observed allele-counts")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w") as fh:
        fh.write("key\tvalue\n")
        fh.write(f"n_genotypes_scanned\t{n_gt}\n")
        fh.write(f"observed_allele_counts\t{','.join(map(str, observed)) if observed else 'NA'}\n")
        for k, v in sorted(allele_counts.items()):
            fh.write(f"n_gt_alleles_{k}\t{v}\n")
        fh.write(f"diploid_homozygous_only\t{int(diploid_hom_only)}\n")
        fh.write(f"notes\t{'; '.join(notes) if notes else 'NA'}\n")


if __name__ == "__main__":
    main()
