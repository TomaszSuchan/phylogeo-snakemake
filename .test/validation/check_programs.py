#!/usr/bin/env python3
"""Two programs that give wrong numbers without a warning, and how the workflow avoids it.

    python check_programs.py results/diploid         (needs bcftools and rapidnj in PATH)
"""
import subprocess
import sys
import tempfile
from pathlib import Path

from check_structure import Dataset, splits

# 1. bcftools +fill-tags counts at most two allele copies per individual. For the tetraploids
#    0/0/0/1 and 0/0/1/1 the counts should be AC = 3 and AN = 8. "bcftools view -S" counts correctly,
#    so the workflow takes AC and AN from there (workflow/rules/preprocessing.smk).
vcf = """##fileformat=VCFv4.2
##contig=<ID=1>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb
1\t1\t.\tA\tC\t.\t.\t.\tGT\t0/0/0/1\t0/0/1/1
"""
with tempfile.TemporaryDirectory() as folder:
    Path(folder, "in.vcf").write_text(vcf)
    Path(folder, "samples").write_text("a\nb\n")
    query = "bcftools query -f 'AC=%INFO/AC AN=%INFO/AN'"
    for label, command in (("bcftools +fill-tags", f"bcftools +fill-tags {folder}/in.vcf -- -t AC,AN"),
                           ("bcftools view -S", f"bcftools view -S {folder}/samples {folder}/in.vcf")):
        found = subprocess.run(f"{command} | {query}", shell=True, capture_output=True, text=True).stdout.strip()
        print(f"{label:<22} two tetraploids, true AC=3 AN=8: {found}")

    # 2. RapidNJ counts N and IUPAC codes (heterozygotes) as differences, so that individuals with
    #    much missing data look distant. The workflow replaces them by gaps (workflow/rules/njtree.smk).
    d = Dataset(sys.argv[1])
    alignment = next(iter(d.files("filtered_data/NAME.loci.fasta"))).read_text().splitlines()
    masked = [line if line.startswith(">") else "".join(c if c in "ACGTacgt" else "-" for c in line) for line in alignment]
    everyone = frozenset(d.individuals)
    sites = [frozenset(name for name, s in zip(d.individuals, d.site) if s == site) for site in sorted(set(d.site))]
    for label, lines in (("alignment as it is", alignment), ("N and IUPAC as gaps", masked)):
        Path(folder, "in.fa").write_text("\n".join(lines) + "\n")
        subprocess.run(["rapidnj", f"{folder}/in.fa", "-i", "fa", "-a", "kim", "-x", f"{folder}/tree"], capture_output=True, check=True)
        tree = splits(Path(folder, "tree").read_text())
        found = sum(site in tree or everyone - site in tree for site in sites)
        print(f"RapidNJ, {label:<20} sites forming one branch: {found}/{len(sites)}")
