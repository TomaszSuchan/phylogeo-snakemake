"""D, f4-ratio and f-branch with Dsuite; writes tables with the names of the populations."""
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
from scipy.stats import false_discovery_control

log = open(snakemake.log[0], "w")
sys.stdout = sys.stderr = log
dsuite = Path(str(snakemake.input.dsuite)).resolve()
alpha = float(snakemake.params.alpha)
populations = pd.read_csv(snakemake.input.populations, sep="\t", dtype=str)
name_of = dict(zip(populations.code, populations.population))

with tempfile.TemporaryDirectory(dir=Path(snakemake.output.dtrios).parent) as folder:
    prefix = f"{folder}/trios"
    subprocess.run([dsuite, "Dtrios", "-c", "-k", str(snakemake.params.n_blocks), "-t", snakemake.input.tree, "-o", prefix,
                    snakemake.input.vcf, snakemake.input.samples], stdout=log, stderr=log, check=True)

    # The trios are arranged by the tree: P1 and P2 are closest relatives, D > 0 means that P2 and P3 share more alleles.
    # Dmin takes the arrangement with the lowest D; if it is significant, no tree fits without gene flow.
    trios = pd.read_csv(f"{prefix}_tree.txt", sep="\t")
    lowest = pd.read_csv(f"{prefix}_Dmin.txt", sep="\t")
    for table in (trios, lowest):
        table["set"] = [frozenset(row) for row in table[["P1", "P2", "P3"]].to_numpy()]
        table["p_adjusted"] = false_discovery_control(table["p-value"])
    trios = trios.merge(lowest[["set", "Dstatistic", "p_adjusted"]], on="set", suffixes=("", "_min"))
    trios = trios.rename(columns={"Dstatistic": "D", "Z-score": "z", "p-value": "p", "f4-ratio": "f4_ratio",
                                  "Dstatistic_min": "D_min", "p_adjusted_min": "p_adjusted_min"})
    trios["gene_flow"] = trios.p_adjusted < alpha

    # f-branch uses the f4-ratios of the trios that are significant after correction for the number of trios
    limit = trios.p[trios.gene_flow].max() * 1.0001 + 1e-15 if trios.gene_flow.any() else 0
    result = subprocess.run([dsuite, "Fbranch", "-p", str(limit), snakemake.input.tree, f"{prefix}_tree.txt"],
                            stdout=subprocess.PIPE, stderr=log, check=True, text=True)

for column in ("P1", "P2", "P3"):
    trios[column] = trios[column].map(name_of)
order = ["P1", "P2", "P3", "D", "z", "p", "p_adjusted", "gene_flow", "f4_ratio", "D_min", "p_adjusted_min", "BBAA", "ABBA", "BABA"]
trios.sort_values("z", ascending=False)[order].to_csv(snakemake.output.dtrios, sep="\t", index=False)

rows = [line.split("\t") for line in result.stdout.splitlines() if line.strip()]
header, rows = rows[0], rows[1:]
with open(snakemake.output.fbranch, "w") as out:
    out.write("\t".join(["branch", "branch_descendants", *(name_of.get(code, code) for code in header[2:])]) + "\n")
    for row in rows:
        descendants = ", ".join(name_of.get(code, code) for code in row[1].split(","))
        out.write("\t".join([row[0], descendants, *row[2:]]) + "\n")
