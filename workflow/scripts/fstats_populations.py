"""Give every population a short code (P1, P2, ...; the outgroup is Outgroup, as Dsuite requires)."""
import sys

import pandas as pd

sys.stdout = sys.stderr = open(snakemake.log[0], "w")
column, outgroup = snakemake.params.column, snakemake.params.outgroup
samples = pd.read_csv(snakemake.input.indpopdata, sep="\t", dtype=str)
if column not in samples:
    raise SystemExit(f"fstats.population_column: indpopdata has no column '{column}'. Columns: {', '.join(samples)}")
sizes = samples[column].value_counts()
if outgroup and outgroup not in sizes:
    raise SystemExit(f"fstats.outgroup: no population '{outgroup}' in column '{column}'. Populations: {', '.join(sorted(sizes.index))}")

small = sizes[sizes < int(snakemake.params.min_individuals)].index.difference([outgroup])
if len(small):
    print(f"Left out, fewer than {snakemake.params.min_individuals} individuals: {', '.join(small)}")
populations = sorted(sizes.index.difference(small))
needed = 4 if outgroup else 3
if len(populations) < needed:
    raise SystemExit(f"fstats needs at least {needed} populations{' with an outgroup' if outgroup else ''}, found {len(populations)}")

table = pd.DataFrame({"code": [f"P{i + 1}" for i in range(len(populations))], "population": populations})
table["individuals"] = table.population.map(sizes)
table.loc[table.population == outgroup, "code"] = "Outgroup"
table.to_csv(snakemake.output.populations, sep="\t", index=False)
samples["code"] = samples[column].map(table.set_index("population").code).fillna("xxx")     # xxx: ignored by Dsuite
samples[["Ind", "code"]].to_csv(snakemake.output.samples, sep="\t", index=False, header=False)
print(table.to_string(index=False))
