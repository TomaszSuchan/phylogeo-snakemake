#!/usr/bin/env python3
"""Compare the results of `fstats` with the gene flow that was simulated by simulate_gene_flow.py.

    python check_gene_flow.py results/none* results/pulse* ...

The folder names start with the scenario. Printed for each: how many tests are significant after correction, the
strongest one, the f-branch value of the true event, and whether the neighbour-joining tree is right.
Needs pandas.
"""
import sys
from pathlib import Path

import pandas as pd

from check_structure import splits

EXPECTED = {     # event, (branch, population) of f-branch, share of the genome
    "none": ("no gene flow", None, None),
    "pulse": ("E1 into W1, 10%", ("W1", "E1"), 0.10),
    "ancestral": ("E3 into the ancestor of W1 and W2, 10%", ("W1+W2", "E3"), 0.10),
    "hybrid": ("W2 = W3 + E3, 50% each", ("W2", "E3"), 0.50),
}
TREE = [{"W1", "W2"}, {"W1", "W2", "W3"}, {"E1", "E2"}, {"E1", "E2", "E3"}]

for folder in map(Path, sys.argv[1:]):
    event, where, share = EXPECTED[folder.name.rstrip("0123456789")]
    path = f"{folder}/fstats/{folder.name}.fstats"
    f3, f4, trios = (pd.read_csv(f"{path}.{x}.tsv", sep="\t") for x in ("f3", "f4", "dtrios"))
    fbranch = pd.read_csv(f"{path}.fbranch.tsv", sep="\t").drop(columns="branch").set_index("branch_descendants")
    fbranch.index = ["+".join(sorted(name.split(", "))) for name in fbranch.index]
    tree = splits(Path(f"{path}.tree.nwk").read_text())
    right = sum(frozenset(group) in tree for group in TREE)

    print(f"{folder.name}: simulated {event}; branches of the tree found: {right}/{len(TREE)}")
    a, b, c = f3.iloc[0], f4.iloc[0], trios.iloc[0]
    print(f"  f3  {f3.mixture.sum():>3} of {len(f3)} significant; lowest z {a.z:.1f}: {a.target} = {a.source1} + {a.source2}")
    print(f"  f4  {f4.gene_flow.sum():>3} of {len(f4)} significant; strongest |z| {abs(b.z):.1f}: ({b.A}, {b.B}) ({b.C}, {b.D}), more shared {b.more_shared}")
    print(f"  D   {trios.gene_flow.sum():>3} of {len(trios)} significant; strongest z {c.z:.1f}: P1 {c.P1}, P2 {c.P2}, P3 {c.P3}, D {c.D:.2f}, f4-ratio {c.f4_ratio:.2f}")
    if where:
        value = fbranch.loc[where[0], where[1]] if where[0] in fbranch.index else float("nan")
        highest = fbranch.stack()
        print(f"  f-branch {where[0]} - {where[1]}: simulated {share:.2f}, found {value:.2f}; highest value: {' - '.join(highest.idxmax())} {highest.max():.2f}")
    else:
        print(f"  f-branch: highest value {fbranch.max().max():.2f}")
