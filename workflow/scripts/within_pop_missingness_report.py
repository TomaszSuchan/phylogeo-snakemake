#!/usr/bin/env python3
"""Diagnostic: per-population mean individual missingness from a vcftools .imiss file."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--imiss", required=True, type=Path)
    p.add_argument("--indpopdata", required=True, type=Path)
    p.add_argument("--group-by", required=True)
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()

    imiss = pd.read_csv(args.imiss, sep="\t")
    # vcftools: INDV N_DATA N_GENOTYPE_FILTERED N_MISS N_TYPE_MISSING F_MISS
    ind_col = "INDV" if "INDV" in imiss.columns else imiss.columns[0]
    if "F_MISS" not in imiss.columns:
        raise SystemExit(f"No F_MISS column in {args.imiss}")

    pop = pd.read_csv(args.indpopdata, sep="\t")
    if "Ind" not in pop.columns:
        raise SystemExit(f"No Ind column in {args.indpopdata}")
    group = args.group_by
    if group not in pop.columns:
        raise SystemExit(f"group_by column {group!r} not in {args.indpopdata}")

    merged = imiss.merge(pop[["Ind", group]], left_on=ind_col, right_on="Ind", how="left")
    summary = (
        merged.groupby(group, dropna=False)
        .agg(
            n_individuals=(ind_col, "count"),
            mean_F_MISS=("F_MISS", "mean"),
            median_F_MISS=("F_MISS", "median"),
            max_F_MISS=("F_MISS", "max"),
        )
        .reset_index()
        .sort_values(group)
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.out, sep="\t", index=False, float_format="%.6f")


if __name__ == "__main__":
    main()
