#!/usr/bin/env python3
"""Merge relatedness and individual-missingness exclusion tables into one report."""

from __future__ import annotations

import argparse
from pathlib import Path


def _read_removed(path: Path) -> list[tuple[str, str]]:
    if not path.exists():
        return []
    rows = []
    with path.open() as fh:
        header = fh.readline()
        if not header:
            return rows
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            sample, reason = line.split("\t", 1)
            rows.append((sample, reason))
    return rows


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--relatedness", required=True, type=Path)
    p.add_argument("--imiss", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()

    rows = _read_removed(args.relatedness) + _read_removed(args.imiss)
    # Keep first reason if a sample appears twice (should not happen across stages).
    seen = set()
    unique = []
    for sample, reason in rows:
        if sample in seen:
            continue
        seen.add(sample)
        unique.append((sample, reason))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w") as fh:
        fh.write("sample\treason\n")
        for sample, reason in unique:
            fh.write(f"{sample}\t{reason}\n")


if __name__ == "__main__":
    main()
