#!/usr/bin/env python3
"""Write a compact filter ledger TSV for methods / provenance."""

from __future__ import annotations

import argparse
import hashlib
import subprocess
from pathlib import Path


def _n_lines(path: Path) -> int:
    if not path.exists():
        return 0
    n = 0
    with path.open() as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                n += 1
    return n


def _n_removed(path: Path) -> int:
    """Count body rows in a sample\\treason table (skip header)."""
    if not path.exists():
        return 0
    with path.open() as fh:
        next(fh, None)
        return sum(1 for line in fh if line.strip())


def _n_records(vcf: Path) -> str:
    if not vcf.exists():
        return "NA"
    try:
        out = subprocess.check_output(
            ["bash", "-c", f"bcftools query -f '\n' '{vcf}' | wc -l"],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
        return out or "NA"
    except (subprocess.CalledProcessError, FileNotFoundError):
        return "NA"


def _md5(path: Path) -> str:
    if not path.exists():
        return "NA"
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--project", required=True)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--samples-relatedness", required=True, type=Path)
    p.add_argument("--samples-imiss", required=True, type=Path)
    p.add_argument("--samples-removed", required=True, type=Path)
    p.add_argument("--vcf-subset", required=True, type=Path)
    p.add_argument("--vcf-filtered", required=True, type=Path)
    p.add_argument("--vcf-biallelic", required=True, type=Path)
    p.add_argument("--vcf-analysis", required=True, type=Path)
    p.add_argument("--max-ind-missing", required=True)
    p.add_argument("--f-missing", required=True)
    p.add_argument("--mac", required=True)
    p.add_argument("--maf", required=True)
    p.add_argument("--thinning-strategy", required=True)
    p.add_argument("--biallelic-expr", required=True)
    args = p.parse_args()

    rows = [
        ("project", args.project, "", ""),
        ("max_ind_missing", args.max_ind_missing, "", ""),
        ("f_missing", args.f_missing, "", ""),
        ("mac", args.mac, "", "MAC > mac at biallelic SNP stage"),
        ("maf", args.maf, "", "stacked with MAC when maf > 0"),
        ("biallelic_include_expr", args.biallelic_expr, "", ""),
        ("thinning_strategy", args.thinning_strategy, "", ""),
        (
            "n_samples_after_relatedness",
            str(_n_lines(args.samples_relatedness)),
            "",
            str(args.samples_relatedness),
        ),
        (
            "n_samples_after_imiss",
            str(_n_lines(args.samples_imiss)),
            _md5(args.samples_imiss),
            str(args.samples_imiss),
        ),
        (
            "n_samples_removed_total",
            str(_n_removed(args.samples_removed)),
            "",
            str(args.samples_removed),
        ),
        ("n_sites_subset", _n_records(args.vcf_subset), _md5(args.vcf_subset), str(args.vcf_subset)),
        ("n_sites_filtered", _n_records(args.vcf_filtered), _md5(args.vcf_filtered), str(args.vcf_filtered)),
        ("n_sites_biallelic", _n_records(args.vcf_biallelic), _md5(args.vcf_biallelic), str(args.vcf_biallelic)),
        ("n_sites_analysis", _n_records(args.vcf_analysis), _md5(args.vcf_analysis), str(args.vcf_analysis)),
    ]

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w") as fh:
        fh.write("key\tvalue\tmd5\tpath_or_note\n")
        for key, value, md5, note in rows:
            fh.write(f"{key}\t{value}\t{md5}\t{note}\n")


if __name__ == "__main__":
    main()
