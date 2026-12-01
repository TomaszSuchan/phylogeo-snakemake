#!/usr/bin/env python3
"""Filter samples by per-individual missingness using bcftools stats PSC rows."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def _parse_samples(path: Path) -> list[str]:
    samples = []
    with path.open() as fh:
        for line in fh:
            s = line.strip()
            if s and not s.startswith("#"):
                samples.append(s)
    if not samples:
        raise SystemExit(f"No samples in {path}")
    return samples


def _missing_rates(vcf: Path, samples: list[str], samples_file: Path) -> dict[str, float]:
    """Return sample -> missingness fraction from bcftools stats PSC."""
    cmd = [
        "bcftools",
        "view",
        "-S",
        str(samples_file),
        "-Ou",
        str(vcf),
    ]
    stats_cmd = ["bcftools", "stats", "-s", "-"]
    view = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    assert view.stdout is not None
    stats = subprocess.run(stats_cmd, stdin=view.stdout, capture_output=True, text=True)
    view.stdout.close()
    view_ret = view.wait()
    if view_ret != 0:
        err = view.stderr.read().decode() if view.stderr else ""
        sys.stderr.write(err)
        raise SystemExit(f"bcftools view failed with exit {view_ret}")
    if stats.returncode != 0:
        sys.stderr.write(stats.stderr)
        raise SystemExit(f"bcftools stats failed with exit {stats.returncode}")

    rates: dict[str, float] = {}
    for line in stats.stdout.splitlines():
        if not line.startswith("PSC"):
            continue
        # PSC, id, sample, nRefHom, nNonRefHom, nHets, nTs, nTv, nIndels,
        # average_depth, nSingletons, nMissing, ...
        parts = line.split("\t")
        if len(parts) < 12:
            continue
        sample = parts[2]
        n_ref = int(parts[3])
        n_alt = int(parts[4])
        n_het = int(parts[5])
        n_miss = int(parts[11])
        called = n_ref + n_alt + n_het
        total = called + n_miss
        rates[sample] = (n_miss / total) if total > 0 else 1.0

    missing = [s for s in samples if s not in rates]
    if missing:
        raise SystemExit(
            "bcftools stats PSC missing samples: "
            + ", ".join(missing[:20])
            + (" ..." if len(missing) > 20 else "")
        )
    return rates


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--vcf", required=True, type=Path)
    p.add_argument("--samples", required=True, type=Path, help="Input sample list")
    p.add_argument("--max-ind-missing", required=True, type=float)
    p.add_argument("--out-samples", required=True, type=Path)
    p.add_argument("--out-report", required=True, type=Path)
    p.add_argument(
        "--out-removed",
        required=True,
        type=Path,
        help="Two-column sample/reason table for individuals dropped by imiss",
    )
    args = p.parse_args()

    samples = _parse_samples(args.samples)
    args.out_samples.parent.mkdir(parents=True, exist_ok=True)
    args.out_report.parent.mkdir(parents=True, exist_ok=True)
    args.out_removed.parent.mkdir(parents=True, exist_ok=True)

    if args.max_ind_missing >= 1.0:
        args.out_samples.write_text("\n".join(samples) + "\n")
        with args.out_report.open("w") as fh:
            fh.write("Ind\tF_MISSING\tkept\n")
            for s in samples:
                fh.write(f"{s}\tNA\t1\n")
        with args.out_removed.open("w") as fh:
            fh.write("sample\treason\n")
        print(
            f"max_ind_missing={args.max_ind_missing} >= 1: kept all {len(samples)} samples",
            file=sys.stderr,
        )
        return

    rates = _missing_rates(args.vcf, samples, args.samples)
    kept = []
    removed_rows = []
    with args.out_report.open("w") as fh:
        fh.write("Ind\tF_MISSING\tkept\n")
        for s in samples:
            rate = rates[s]
            keep = int(rate <= args.max_ind_missing)
            fh.write(f"{s}\t{rate:.6f}\t{keep}\n")
            if keep:
                kept.append(s)
            else:
                removed_rows.append(
                    (
                        s,
                        f"individual missingness {rate:.4f} > {args.max_ind_missing:g}",
                    )
                )

    if not kept:
        raise SystemExit(
            f"No samples left after max_ind_missing={args.max_ind_missing}"
        )
    args.out_samples.write_text("\n".join(kept) + "\n")
    with args.out_removed.open("w") as fh:
        fh.write("sample\treason\n")
        for sample, reason in removed_rows:
            fh.write(f"{sample}\t{reason}\n")
    print(
        f"Kept {len(kept)}/{len(samples)} samples with F_MISSING <= {args.max_ind_missing}; "
        f"removed {len(removed_rows)}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
