#!/usr/bin/env python3
"""Summarise VCFtools sequencing-depth outputs."""

import math
import sys


DEPTH_THRESHOLDS = (3, 5, 10)
HIGH_DEPTH_THRESHOLD = 100


class StreamingDepthStats:
    """Online depth stats (Welford) to avoid loading huge ldepth tables in memory."""

    def __init__(self):
        self.count = 0
        self.mean_value = 0.0
        self.m2 = 0.0
        self.min_value = float("inf")
        self.max_value = float("-inf")
        self.lt_counts = {t: 0 for t in DEPTH_THRESHOLDS}
        self.gt_high = 0

    def add(self, depth):
        self.count += 1
        delta = depth - self.mean_value
        self.mean_value += delta / self.count
        delta2 = depth - self.mean_value
        self.m2 += delta * delta2
        if depth < self.min_value:
            self.min_value = depth
        if depth > self.max_value:
            self.max_value = depth
        for threshold in DEPTH_THRESHOLDS:
            if depth < threshold:
                self.lt_counts[threshold] += 1
        if depth > HIGH_DEPTH_THRESHOLD:
            self.gt_high += 1

    @property
    def mean(self):
        return self.mean_value if self.count else float("nan")

    @property
    def stdev(self):
        if self.count < 2:
            return float("nan")
        return math.sqrt(self.m2 / (self.count - 1))

    @property
    def minimum(self):
        return self.min_value if self.count else float("nan")

    @property
    def maximum(self):
        return self.max_value if self.count else float("nan")


def as_float(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(number):
        return None
    return number


def as_int(value):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return 0


def median_sorted(values):
    """Median for small in-memory vectors (individual means only)."""
    if not values:
        return float("nan")
    values = sorted(values)
    n = len(values)
    mid = n // 2
    if n % 2:
        return values[mid]
    return (values[mid - 1] + values[mid]) / 2.0


def fmt(value):
    return "NA" if value is None or not math.isfinite(value) else f"{value:.6f}"


def summarize(individual_depth_path, site_depth_path, output_path):
    individual_depths = []
    individual_called_sites = []
    with open(individual_depth_path) as handle:
        header = None
        depth_idx = None
        n_sites_idx = None
        for line in handle:
            line = line.strip()
            if not line:
                continue
            fields = line.split()
            if header is None:
                header = fields
                try:
                    depth_idx = header.index("MEAN_DEPTH")
                    n_sites_idx = header.index("N_SITES")
                except ValueError:
                    break
                continue
            if len(fields) <= max(depth_idx, n_sites_idx):
                continue
            depth = as_float(fields[depth_idx])
            if depth is None:
                continue
            individual_depths.append(depth)
            individual_called_sites.append(as_int(fields[n_sites_idx]))

    site_stats = StreamingDepthStats()
    with open(site_depth_path) as handle:
        header = None
        depth_idx = None
        for line in handle:
            line = line.strip()
            if not line:
                continue
            fields = line.split()
            if header is None:
                header = fields
                try:
                    depth_idx = header.index("MEAN_DEPTH")
                except ValueError:
                    break
                continue
            if len(fields) <= depth_idx:
                continue
            depth = as_float(fields[depth_idx])
            if depth is not None:
                site_stats.add(depth)

    total_called_genotypes = sum(individual_called_sites)
    if total_called_genotypes:
        weighted_depth_sum = sum(
            depth * n_sites
            for depth, n_sites in zip(individual_depths, individual_called_sites)
        )
        overall_mean_depth = weighted_depth_sum / total_called_genotypes
    else:
        overall_mean_depth = float("nan")

    with open(output_path, "w") as out:
        out.write("Sequencing depth summary\n")
        out.write(f"Individual depth file: {individual_depth_path}\n")
        out.write(f"Site depth file: {site_depth_path}\n")
        out.write(f"Number of individuals: {len(individual_depths)}\n")
        out.write(f"Number of sites: {site_stats.count}\n")
        out.write(f"Called genotypes with depth: {total_called_genotypes}\n")
        out.write(f"Overall mean depth across called genotypes: {fmt(overall_mean_depth)}\n")
        out.write("\n")

        out.write("Per-individual mean depth\n")
        ind_stats = StreamingDepthStats()
        for depth in individual_depths:
            ind_stats.add(depth)
        out.write(f"Mean: {fmt(ind_stats.mean)}\n")
        out.write(f"Median: {fmt(median_sorted(individual_depths))}\n")
        out.write(f"SD: {fmt(ind_stats.stdev)}\n")
        out.write(f"Minimum: {fmt(min(individual_depths) if individual_depths else float('nan'))}\n")
        out.write(f"Maximum: {fmt(max(individual_depths) if individual_depths else float('nan'))}\n")
        for threshold in DEPTH_THRESHOLDS:
            count = ind_stats.lt_counts[threshold]
            pct = 100 * count / len(individual_depths) if individual_depths else float("nan")
            out.write(
                f"Individuals with mean depth < {threshold}: {count} ({fmt(pct)}%)\n"
            )
        count = ind_stats.gt_high
        pct = 100 * count / len(individual_depths) if individual_depths else float("nan")
        out.write(
            f"Individuals with mean depth > {HIGH_DEPTH_THRESHOLD}: {count} ({fmt(pct)}%)\n"
        )
        out.write("\n")

        out.write("Per-site mean depth\n")
        out.write(f"Mean: {fmt(site_stats.mean)}\n")
        out.write("Median: NA\n")
        out.write(f"SD: {fmt(site_stats.stdev)}\n")
        out.write(f"Minimum: {fmt(site_stats.minimum)}\n")
        out.write(f"Maximum: {fmt(site_stats.maximum)}\n")
        for threshold in DEPTH_THRESHOLDS:
            count = site_stats.lt_counts[threshold]
            pct = 100 * count / site_stats.count if site_stats.count else float("nan")
            out.write(f"Sites with mean depth < {threshold}: {count} ({fmt(pct)}%)\n")
        count = site_stats.gt_high
        pct = 100 * count / site_stats.count if site_stats.count else float("nan")
        out.write(f"Sites with mean depth > {HIGH_DEPTH_THRESHOLD}: {count} ({fmt(pct)}%)\n")


if __name__ == "__main__":
    try:
        snakemake_obj = snakemake  # type: ignore[name-defined]
        individual_depth = snakemake_obj.input.individual_depth
        site_depth = snakemake_obj.input.site_depth
        output = snakemake_obj.output.summary
    except NameError:
        if len(sys.argv) != 4:
            print(
                "Usage: summarize_depth_stats.py <input.idepth> <input.ldepth.mean> <output.txt>",
                file=sys.stderr,
            )
            sys.exit(1)
        individual_depth, site_depth, output = sys.argv[1:]

    summarize(individual_depth, site_depth, output)
