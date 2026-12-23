"""Genetic distances between individuals, used by PCoA, NeighborNet and MAPI."""


rule genetic_distances:
    """Kosman, Euclidean and average squared distance from the biallelic SNPs, for any ploidy."""
    input:
        vcf=rules.select_biallelic.output.biallelic_vcf,
    output:
        kosman="results/{project}/gen_dist/{project}.kosman_distance.tsv",
        euclidean="results/{project}/gen_dist/{project}.euclidean_distance.tsv",
        avgsquared="results/{project}/gen_dist/{project}.avgsquared_distance.tsv",
    conda:
        "../envs/python.yaml"
    log:
        "logs/{project}/genetic_distances.log",
    benchmark:
        "benchmarks/{project}/genetic_distances.txt",
    threads: lambda wildcards: _res(wildcards, "gen_dist", "threads")
    resources:
        mem_mb=lambda wildcards: _res(wildcards, "gen_dist", "mem_mb"),
        runtime=lambda wildcards: _res(wildcards, "gen_dist", "runtime"),
    script:
        "../scripts/calculate_genetic_distances.py"
