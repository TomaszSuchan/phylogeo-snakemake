"""
Rules for multivariate ordination analyses based on genetic distance matrices.
Includes PCoA on supported genetic distance matrices.
"""

rule pcoa_distance:
    """
    Perform PCoA (classical multidimensional scaling) on the requested
    distance matrix and output coordinates/eigenvalues in a PCA-like format.
    The output eigenvector file uses a first header row (ignored by the PCA
    plotting script) and has the first column with sample names so that
    it can be passed directly to the existing PCA plotting workflow.
    """
    input:
        dist="results/{project}/gen_dist/{project}.{distance}_distance.tsv"
    output:
        eigvecs="results/{project}/PCoA/{project}.PCoA_{distance}.eigvecs",
        eigvals="results/{project}/PCoA/{project}.PCoA_{distance}.eigvals"
    conda:
        "../envs/r-plot.yaml"
    log:
        "logs/{project}/pcoa_{distance}_distance.log",
    benchmark:
        "benchmarks/{project}/pcoa_{distance}_distance.txt",
    wildcard_constraints:
        distance="euclidean|kosman|avgsquared"
    threads: lambda wildcards: _res(wildcards, "default", "threads")
    resources:
        mem_mb=lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime=lambda wildcards: _res(wildcards, "default", "runtime"),
    script:
        "../scripts/pcoa_from_euclidean_distance.R"
