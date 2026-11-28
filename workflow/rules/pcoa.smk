"""
Rules for multivariate ordination analyses based on genetic distance matrices.
Includes PCoA on supported genetic distance matrices.
"""

def _get_pcoa_distance_input(wildcards):
    distance_inputs = {
        "euclidean": rules.euclidean_distance.output.dist,
        "kosman": rules.kosman_distance.output.dist,
        "avgsquared": rules.average_squared_genetic_difference.output.dist,
    }
    return distance_inputs[wildcards.distance]


rule pcoa_distance:
    """
    Perform PCoA (classical multidimensional scaling) on the requested
    distance matrix and output coordinates/eigenvalues in a PCA-like format.
    The output eigenvector file uses a first header row (ignored by the PCA
    plotting script) and has the first column with sample names so that
    it can be passed directly to the existing PCA plotting workflow.
    """
    input:
        dist=_get_pcoa_distance_input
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
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"],
    script:
        "../scripts/pcoa_from_euclidean_distance.R"
