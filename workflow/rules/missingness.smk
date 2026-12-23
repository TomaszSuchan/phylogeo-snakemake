"""
Rules for calculating and plotting missingness statistics (individual and locus level).
Missingness is calculated for:
1. Original VCF (after user sample subset, before relatedness filtering) - {project}.subset.imiss/lmiss
2. Filtered VCF (before thinning) - {project}.filtered.imiss/lmiss
3. Analysis SNPs (after thinning_strategy) - {project}.analysis_snps.imiss/lmiss

Plots: Histograms for imiss and lmiss (original, filtered and analysis datasets).

Also calculates VCF statistics: chromosomes, RAD fragments, and variants.
"""


def _missing_indv_input(wildcards):
    _qc_assert_tag(wildcards)
    return rules.vcf_qc.output.imiss.format(
        project=wildcards.project,
        stage=wildcards.stage,
        qc_tag=wildcards.qc_tag,
    )


def _missing_loci_input(wildcards):
    _qc_assert_tag(wildcards)
    return rules.vcf_qc.output.lmiss.format(
        project=wildcards.project,
        stage=wildcards.stage,
        qc_tag=wildcards.qc_tag,
    )


rule plot_imiss_histogram:
    input:
        imiss = _missing_indv_input,
    output:
        pdf = "results/{project}/stats_vcf/{stage}/plots/{project}.{qc_tag}.imiss_histogram.pdf",
        rds = "results/{project}/stats_vcf/{stage}/plots/{project}.{qc_tag}.imiss_histogram.rds",
        summary = "results/{project}/stats_vcf/{stage}/{project}.{qc_tag}.imiss_summary.txt",
    wildcard_constraints:
        **_QC_WILDCARD_CONSTRAINTS_NO_BIALLELIC,
    log:
        "logs/{project}/plot_imiss_histogram_{stage}_{qc_tag}.log",
    params:
        width = lambda wildcards: _plot_param(wildcards.project, "qc_histogram", "width"),
        height = lambda wildcards: _plot_param(wildcards.project, "qc_histogram", "height"),
        dpi = lambda wildcards: _plot_param(wildcards.project, "qc_histogram", "dpi"),
    conda:
        "../envs/r-plot.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    script:
        "../scripts/plot_missingness_histogram.R"


rule plot_lmiss_histogram:
    input:
        lmiss = _missing_loci_input,
    output:
        pdf = "results/{project}/stats_vcf/{stage}/plots/{project}.{qc_tag}.lmiss_histogram.pdf",
        rds = "results/{project}/stats_vcf/{stage}/plots/{project}.{qc_tag}.lmiss_histogram.rds",
        summary = "results/{project}/stats_vcf/{stage}/{project}.{qc_tag}.lmiss_summary.txt",
    wildcard_constraints:
        **_QC_WILDCARD_CONSTRAINTS_NO_BIALLELIC,
    log:
        "logs/{project}/plot_lmiss_histogram_{stage}_{qc_tag}.log",
    params:
        width = lambda wildcards: _plot_param(wildcards.project, "qc_histogram", "width"),
        height = lambda wildcards: _plot_param(wildcards.project, "qc_histogram", "height"),
        dpi = lambda wildcards: _plot_param(wildcards.project, "qc_histogram", "dpi"),
    conda:
        "../envs/r-plot.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    script:
        "../scripts/plot_missingness_histogram.R"