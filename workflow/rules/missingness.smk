"""
Rules for calculating and plotting missingness statistics (individual and locus level).
Missingness is calculated for:
1. Original VCF (after user sample subset, before relatedness filtering) - {project}.subset.imiss/lmiss
2. Filtered VCF (before thinning) - {project}.filtered.imiss/lmiss
3. Thinned VCF (after thinning) - {project}.biallelic_snps_thinned.imiss/lmiss

Plots: Histograms for imiss and lmiss (original, filtered and thinned datasets).

Also calculates VCF statistics: chromosomes, RAD fragments, and variants.
"""


def _missing_indv_input(wildcards):
    _qc_assert_tag(wildcards)
    return rules.calculate_missing_indv.output.imiss.format(
        project=wildcards.project,
        stage=wildcards.stage,
        qc_tag=wildcards.qc_tag,
    )


def _missing_loci_input(wildcards):
    _qc_assert_tag(wildcards)
    return rules.calculate_missing_loci.output.lmiss.format(
        project=wildcards.project,
        stage=wildcards.stage,
        qc_tag=wildcards.qc_tag,
    )


rule calculate_missing_indv:
    input:
        vcf = _qc_vcf,
    output:
        imiss = "results/{project}/stats_vcf/{stage}/{project}.{qc_tag}.imiss",
    wildcard_constraints:
        **_QC_WILDCARD_CONSTRAINTS,
    log:
        "logs/{project}/calculate_missing_indv_{stage}_{qc_tag}.log",
    params:
        out_prefix = _qc_out_prefix,
    conda:
        "../envs/vcftools.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    shell:
        """
        vcftools --gzvcf {input.vcf} \
                 --missing-indv \
                 --out {params.out_prefix} &> {log}
        """


rule calculate_missing_loci:
    input:
        vcf = _qc_vcf,
    output:
        lmiss = "results/{project}/stats_vcf/{stage}/{project}.{qc_tag}.lmiss",
    wildcard_constraints:
        **_QC_WILDCARD_CONSTRAINTS_NO_BIALLELIC,
    log:
        "logs/{project}/calculate_missing_loci_{stage}_{qc_tag}.log",
    params:
        out_prefix = _qc_out_prefix,
    conda:
        "../envs/vcftools.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    shell:
        """
        vcftools --gzvcf {input.vcf} \
                 --missing-site \
                 --out {params.out_prefix} &> {log}
        """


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
        width = lambda wildcards: _project_param_inches(wildcards.project, ("qc_histogram", "width"), 25.4),
        height = lambda wildcards: _project_param_inches(wildcards.project, ("qc_histogram", "height"), 15.24),
    conda:
        "../envs/r-plot.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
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
        width = lambda wildcards: _project_param_inches(wildcards.project, ("qc_histogram", "width"), 25.4),
        height = lambda wildcards: _project_param_inches(wildcards.project, ("qc_histogram", "height"), 15.24),
    conda:
        "../envs/r-plot.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/plot_missingness_histogram.R"