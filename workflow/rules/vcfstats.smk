_QC_STAGES_ALL = ("original", "filtered", "thinned", "biallelic")
_QC_STAGES_NO_BIALLELIC = ("original", "filtered", "thinned")

_QC_FILE_TAG = {
    "original": "subset",
    "filtered": "filtered",
    "thinned": "biallelic_snps",
    "biallelic": "biallelic_snps",
}


def _qc_assert_tag(wildcards):
    expected = _QC_FILE_TAG[wildcards.stage]
    if wildcards.qc_tag != expected:
        raise ValueError(
            f"QC stage/qc_tag mismatch: stage={wildcards.stage!r}, qc_tag={wildcards.qc_tag!r}"
        )


def _qc_vcf(wildcards):
    _qc_assert_tag(wildcards)
    stage = wildcards.stage
    if stage == "original":
        return rules.subset_vcf.output.vcf
    if stage == "filtered":
        return rules.subset_vcf_after_relatedness.output.vcf
    if stage == "thinned":
        return get_filtered_vcf_output(wildcards)
    if stage == "biallelic":
        return rules.select_biallelic_snps.output.biallelic_vcf
    raise ValueError(f"Unknown QC stage {stage!r}")


def _qc_out_prefix(wildcards):
    _qc_assert_tag(wildcards)
    project = wildcards.project
    return f"results/{project}/stats_vcf/{wildcards.stage}/{project}.{wildcards.qc_tag}"


def _qc_depth_individual(wildcards):
    _qc_assert_tag(wildcards)
    return rules.calculate_depth_vcf.output.individual_depth.format(
        project=wildcards.project,
        stage=wildcards.stage,
        qc_tag=wildcards.qc_tag,
    )


def _qc_depth_site(wildcards):
    _qc_assert_tag(wildcards)
    return rules.calculate_depth_vcf.output.site_depth.format(
        project=wildcards.project,
        stage=wildcards.stage,
        qc_tag=wildcards.qc_tag,
    )


_QC_WILDCARD_CONSTRAINTS = {
    "stage": "|".join(_QC_STAGES_ALL),
    "qc_tag": "subset|filtered|biallelic_snps",
}

_QC_WILDCARD_CONSTRAINTS_NO_BIALLELIC = {
    "stage": "|".join(_QC_STAGES_NO_BIALLELIC),
    "qc_tag": "subset|filtered|biallelic_snps",
}


# RAD locus length distributions from a reference-mapped ipyrad .loci
# (alignment width + per-sample effective length). Requested only when
# _is_reference_assembly() is true: de novo .loci and region-subset VCFs
# (prefix.vcf with no prefix.loci) are skipped.
rule calculate_loci_length_stats:
    input:
        loci = lambda wildcards: config["projects"][wildcards.project]["ipyrad_prefix"] + ".loci",
        samples = rules.filter_related_individuals.output.samples_to_keep,
    output:
        stats = "results/{project}/stats_vcf/loci/{project}.loci_length_stats.txt",
    log:
        "logs/{project}/calculate_loci_length_stats.log",
    conda:
        "../envs/python.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/calculate_loci_length_stats.py"


rule calculate_stats_vcf:
    input:
        vcf = _qc_vcf,
    output:
        stats = "results/{project}/stats_vcf/{stage}/{project}.{qc_tag}.vcf_stats.txt",
    wildcard_constraints:
        **_QC_WILDCARD_CONSTRAINTS,
    log:
        "logs/{project}/calculate_stats_vcf_{stage}_{qc_tag}.log",
    conda:
        "../envs/python.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/calculate_vcf_stats.py"


rule calculate_depth_vcf:
    input:
        vcf = _qc_vcf,
    output:
        individual_depth = "results/{project}/stats_vcf/{stage}/{project}.{qc_tag}.idepth",
        site_depth = "results/{project}/stats_vcf/{stage}/{project}.{qc_tag}.ldepth.mean",
    wildcard_constraints:
        **_QC_WILDCARD_CONSTRAINTS,
    log:
        "logs/{project}/calculate_depth_vcf_{stage}_{qc_tag}.log",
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
                 --depth \
                 --out {params.out_prefix} > {log} 2>&1
        vcftools --gzvcf {input.vcf} \
                 --site-mean-depth \
                 --out {params.out_prefix} >> {log} 2>&1
        """


rule summarize_depth_vcf:
    input:
        individual_depth = _qc_depth_individual,
        site_depth = _qc_depth_site,
    output:
        summary = "results/{project}/stats_vcf/{stage}/{project}.{qc_tag}.depth_summary.txt",
    wildcard_constraints:
        **_QC_WILDCARD_CONSTRAINTS,
    log:
        "logs/{project}/summarize_depth_vcf_{stage}_{qc_tag}.log",
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/summarize_depth_stats.py"


rule plot_idepth_histogram:
    input:
        idepth = _qc_depth_individual,
    output:
        pdf = "results/{project}/stats_vcf/{stage}/plots/{project}.{qc_tag}.idepth_histogram.pdf",
        rds = "results/{project}/stats_vcf/{stage}/plots/{project}.{qc_tag}.idepth_histogram.rds",
        summary = "results/{project}/stats_vcf/{stage}/{project}.{qc_tag}.idepth_summary.txt",
    wildcard_constraints:
        **_QC_WILDCARD_CONSTRAINTS_NO_BIALLELIC,
    log:
        "logs/{project}/plot_idepth_histogram_{stage}_{qc_tag}.log",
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
        "../scripts/plot_depth_histogram.R"


rule plot_ldepth_histogram:
    input:
        ldepth = _qc_depth_site,
    output:
        pdf = "results/{project}/stats_vcf/{stage}/plots/{project}.{qc_tag}.ldepth_histogram.pdf",
        rds = "results/{project}/stats_vcf/{stage}/plots/{project}.{qc_tag}.ldepth_histogram.rds",
        summary = "results/{project}/stats_vcf/{stage}/{project}.{qc_tag}.ldepth_summary.txt",
    wildcard_constraints:
        **_QC_WILDCARD_CONSTRAINTS_NO_BIALLELIC,
    log:
        "logs/{project}/plot_ldepth_histogram_{stage}_{qc_tag}.log",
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
        "../scripts/plot_depth_histogram.R"


rule chromosome_stats_vcf:
    input:
        vcf = _qc_vcf,
    output:
        stats = "results/{project}/stats_vcf/{stage}/{project}.{qc_tag}.chromosome_stats.txt",
    wildcard_constraints:
        **_QC_WILDCARD_CONSTRAINTS_NO_BIALLELIC,
    log:
        "logs/{project}/chromosome_stats_vcf_{stage}_{qc_tag}.log",
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    shell:
        """
        zgrep -v "^#" {input.vcf} \
        | cut -f1 \
        | sort \
        | uniq -c \
        | awk '{{print $2, $1}}' > {output.stats} 2> {log}
        """