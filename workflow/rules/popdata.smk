rule generate_popdata:
    input:
        vcf=rules.subset_vcf_after_relatedness.output.vcf
    output:
        indpopdata="results/{project}/indpopdata.txt"
    params:
        popdata=lambda wildcards: config["projects"][wildcards.project]["parameters"].get("popdata", ""),
        popmap=lambda wildcards: config["projects"][wildcards.project]["parameters"].get("popmap", ""),
        separator=lambda wildcards: config["projects"][wildcards.project]["parameters"].get("popseparator", "-")
    log:
        "logs/{project}/generate_popdata.log"
    benchmark:
        "benchmarks/{project}/generate_popdata.txt"
    conda:
        "../envs/python.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/generate_popdata.py"

rule generate_popdata_all:
    input:
        vcf=rules.subset_vcf.output.vcf
    output:
        indpopdata="results/{project}/indpopdata_all.txt"
    params:
        popdata=lambda wildcards: config["projects"][wildcards.project]["parameters"].get("popdata", ""),
        popmap=lambda wildcards: config["projects"][wildcards.project]["parameters"].get("popmap", ""),
        separator=lambda wildcards: config["projects"][wildcards.project]["parameters"].get("popseparator", "-")
    log:
        "logs/{project}/generate_popdata_all.log"
    benchmark:
        "benchmarks/{project}/generate_popdata_all.txt"
    conda:
        "../envs/python.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/generate_popdata.py"

rule create_population_summary:
    input:
        indpopdata=rules.generate_popdata.output.indpopdata
    output:
        summary="results/{project}/stats_samples/{project}.population_summary.txt"
    log:
        "logs/{project}/create_population_summary.log"
    benchmark:
        "benchmarks/{project}/create_population_summary.txt"
    conda:
        "../envs/python.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/create_population_summary.py"



rule calculate_missing_indv_miss:
    input:
        vcf = rules.filter_missing_vcf.output.vcf
    output:
        imiss = "results/{project}/stats_vcf/thinned/{project}.biallelic_snps_thinned_miss{miss}.imiss",
        lmiss = temporary("results/{project}/stats_vcf/thinned/{project}.biallelic_snps_thinned_miss{miss}.lmiss"),
        individual_depth = temporary("results/{project}/stats_vcf/thinned/{project}.biallelic_snps_thinned_miss{miss}.idepth"),
        site_depth = temporary("results/{project}/stats_vcf/thinned/{project}.biallelic_snps_thinned_miss{miss}.ldepth.mean")
    log:
        "logs/{project}/calculate_missing_indv_miss_{miss}.log"
    params:
        out_prefix = "results/{project}/stats_vcf/thinned/{project}.biallelic_snps_thinned_miss{miss}"
    conda:
        "../envs/bcftools.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    shell:
        "bash workflow/scripts/vcf_qc.sh {input.vcf} {params.out_prefix} &> {log}"
