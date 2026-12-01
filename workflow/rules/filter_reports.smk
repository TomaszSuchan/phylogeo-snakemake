# Filter ledger and Tier-2 diagnostics (within-pop missingness, ploidy check).


rule write_filter_ledger:
    input:
        samples_relatedness=rules.filter_related_individuals.output.samples_to_keep,
        samples_imiss=rules.filter_individuals_by_missingness.output.samples,
        samples_removed=rules.compile_samples_removed.output.samples_removed,
        vcf_subset=rules.subset_vcf.output.vcf,
        vcf_filtered=rules.subset_vcf_after_relatedness.output.vcf,
        vcf_biallelic=rules.select_biallelic_snps.output.biallelic_vcf,
        vcf_analysis=lambda wildcards: get_filtered_vcf_output(wildcards),
    output:
        ledger="results/{project}/stats_vcf/{project}.filter_ledger.tsv",
    log:
        "logs/{project}/write_filter_ledger.log",
    params:
        project=lambda wildcards: wildcards.project,
        max_ind_missing=lambda wildcards: _vcf_filtering(wildcards).get("max_ind_missing", 1.0),
        f_missing=lambda wildcards: _vcf_filtering(wildcards).get("f_missing", 1.0),
        mac=lambda wildcards: _vcf_filtering(wildcards).get("mac", 1),
        maf=lambda wildcards: _vcf_filtering(wildcards).get("maf", 0.0),
        thinning_strategy=get_thinning_strategy,
        biallelic_expr=biallelic_snp_include_expr,
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=4000,
        runtime=30,
    shell:
        """
        python workflow/scripts/write_filter_ledger.py \
            --project {params.project} \
            --out {output.ledger} \
            --samples-relatedness {input.samples_relatedness} \
            --samples-imiss {input.samples_imiss} \
            --samples-removed {input.samples_removed} \
            --vcf-subset {input.vcf_subset} \
            --vcf-filtered {input.vcf_filtered} \
            --vcf-biallelic {input.vcf_biallelic} \
            --vcf-analysis {input.vcf_analysis} \
            --max-ind-missing {params.max_ind_missing} \
            --f-missing {params.f_missing} \
            --mac {params.mac} \
            --maf {params.maf} \
            --thinning-strategy {params.thinning_strategy} \
            --biallelic-expr '{params.biallelic_expr}' &> {log}
        """


rule within_pop_missingness_report:
    input:
        imiss="results/{project}/stats_vcf/filtered/{project}.filtered.imiss",
        indpopdata=rules.generate_popdata.output.indpopdata,
    output:
        tsv="results/{project}/stats_vcf/{project}.within_pop_missingness.tsv",
    log:
        "logs/{project}/within_pop_missingness_report.log",
    params:
        group_by=lambda wildcards: (
            config["projects"][wildcards.project]["parameters"]
            .get("relatedness_filtering", {})
            .get("group_by", ["Site"])[0]
            if config["projects"][wildcards.project]["parameters"]
            .get("relatedness_filtering", {})
            .get("group_by")
            else "Site"
        ),
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=4000,
        runtime=30,
    shell:
        """
        python workflow/scripts/within_pop_missingness_report.py \
            --imiss {input.imiss} \
            --indpopdata {input.indpopdata} \
            --group-by {params.group_by} \
            --out {output.tsv} &> {log}
        """


def _ploidy_report_args(wildcards):
    params = config["projects"][wildcards.project]["parameters"]
    args = []
    snmf_p = params.get("snmf", {}).get("ploidy")
    dapc_p = params.get("dapc", {}).get("ploidy")
    if snmf_p is not None:
        args.append(f"--snmf-ploidy {int(snmf_p)}")
    if dapc_p is not None:
        args.append(f"--dapc-ploidy {int(dapc_p)}")
    return " ".join(args)


rule ploidy_validation_report:
    input:
        vcf=lambda wildcards: get_filtered_vcf_output(wildcards),
    output:
        tsv="results/{project}/stats_vcf/{project}.ploidy_validation.tsv",
    log:
        "logs/{project}/ploidy_validation_report.log",
    params:
        extra=_ploidy_report_args,
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=4000,
        runtime=60,
    shell:
        """
        python workflow/scripts/ploidy_validation_report.py \
            --vcf {input.vcf} \
            --out {output.tsv} \
            {params.extra} &> {log}
        """
