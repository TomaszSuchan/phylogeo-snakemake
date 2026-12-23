def _analysis_snps_source(wildcards):
    """VCF made by the project's thinning_strategy."""
    strategy = config["projects"][wildcards.project]["parameters"]["thinning_strategy"]
    sources = {
        "thinning": rules.thin_vcf.output.vcf,
        "ld_pruning": rules.ld_prune_compress.output.vcf,
        "none": rules.select_biallelic_snps.output.biallelic_vcf,
    }
    if strategy not in sources:
        raise ValueError(f"thinning_strategy must be one of {list(sources)}, got {strategy!r}")
    return sources[strategy]


rule analysis_snps:
    """The final SNP set. It has the same name whatever the thinning_strategy."""
    input:
        vcf = _analysis_snps_source
    output:
        vcf = "results/{project}/filtered_data/{project}.analysis_snps.vcf.gz"
    log:
        "logs/{project}/analysis_snps.log"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    shell:
        "cp {input.vcf} {output.vcf} 2> {log}"


## Rules for exporting data from VCF to other formats
# Rule to convert filtered VCF to PLINK format
# renames chromosomes to "0" for downstream compatibility with "--allow-extra-chr 0"
rule vcf_to_plink:
    input:
        vcf = rules.analysis_snps.output.vcf
    output:
        bed = "results/{project}/filtered_data/{project}.analysis_snps.bed",
        bim = "results/{project}/filtered_data/{project}.analysis_snps.bim",
        fam = "results/{project}/filtered_data/{project}.analysis_snps.fam"
    log:
        "logs/{project}/vcf_to_plink.log"
    benchmark:
        "benchmarks/{project}/vcf_to_plink.txt"
    params:
        output_prefix = lambda wildcards: f"results/{wildcards.project}/filtered_data/{wildcards.project}.analysis_snps"
    conda:
        "../envs/plink.yaml"
    threads: lambda wildcards: _res(wildcards, "default", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    shell:
        """
        plink --vcf {input.vcf} \
              --make-bed \
              --out {params.output_prefix} \
              --allow-extra-chr 0 \
              --double-id &> {log}
        """

# Rule to convert the un-thinned biallelic SNP VCF to PLINK format.
# Used by the genetic-distance analyses (Euclidean/Kosman/avg-squared), which
# do not assume unlinked markers and benefit from the full biallelic SNP set
# rather than the one-SNP-per-locus thinned set. Filtering is whatever
# select_biallelic_snps applied (MAC>1 always; MAF only if maf>0).
rule vcf_to_plink_biallelic:
    input:
        vcf = rules.select_biallelic_snps.output.biallelic_vcf
    output:
        bed = "results/{project}/filtered_data/{project}.biallelic_snps.bed",
        bim = "results/{project}/filtered_data/{project}.biallelic_snps.bim",
        fam = "results/{project}/filtered_data/{project}.biallelic_snps.fam"
    log:
        "logs/{project}/vcf_to_plink_biallelic.log"
    benchmark:
        "benchmarks/{project}/vcf_to_plink_biallelic.txt"
    params:
        output_prefix = lambda wildcards: f"results/{wildcards.project}/filtered_data/{wildcards.project}.biallelic_snps"
    conda:
        "../envs/plink.yaml"
    threads: lambda wildcards: _res(wildcards, "default", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    shell:
        """
        plink --vcf {input.vcf} \
              --make-bed \
              --out {params.output_prefix} \
              --allow-extra-chr 0 \
              --double-id &> {log}
        """

# Rule to convert filtered VCF to STRUCTURE format
rule vcf_to_structure:
    input:
        vcf = rules.analysis_snps.output.vcf
    output:
        str = "results/{project}/filtered_data/{project}.analysis_snps.str"
    log:
        "logs/{project}/vcf_to_structure.log"
    benchmark:
        "benchmarks/{project}/vcf_to_structure.txt"
    conda:
        "../envs/python.yaml"
    threads: lambda wildcards: _res(wildcards, "default", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    shell:
        """
        python workflow/scripts/vcf_to_structure.py \
            --vcf {input.vcf} \
            --out {output.str} &> {log}
        """

## Rules used for generating VCFs with different data thresholds - for checking PCA robustness to missing data
# Rule to filter VCF for missing data threshold
rule filter_missing_vcf:
    input:
        vcf = rules.analysis_snps.output.vcf
    output:
        vcf = "results/{project}/filtered_data/{project}.analysis_snps_miss{miss}.vcf.gz"
    log:
        "logs/{project}/filter_missing_vcf_{miss}.log"
    benchmark:
        "benchmarks/{project}/filter_missing_vcf_{miss}.txt"
    params:
        miss = lambda wildcards: wildcards.miss
    conda:
        "../envs/bcftools.yaml"
    threads: lambda wildcards: _res(wildcards, "default", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    shell:
        """
        bcftools view -i 'F_MISSING<{params.miss}' {input.vcf} -Oz -o {output.vcf} &> {log}
        """

# Rule to convert to PLINK VCFs filtered for missing data threshold
# renames chromosomes to "0" for downstream compatibility with "--allow-extra-chr 0"
rule missing_vcf_to_plink:
    input:
        vcf = rules.filter_missing_vcf.output.vcf
    output:
        bed = "results/{project}/filtered_data/{project}.analysis_snps_miss{miss}.bed",
        bim = "results/{project}/filtered_data/{project}.analysis_snps_miss{miss}.bim",
        fam = "results/{project}/filtered_data/{project}.analysis_snps_miss{miss}.fam"
    log:
        "logs/{project}/missing_vcf_to_plink_{miss}.log"
    benchmark:
        "benchmarks/{project}/missing_vcf_to_plink_{miss}.txt"
    params:
        miss = lambda wildcards: wildcards.miss,
        output_prefix = "results/{project}/filtered_data/{project}.analysis_snps_miss{miss}"
    conda:
        "../envs/plink.yaml"
    threads: lambda wildcards: _res(wildcards, "default", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    shell:
        """
        plink --vcf {input.vcf} \
              --make-bed \
              --out {params.output_prefix} \
              --allow-extra-chr 0 \
              --double-id &> {log}
        """

