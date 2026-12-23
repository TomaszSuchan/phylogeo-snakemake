"""
Writes results/{project}/methods.md: a Methods section with the datasets, settings, versions and
references of the enabled analyses.
"""

def _methods_inputs(wildcards):
    base = f"results/{wildcards.project}"
    stats = f"{base}/stats_vcf/{{0}}/{wildcards.project}.{{1}}"
    inputs = {
        "mainparams": "data/mainparams",
        "extraparams": "data/extraparams",
        "samples_removed": f"{base}/stats_samples/{wildcards.project}.samples_removed.txt",
        "vcf_stats": stats.format("analysis", "analysis_snps.vcf_stats.txt"),
        "vcf_stats_filtered": stats.format("filtered", "filtered.vcf_stats.txt"),
        "vcf_stats_biallelic": stats.format("biallelic", "biallelic.vcf_stats.txt"),
        "imiss_thinned": stats.format("analysis", "analysis_snps.imiss"),
        "imiss_filtered": stats.format("filtered", "filtered.imiss"),
        "imiss_biallelic": stats.format("biallelic", "biallelic.imiss"),
        "depth_summary_filtered": stats.format("filtered", "filtered.depth_summary.txt"),
    }
    if config["projects"][wildcards.project].get("analyses", {}).get("roh", False):
        inputs["snp_density"] = f"{base}/roh/{wildcards.project}.snp_density_summary.txt"
    return inputs


rule generate_methods:
    input:
        unpack(_methods_inputs)
    output:
        methods = "results/{project}/methods.md"
    params:
        project    = lambda wildcards: wildcards.project,
        analyses   = lambda wildcards: config["projects"][wildcards.project].get("analyses", {}),
        parameters = lambda wildcards: config["projects"][wildcards.project].get("parameters", {}),
        envs_dir   = "workflow/envs",
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb  = 1000,
        runtime = 5,
    script:
        "../scripts/generate_methods.py"
