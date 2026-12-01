"""
Rule to generate a manuscript-ready methods.md for each project.

Reads the project config (analyses enabled/disabled, all parameters),
data/mainparams (STRUCTURE BURNIN/NUMREPS), VCF stats and depth summaries
for the filtered, biallelic, and thinned datasets, and workflow/envs/*.yaml
(software versions).

Only sections for enabled analyses are emitted. All parameter values and
software versions are filled in automatically. Best-K values are not
included — they are results and belong in the Results section.

Output: results/{project}/methods.md
"""

def _methods_inputs(wildcards):
    """Stats inputs for the methods report.

    Summarises the all-SNP (filtered), biallelic, and unlinked biallelic (thinned)
    datasets — counts and per-individual missingness for each.
    """
    proj = wildcards.project
    base = f"results/{proj}"
    inputs = {
        "mainparams": "data/mainparams",
        "samples_to_keep": f"{base}/filtered_data/{proj}.samples_after_ind_missing.txt",
        "samples_removed": f"{base}/stats_samples/{proj}.samples_removed.txt",
        "imiss_filter_report": f"{base}/stats_samples/{proj}.imiss_filter_report.tsv",
        "filter_ledger": f"{base}/stats_vcf/{proj}.filter_ledger.tsv",
        # Analysis (unlinked biallelic / thinned) dataset
        "vcf_stats": f"{base}/stats_vcf/thinned/{proj}.biallelic_snps.vcf_stats.txt",
        "imiss_thinned": f"{base}/stats_vcf/thinned/{proj}.biallelic_snps.imiss",
        # All-SNP (filtered) dataset
        "vcf_stats_filtered": f"{base}/stats_vcf/filtered/{proj}.filtered.vcf_stats.txt",
        "imiss_filtered": f"{base}/stats_vcf/filtered/{proj}.filtered.imiss",
        "depth_summary_filtered": f"{base}/stats_vcf/filtered/{proj}.filtered.depth_summary.txt",
        # Biallelic SNP dataset
        "vcf_stats_biallelic": f"{base}/stats_vcf/biallelic/{proj}.biallelic_snps.vcf_stats.txt",
        "imiss_biallelic": f"{base}/stats_vcf/biallelic/{proj}.biallelic_snps.imiss",
        "depth_summary_biallelic": f"{base}/stats_vcf/biallelic/{proj}.biallelic_snps.depth_summary.txt",
    }
    if config["projects"][proj].get("analyses", {}).get("roh", False):
        inputs["snp_density"] = f"{base}/roh/{proj}.snp_density_summary.txt"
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
