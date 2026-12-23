"""
Rules for evalAdmix - evaluation of admixture analysis results.
evalAdmix evaluates the fit of admixture models by calculating correlation of residuals.
Works with ADMIXTURE, fastStructure, and STRUCTURE outputs.
"""

rule install_evaladmix:
    input:
        env="workflow/envs/evaladmix.yaml",
    output:
        evaladmix=".snakemake/evalAdmix/evalAdmix",
    params:
        url="https://github.com/GenisGE/evalAdmix.git",
        clone_dir=".snakemake/evalAdmix",
        # pinned 2026-11-28
        git_ref="1c1e8826768479f5d417dedf6c1258d400ed57ea",
    log:
        "logs/evaladmix_install.log"
    conda:
        "../envs/evaladmix.yaml"
    localrule: True
    shell:
        r"""
        set -euo pipefail
        # git clone refuses a non-empty target, so drop any earlier clone first.
        rm -rf "{params.clone_dir}"
        git clone "{params.url}" "{params.clone_dir}" > {log} 2>&1
        git -C "{params.clone_dir}" checkout "{params.git_ref}" >> {log} 2>&1
        make -C "{params.clone_dir}" >> {log} 2>&1
        """


_EVALADMIX_METHODS = ("admixture", "faststructure", "structure")


def _evaladmix_qfile(wildcards):
    return _ancestry_raw_q(wildcards.method, wildcards.project, wildcards.k)


rule evaladmix:
    """
    Residual correlations for ADMIXTURE, fastStructure, or STRUCTURE results.

    Uses the corrected estimator (van Waaij et al. 2023), which needs genotypes and Q only.
    evalAdmix still requires -fname to name a file with one row per SNP, but does not use
    its values with this estimator, so a constant file is written for it.
    """
    input:
        bed = rules.vcf_to_plink.output.bed,
        bim = rules.vcf_to_plink.output.bim,
        fam = rules.vcf_to_plink.output.fam,
        evaladmix = rules.install_evaladmix.output.evaladmix,
        qfile = _evaladmix_qfile,
    output:
        corres = "results/{project}/{method}/evaladmix/{project}.{method}.K{k}.corres",
        qfile = temporary("results/{project}/{method}/evaladmix/{project}.{method}.K{k}.Q.tmp"),
        pfile = temporary("results/{project}/{method}/evaladmix/{project}.{method}.K{k}.P.tmp"),
    wildcard_constraints:
        method = "|".join(_EVALADMIX_METHODS),
    log:
        "logs/{project}/evaladmix_{method}.K{k}.log",
    benchmark:
        "benchmarks/{project}/evaladmix_{method}.K{k}.txt",
    params:
        plink_prefix = lambda wildcards, input: input.bed.removesuffix(".bed"),
    conda:
        "../envs/evaladmix.yaml",
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime"),
    shell:
        r"""
        tr -s '\t ' ' ' < {input.qfile} > {output.qfile}
        awk -v k={wildcards.k} '{{for (i = 1; i <= k; i++) printf "0.5%s", (i < k ? " " : "\n")}}' {input.bim} > {output.pfile}
        {input.evaladmix} \
            -plink {params.plink_prefix} \
            -fname {output.pfile} \
            -qname {output.qfile} \
            -method corrected \
            -o {output.corres} > {log} 2>&1
        # evalAdmix exits 0 even when it fails.
        if [ ! -s {output.corres} ]; then
            echo "ERROR: evalAdmix wrote no correlations" >> {log}
            exit 1
        fi
        """

_EVALADMIX_PLOT_LABELS = {
    "admixture": "ADMIXTURE",
    "faststructure": "fastStructure",
    "structure": "STRUCTURE",
}


rule plot_evaladmix:
    """
    Plot evalAdmix correlation matrix for an ancestry method.
    """
    input:
        corres = rules.evaladmix.output.corres,
        qfile = _evaladmix_qfile,
        indpopdata = rules.generate_popdata.output.indpopdata,
        visfuns = "workflow/scripts/visFuns.R",
    output:
        pdf = "results/{project}/{method}/evaladmix/plots/{project}.{method}.K{k}.evaladmix.pdf",
        rds = "results/{project}/{method}/evaladmix/plots/{project}.{method}.K{k}.evaladmix.rds",
    wildcard_constraints:
        method = "|".join(_EVALADMIX_METHODS),
    log:
        "logs/{project}/plot_evaladmix_{method}.K{k}.log",
    benchmark:
        "benchmarks/{project}/plot_evaladmix_{method}.K{k}.txt",
    params:
        method = lambda wildcards: _EVALADMIX_PLOT_LABELS[wildcards.method],
        k = lambda wildcards: wildcards.k,
        width = lambda wildcards: _project_param_inches(wildcards.project, ("evaladmix", "width"), 25.4),
        height = lambda wildcards: _project_param_inches(wildcards.project, ("evaladmix", "height"), 22.86),
    conda:
        "../envs/r-plot.yaml",
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime"),
    script:
        "../scripts/plot_evaladmix.R"
