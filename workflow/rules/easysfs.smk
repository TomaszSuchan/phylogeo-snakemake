"""
Folded site frequency spectra with easySFS (https://github.com/isaacovercast/easySFS).

Prep for Stairway Plot 2. Outputs live under
results/{project}/stairwayplot2/easysfs/{grouping}/.
Config: parameters.stairwayplot2.easysfs.group_by.
SNPs and L come from the same all-sites VCF. Filters set in vcf_filtering reach it: f_missing
always, MAC/MAF only with allsites_polymorphic_filter. MAC/MAF filtering removes rare variants
and distorts the SFS; use it here only to test that effect.
"""


rule easysfs_install:
    input:
        env="workflow/envs/easysfs.yaml",
    output:
        easysfs=".snakemake/easySFS/easySFS.py",
    params:
        url="https://github.com/isaacovercast/easySFS.git",
        clone_dir=".snakemake/easySFS",
        # pinned 2026-11-28
        git_ref="87d29965f26398fea217a0df520127f39a2368d4",
    log:
        "logs/easysfs_install.log"
    conda:
        "../envs/easysfs.yaml"
    localrule: True
    shell:
        r"""
        set -euo pipefail
        # git clone refuses a non-empty target, so drop any earlier clone first.
        rm -rf "{params.clone_dir}"
        git clone "{params.url}" "{params.clone_dir}" > {log} 2>&1
        git -C "{params.clone_dir}" checkout "{params.git_ref}" >> {log} 2>&1
        """


checkpoint easysfs_prepare_samples:
    """Per-population sample lists, easySFS popmaps and --proj values."""
    input:
        indpopdata=rules.generate_popdata.output.indpopdata,
    output:
        samples_dir=directory("results/{project}/stairwayplot2/easysfs/{grouping}/samples"),
        populations="results/{project}/stairwayplot2/easysfs/{grouping}/{project}.easysfs_populations.tsv",
    params:
        mode="column",
        population_column=lambda wildcards: wildcards.grouping,
        min_individuals=lambda wildcards: _stairwayplot2_easysfs_cfg(wildcards.project).get("min_individuals", 10),
        project_to_n_diploids=lambda wildcards: _stairwayplot2_easysfs_cfg(wildcards.project).get("project_to_n_diploids", None),
        max_project_diploids=lambda wildcards: _stairwayplot2_easysfs_cfg(wildcards.project).get("max_project_diploids", 40),
    log:
        "logs/{project}/easysfs_prepare_samples.{grouping}.log"
    benchmark:
        "benchmarks/{project}/easysfs_prepare_samples_{grouping}.txt"
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"],
    script:
        "../scripts/easysfs_prepare_samples.py"


rule easysfs_subset_vcf:
    """Per-population biallelic SNPs."""
    input:
        vcf=allsites_analysis_vcf,
        vcf_index=allsites_analysis_index,
        samples=lambda wildcards: checkpoints.easysfs_prepare_samples.get(
            project=wildcards.project, grouping=wildcards.grouping
        ).get().output.samples_dir,
    output:
        vcf="results/{project}/stairwayplot2/easysfs/{grouping}/vcf/{project}.{stratum}.biallelic.vcf.gz",
        index="results/{project}/stairwayplot2/easysfs/{grouping}/vcf/{project}.{stratum}.biallelic.vcf.gz.csi",
    params:
        samples_file="results/{project}/stairwayplot2/easysfs/{grouping}/samples/{project}.{stratum}.samples.txt",
    log:
        "logs/{project}/easysfs_subset_vcf.{grouping}.{stratum}.log"
    benchmark:
        "benchmarks/{project}/easysfs_subset_vcf_{grouping}_{stratum}.txt"
    conda:
        "../envs/bcftools.yaml"
    threads: 1
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"].get("stairwayplot2", {}).get("mem_mb", 8000),
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"].get("stairwayplot2", {}).get("runtime", 120),
    shell:
        r"""
        set -euo pipefail
        bcftools view \
            -S {params.samples_file} \
            -m2 -M2 -v snps \
            -Oz -o {output.vcf} \
            {input.vcf} > {log} 2>&1
        bcftools index -f {output.vcf} >> {log} 2>&1
        """


rule easysfs_count_L:
    """Total callable sites (variant + invariant) for easySFS --total-length."""
    input:
        vcf=allsites_analysis_vcf,
        vcf_index=allsites_analysis_index,
        samples=lambda wildcards: checkpoints.easysfs_prepare_samples.get(
            project=wildcards.project, grouping=wildcards.grouping
        ).get().output.samples_dir,
    output:
        L="results/{project}/stairwayplot2/easysfs/{grouping}/{project}.{stratum}.L.txt",
    params:
        samples_file="results/{project}/stairwayplot2/easysfs/{grouping}/samples/{project}.{stratum}.samples.txt",
        proj_file="results/{project}/stairwayplot2/easysfs/{grouping}/samples/{project}.{stratum}.proj.txt",
    log:
        "logs/{project}/easysfs_count_L.{grouping}.{stratum}.log"
    benchmark:
        "benchmarks/{project}/easysfs_count_L_{grouping}_{stratum}.txt"
    conda:
        "../envs/bcftools.yaml"
    threads: 1
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"].get("stairwayplot2", {}).get("mem_mb", 8000),
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"].get("stairwayplot2", {}).get("runtime", 120),
    shell:
        r"""
        set -euo pipefail
        bcftools view -S {params.samples_file} -Ou {input.vcf} 2> {log} \
          | bcftools view -i "AN>=$(cat {params.proj_file})" -H 2>> {log} | wc -l > {output.L}
        """


rule easysfs_run:
    """Folded 1D SFS in dadi and fastsimcoal2 format, down-projected to --proj gene copies."""
    input:
        easysfs=rules.easysfs_install.output.easysfs,
        vcf=rules.easysfs_subset_vcf.output.vcf,
        L=rules.easysfs_count_L.output.L,
        samples=lambda wildcards: checkpoints.easysfs_prepare_samples.get(
            project=wildcards.project, grouping=wildcards.grouping
        ).get().output.samples_dir,
    output:
        sfs_dir=directory("results/{project}/stairwayplot2/easysfs/{grouping}/sfs/{project}.{stratum}"),
    params:
        popmap="results/{project}/stairwayplot2/easysfs/{grouping}/samples/{project}.{stratum}.popmap.txt",
        proj_file="results/{project}/stairwayplot2/easysfs/{grouping}/samples/{project}.{stratum}.proj.txt",
    log:
        "logs/{project}/easysfs_run.{grouping}.{stratum}.log"
    benchmark:
        "benchmarks/{project}/easysfs_run_{grouping}_{stratum}.txt"
    conda:
        "../envs/easysfs.yaml"
    threads: 1
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"].get("stairwayplot2", {}).get("mem_mb", 32000),
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"].get("stairwayplot2", {}).get("runtime", 120),
    shell:
        r"""
        set -euo pipefail
        python {input.easysfs} \
            -i {input.vcf} \
            -p {params.popmap} \
            -o {output.sfs_dir} \
            --proj "$(cat {params.proj_file})" \
            --total-length "$(cat {input.L})" \
            -a -f -y \
            > {log} 2>&1
        """
