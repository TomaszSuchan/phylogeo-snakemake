"""
Tests for gene flow between populations.

f3 and f4 (ADMIXTOOLS 2) for all sets of populations. With fstats.outgroup also D, f4-ratio and
f-branch (Dsuite). All use the biallelic SNPs and a block jackknife with fstats.n_blocks blocks of
equal numbers of SNPs, which allows for linkage.
"""


def _fstats(wildcards):
    return config["projects"][wildcards.project]["parameters"]["fstats"]


rule install_admixtools:
    input:
        env="workflow/envs/admixtools.yaml",
    output:
        touch(".snakemake/admixtools_installed"),
    params:
        ref="8f8459011dbbb088b4c8f466319826f407256845",  # 2026-11-30; the release 2.0.10 does not compile
    log:
        "logs/install_admixtools.log",
    conda:
        "../envs/admixtools.yaml"
    localrule: True
    shell:
        """
        Rscript --vanilla -e 'if (!requireNamespace("admixtools", quietly = TRUE)) remotes::install_git("https://github.com/uqrmaie1/admixtools", ref = "{params.ref}", git = "external", upgrade = "never", dependencies = FALSE, build_vignettes = FALSE); library(admixtools)' &> {log}
        """


rule install_dsuite:
    input:
        env="workflow/envs/dsuite.yaml",
    output:
        ".snakemake/dsuite/Build/Dsuite",
    params:
        ref="a547f99599d763c1760548191ea3f62cc58e8ac3",  # 0.5 r58, 2024-12-19
        folder=".snakemake/dsuite",
    log:
        "logs/install_dsuite.log",
    conda:
        "../envs/dsuite.yaml"
    localrule: True
    shell:
        """
        rm -rf {params.folder}
        git clone https://github.com/millanek/Dsuite {params.folder} &> {log}
        git -C {params.folder} checkout {params.ref} &>> {log}
        make -C {params.folder} CXXFLAGS="-std=c++11 -O2 -I$CONDA_PREFIX/include" \
            LDFLAGS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lz" &>> {log}
        """


rule fstats_populations:
    """Populations with short codes, because the programs do not allow all characters in names."""
    input:
        indpopdata=rules.generate_popdata.output.indpopdata,
    output:
        populations="results/{project}/fstats/{project}.fstats.populations.tsv",
        samples="results/{project}/fstats/{project}.fstats.samples.txt",
    params:
        column=lambda wildcards: _fstats(wildcards)["population_column"],
        outgroup=lambda wildcards: _fstats(wildcards)["outgroup"],
        min_individuals=lambda wildcards: _fstats(wildcards)["min_individuals"],
    log:
        "logs/{project}/fstats_populations.log",
    conda:
        "../envs/python.yaml"
    localrule: True
    script:
        "../scripts/fstats_populations.py"


rule fstats_plink:
    """PLINK files with the population as family. The positions are only the order of the SNPs."""
    input:
        vcf=rules.select_biallelic.output.biallelic_vcf,
        samples=rules.fstats_populations.output.samples,
    output:
        bed="results/{project}/fstats/{project}.fstats.bed",
        bim="results/{project}/fstats/{project}.fstats.bim",
        fam="results/{project}/fstats/{project}.fstats.fam",
    params:
        prefix="results/{project}/fstats/{project}.fstats",
    log:
        "logs/{project}/fstats_plink.log",
    benchmark:
        "benchmarks/{project}/fstats_plink.txt"
    conda:
        "../envs/plink.yaml"
    threads: lambda wildcards: _res(wildcards, "default", "threads")
    resources:
        mem_mb=lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime=lambda wildcards: _res(wildcards, "default", "runtime"),
    shell:
        """
        plink --vcf {input.vcf} --double-id --allow-extra-chr 0 --make-bed --out {params.prefix}.all &> {log}
        awk '{{ print 1, $2, 0, NR, $5, $6 }}' {params.prefix}.all.bim > {output.bim}
        awk 'NR == FNR {{ code[$1] = $2; next }} {{ print ($2 in code ? code[$2] : "xxx"), $2, 0, 0, 0, -9 }}' \
            {input.samples} {params.prefix}.all.fam > {output.fam}
        mv {params.prefix}.all.bed {output.bed}
        rm -f {params.prefix}.all.*
        """


rule fstats_f3_f4:
    input:
        bed=rules.fstats_plink.output.bed,
        bim=rules.fstats_plink.output.bim,
        fam=rules.fstats_plink.output.fam,
        populations=rules.fstats_populations.output.populations,
        install=rules.install_admixtools.output,
    output:
        f3="results/{project}/fstats/{project}.fstats.f3.tsv",
        f4="results/{project}/fstats/{project}.fstats.f4.tsv",
        tree="results/{project}/fstats/{project}.fstats.tree.nwk",
        tree_codes="results/{project}/fstats/{project}.fstats.tree_codes.nwk",
    params:
        n_blocks=lambda wildcards: _fstats(wildcards)["n_blocks"],
        alpha=lambda wildcards: _fstats(wildcards)["alpha"],
        tree=lambda wildcards: _fstats(wildcards)["tree"],
    log:
        "logs/{project}/fstats_f3_f4.log",
    benchmark:
        "benchmarks/{project}/fstats_f3_f4.txt"
    conda:
        "../envs/admixtools.yaml"
    threads: lambda wildcards: _res(wildcards, "fstats", "threads")
    resources:
        mem_mb=lambda wildcards: _res(wildcards, "fstats", "mem_mb"),
        runtime=lambda wildcards: _res(wildcards, "fstats", "runtime"),
    script:
        "../scripts/fstats_f3_f4.R"


rule fstats_dsuite:
    input:
        vcf=rules.select_biallelic.output.biallelic_vcf,
        samples=rules.fstats_populations.output.samples,
        populations=rules.fstats_populations.output.populations,
        tree=rules.fstats_f3_f4.output.tree_codes,
        dsuite=rules.install_dsuite.output,
    output:
        dtrios="results/{project}/fstats/{project}.fstats.dtrios.tsv",
        fbranch="results/{project}/fstats/{project}.fstats.fbranch.tsv",
    params:
        n_blocks=lambda wildcards: _fstats(wildcards)["n_blocks"],
        alpha=lambda wildcards: _fstats(wildcards)["alpha"],
    log:
        "logs/{project}/fstats_dsuite.log",
    benchmark:
        "benchmarks/{project}/fstats_dsuite.txt"
    conda:
        "../envs/dsuite.yaml"
    threads: 1
    resources:
        mem_mb=lambda wildcards: _res(wildcards, "fstats", "mem_mb"),
        runtime=lambda wildcards: _res(wildcards, "fstats", "runtime"),
    script:
        "../scripts/fstats_dsuite.py"


rule plot_fstats:
    """{plot} is f3, f4, dtrios or fbranch."""
    input:
        table="results/{project}/fstats/{project}.fstats.{plot}.tsv",
        populations=rules.fstats_populations.output.populations,
        tree=rules.fstats_f3_f4.output.tree,
    output:
        pdf="results/{project}/fstats/plots/{project}.fstats.{plot}.pdf",
        rds="results/{project}/fstats/plots/{project}.fstats.{plot}.rds",
    wildcard_constraints:
        plot="f3|f4|dtrios|fbranch",
    params:
        alpha=lambda wildcards: _fstats(wildcards)["alpha"],
        width=lambda wildcards: _plot_param(wildcards.project, "fstats.plot", "width"),
        height=lambda wildcards: _plot_param(wildcards.project, "fstats.plot", "height"),
        dpi=lambda wildcards: _plot_param(wildcards.project, "fstats.plot", "dpi"),
        axis_title_size=lambda wildcards: _plot_param(wildcards.project, "fstats.plot", "axis_title_size"),
        axis_text_size=lambda wildcards: _plot_param(wildcards.project, "fstats.plot", "axis_text_size"),
    log:
        "logs/{project}/plot_fstats.{plot}.log",
    conda:
        "../envs/admixtools.yaml"
    threads: 1
    resources:
        mem_mb=lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime=lambda wildcards: _res(wildcards, "default", "runtime"),
    script:
        "../scripts/plot_fstats.R"
