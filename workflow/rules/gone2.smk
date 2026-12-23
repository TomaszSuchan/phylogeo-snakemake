"""
GONE2: historical Ne from linkage disequilibrium (https://github.com/esrud/GONE2).
Uses shared per-population VCFs from gone2_currentne2_common prep.
Runs multiple random seeds (-S) and aggregates mean Ne ± SD.

Outputs are scoped by grouping column:
results/{project}/gone2/{grouping}/...
"""


rule gone2_install:
    input:
        env="workflow/envs/gone2.yaml",
    output:
        sentinel=touch(".snakemake/gone2_installed"),
    params:
        install_dir=".snakemake/gone2",
        root=os.getcwd(),
        # pinned 2026-11-28
        git_ref="6ebe4f13d1b4546ac2f64378dcdf2a8a0df389c3",
    log:
        "logs/gone2_install.log"
    conda:
        "../envs/gone2.yaml"
    localrule: True
    shell:
        r"""
        set -euo pipefail
        cd "{params.root}"
        mkdir -p "$(dirname "{log}")" "{params.install_dir}"
        : > "{log}"
        INSTALL_DIR="{params.install_dir}"
        if [ ! -x "$INSTALL_DIR/gone2" ]; then
            rm -rf "$INSTALL_DIR/src"
            git clone https://github.com/esrud/GONE2 "$INSTALL_DIR/src" >> "{log}" 2>&1
            (
                cd "$INSTALL_DIR/src"
                git checkout "{params.git_ref}" >> "{params.root}/{log}" 2>&1
                if [ "$(uname -s)" = "Darwin" ]; then
                    make macos || make gone
                else
                    make gone
                fi
                test -x gone2 || {{ echo "ERROR: gone2 binary was not built" >&2; exit 1; }}
                cp -f gone2 "../gone2"
                chmod +x "../gone2"
            ) >> "{log}" 2>&1
        fi
        touch "{output.sentinel}"
        """


rule gone2_run_seed:
    input:
        install=rules.gone2_install.output.sentinel,
        vcf=rules.gone2_currentne2_common_subset_vcf.output.vcf,
        chrom_filter=rules.gone2_currentne2_common_subset_vcf.output.chrom_filter,
    output:
        ne="results/{project}/gone2/{grouping}/seeds/{project}.{stratum}.seed{seed}_GONE2_Ne",
    # stratum must not contain ".seedN" or greedy matching stacks .seed1.seed1...
    wildcard_constraints:
        stratum=r"(?:(?!\.seed[0-9]+).)+",
    params:
        gone2_bin=".snakemake/gone2/gone2",
        out_stem=lambda wildcards, output: str(output.ne).removesuffix("_GONE2_Ne"),
        recombination_rate=lambda wildcards: config["projects"][wildcards.project]["parameters"]["gone2_currentne2_common"].get("recombination_rate_cM_per_Mb", 2.5),
    log:
        "logs/{project}/gone2_run_seed.{grouping}.{stratum}.seed{seed}.log"
    benchmark:
        "benchmarks/{project}/gone2_run_seed_{grouping}_{stratum}_seed{seed}.txt"
    conda:
        "../envs/gone2.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"].get("gone2", {}).get("threads", config["projects"][wildcards.project]["parameters"]["resources"].get("gone2_currentne2_common", {}).get("threads", config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"])),
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"].get("gone2", {}).get("mem_mb", config["projects"][wildcards.project]["parameters"]["resources"].get("gone2_currentne2_common", {}).get("mem_mb", config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"])),
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"].get("gone2", {}).get("runtime", config["projects"][wildcards.project]["parameters"]["resources"].get("gone2_currentne2_common", {}).get("runtime", config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"])),
    shell:
        """
        mkdir -p "$(dirname {output.ne})"
        {params.gone2_bin} -g 0 -r {params.recombination_rate} -t {threads} \
            -S {wildcards.seed} -o {params.out_stem} {input.vcf} > {log} 2>&1
        """


rule gone2_aggregate_seeds:
    input:
        _gone2_seed_ne_inputs,
    output:
        ne="results/{project}/gone2/{grouping}/{project}.{stratum}_GONE2_Ne",
        summary="results/{project}/gone2/{grouping}/{project}.{stratum}_GONE2_Ne_summary.tsv",
        seeds="results/{project}/gone2/{grouping}/{project}.{stratum}_GONE2_Ne_seeds.tsv",
    wildcard_constraints:
        stratum=r"(?:(?!\.seed[0-9]+).)+",
    log:
        "logs/{project}/gone2_aggregate_seeds.{grouping}.{stratum}.log"
    benchmark:
        "benchmarks/{project}/gone2_aggregate_seeds_{grouping}_{stratum}.txt"
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"],
    script:
        "../scripts/gone2_aggregate_seeds.py"


rule gone2_plot_ne:
    input:
        ne=rules.gone2_aggregate_seeds.output.ne,
        summary=rules.gone2_aggregate_seeds.output.summary,
        seeds=rules.gone2_aggregate_seeds.output.seeds,
    output:
        pdf="results/{project}/gone2/{grouping}/plots/{project}.{stratum}.gone2_ne.pdf",
        rds="results/{project}/gone2/{grouping}/plots/{project}.{stratum}.gone2_ne.rds",
        pdf_linear="results/{project}/gone2/{grouping}/plots/{project}.{stratum}.gone2_ne_linear.pdf",
        rds_linear="results/{project}/gone2/{grouping}/plots/{project}.{stratum}.gone2_ne_linear.rds",
        pdf_xlinear_ylog="results/{project}/gone2/{grouping}/plots/{project}.{stratum}.gone2_ne_xlinear_ylog.pdf",
        rds_xlinear_ylog="results/{project}/gone2/{grouping}/plots/{project}.{stratum}.gone2_ne_xlinear_ylog.rds",
    params:
        width=lambda wildcards: _fig_cm_to_in(config["projects"][wildcards.project]["parameters"]["gone2"].get("plot", {}).get("width"), 20.32),
        height=lambda wildcards: _fig_cm_to_in(config["projects"][wildcards.project]["parameters"]["gone2"].get("plot", {}).get("height"), 12.7),
        show_seed_trajectories=lambda wildcards: config["projects"][wildcards.project]["parameters"]["gone2"].get("plot", {}).get("show_seed_trajectories", True),
    log:
        "logs/{project}/gone2_plot_ne.{grouping}.{stratum}.log"
    benchmark:
        "benchmarks/{project}/gone2_plot_ne_{grouping}_{stratum}.txt"
    conda:
        "../envs/r-plot.yaml"
    threads: 1
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"],
    script:
        "../scripts/plot_gone2_ne.R"


rule gone2_plot_ne_combined:
    input:
        unpack(_gone2_ne_inputs),
        populations=lambda wildcards: checkpoints.gone2_currentne2_common_prepare_samples.get(
            project=wildcards.project, grouping=wildcards.grouping
        ).get().output.populations,
    output:
        pdf="results/{project}/gone2/{grouping}/plots/{project}.gone2_ne_combined.pdf",
        rds="results/{project}/gone2/{grouping}/plots/{project}.gone2_ne_combined.rds",
        pdf_linear="results/{project}/gone2/{grouping}/plots/{project}.gone2_ne_combined_linear.pdf",
        rds_linear="results/{project}/gone2/{grouping}/plots/{project}.gone2_ne_combined_linear.rds",
        pdf_xlinear_ylog="results/{project}/gone2/{grouping}/plots/{project}.gone2_ne_combined_xlinear_ylog.pdf",
        rds_xlinear_ylog="results/{project}/gone2/{grouping}/plots/{project}.gone2_ne_combined_xlinear_ylog.rds",
    params:
        out_dir=lambda wildcards: f"results/{wildcards.project}/gone2/{wildcards.grouping}",
        width=lambda wildcards: _fig_cm_to_in(
            config["projects"][wildcards.project]["parameters"]["gone2"].get("plot", {}).get(
                "combined_width",
                config["projects"][wildcards.project]["parameters"]["gone2"].get("plot", {}).get("width"),
            ),
            25.4,
        ),
        height=lambda wildcards: _fig_cm_to_in(
            config["projects"][wildcards.project]["parameters"]["gone2"].get("plot", {}).get(
                "combined_height",
                config["projects"][wildcards.project]["parameters"]["gone2"].get("plot", {}).get("height"),
            ),
            15.24,
        ),
        legend_title=lambda wildcards: wildcards.grouping,
        group_colors=lambda wildcards: _group_setting(
            "gone2_currentne2_common",
            wildcards.project,
            wildcards.grouping,
            "colors",
        ),
        group_sort_by=lambda wildcards: _group_setting(
            "gone2_currentne2_common",
            wildcards.project,
            wildcards.grouping,
            "sort_by",
        ),
        show_seed_trajectories=lambda wildcards: config["projects"][wildcards.project]["parameters"]["gone2"].get("plot", {}).get(
            "combined_show_seed_trajectories",
            config["projects"][wildcards.project]["parameters"]["gone2"].get("plot", {}).get("show_seed_trajectories", True),
        ),
    log:
        "logs/{project}/gone2_plot_ne_combined.{grouping}.log"
    benchmark:
        "benchmarks/{project}/gone2_plot_ne_combined_{grouping}.txt"
    conda:
        "../envs/r-plot.yaml"
    threads: 1
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"],
    script:
        "../scripts/plot_gone2_ne_combined.R"


rule gone2_collect_summary:
    input:
        unpack(_gone2_summary_inputs),
    output:
        summary="results/{project}/gone2/{grouping}/{project}.gone2_summary.tsv",
    params:
        prep_dir=lambda wildcards: f"results/{wildcards.project}/gone2_currentne2_common/{wildcards.grouping}/vcf",
        out_dir=lambda wildcards: f"results/{wildcards.project}/gone2/{wildcards.grouping}",
    log:
        "logs/{project}/gone2_collect_summary.{grouping}.log"
    benchmark:
        "benchmarks/{project}/gone2_collect_summary_{grouping}.txt"
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"],
    script:
        "../scripts/gone2_collect_summary.py"


rule gone2_per_pop_plots_aggregate:
    """
    Aggregate per-population GONE2 Ne PDFs after prepare_samples checkpoint.
    """
    input:
        _gone2_per_pop_plot_inputs
    output:
        touch("results/{project}/gone2/{grouping}/{project}.gone2_per_pop_plots.done")
