# DAPC (Discriminant Analysis of Principal Components)


def _dapc_params(wildcards):
    return config["projects"][wildcards.project]["parameters"].get("dapc", {})


def _dapc_res(wildcards, key):
    return config["projects"][wildcards.project]["parameters"]["resources"]["dapc"][key]


rule dapc_genotypes:
    """
    Stream the analysis VCF to a shared adegenet genlight RDS (avoids per-K vcfR loads).
    """
    input:
        vcf = lambda wildcards: get_filtered_vcf_output(wildcards)
    output:
        genlight_rds = "results/{project}/dapc/{project}.dapc.genlight.rds"
    params:
        ploidy = lambda wildcards: int(_dapc_params(wildcards).get("ploidy", 2))
    conda:
        "../envs/adegenet.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _dapc_res(wildcards, "mem_mb"),
        runtime = lambda wildcards: _dapc_res(wildcards, "runtime")
    log:
        "logs/{project}/dapc_genotypes.log"
    benchmark:
        "benchmarks/{project}/dapc_genotypes.txt"
    script:
        "../scripts/dapc_genotypes.R"


# DAPC analysis for each K >= 2
rule dapc_analysis:
    input:
        genlight_rds = rules.dapc_genotypes.output.genlight_rds
    wildcard_constraints:
        # K>=2 as decimal strings: [2-9]\d* wrongly rejects 10,11,... (first digit is 1).
        k = r"(?:[2-9]|[1-9]\d+)"
    output:
        results_rds = "results/{project}/dapc/{project}.dapc.K{k}.results.rds",
        cluster_assignments = "results/{project}/dapc/{project}.dapc.K{k}.cluster_assignments.txt",
        membership_probs = "results/{project}/dapc/{project}.dapc.K{k}.membership_probs.txt",
        scatter_plot = "results/{project}/dapc/plots/{project}.dapc.K{k}.scatter.pdf",
        scatter_plot_rds = "results/{project}/dapc/plots/{project}.dapc.K{k}.scatter.rds"
    params:
        k = lambda wildcards: int(wildcards.k),
        n_pca = lambda wildcards: _dapc_params(wildcards).get("n_pca", "retained"),
        n_da = lambda wildcards: _dapc_params(wildcards).get("n_da", "all"),
        criterion = lambda wildcards: _dapc_params(wildcards).get("criterion", "diffNgroup"),
        width = lambda wildcards: _project_param_inches(wildcards.project, ("dapc", "scatter_width"), 20.32),
        height = lambda wildcards: _project_param_inches(wildcards.project, ("dapc", "scatter_height"), 15.24),
    conda:
        "../envs/adegenet.yaml"
    threads: lambda wildcards: _dapc_res(wildcards, "threads")
    resources:
        mem_mb = lambda wildcards: _dapc_res(wildcards, "mem_mb"),
        runtime = lambda wildcards: _dapc_res(wildcards, "runtime")
    log:
        "logs/{project}/dapc.K{k}.log.txt"
    benchmark:
        "benchmarks/{project}/dapc.K{k}.txt"
    script:
        "../scripts/dapc_analysis.R"

# K = 1 has no discriminant axis. Compute the same clustering BIC as the other
# K values (one group: WSS is the total sum of squares) so the criterion plot
# has a no-structure baseline.
rule dapc_bic_k1:
    input:
        genlight_rds = rules.dapc_genotypes.output.genlight_rds
    output:
        bic = "results/{project}/dapc/{project}.dapc.K1.bic.txt"
    params:
        k = 1,
        bic_only = True,
        n_pca = lambda wildcards: _dapc_params(wildcards).get("n_pca", "retained"),
        n_da = lambda wildcards: _dapc_params(wildcards).get("n_da", "all"),
        criterion = lambda wildcards: _dapc_params(wildcards).get("criterion", "diffNgroup"),
    conda:
        "../envs/adegenet.yaml"
    threads: lambda wildcards: _dapc_res(wildcards, "threads")
    resources:
        mem_mb = lambda wildcards: _dapc_res(wildcards, "mem_mb"),
        runtime = lambda wildcards: _dapc_res(wildcards, "runtime")
    log:
        "logs/{project}/dapc.K1.log.txt"
    benchmark:
        "benchmarks/{project}/dapc.K1.txt"
    script:
        "../scripts/dapc_analysis.R"

# Rule to plot BIC values parsed from per-K DAPC logs
rule dapc_bic_plot_from_log:
    input:
        log_files = lambda wildcards: expand(
            "logs/{project}/dapc.K{k}.log.txt",
            project=wildcards.project,
            k=[k for k in config["projects"][wildcards.project]["parameters"]["k_values"] if int(k) >= 2]
        ) + [f"logs/{wildcards.project}/dapc.K1.log.txt"]
    output:
        plot = "results/{project}/dapc/plots/{project}.dapc.criterion_plot.pdf",
        plot_rds = "results/{project}/dapc/plots/{project}.dapc.criterion_plot.rds"
    conda:
        "../envs/r-plot.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    log:
        "logs/{project}/dapc_bic_plot_from_log.log"
    params:
        width = lambda wildcards: _choose_k_plot_param(wildcards, "width", 25.4),
        height = lambda wildcards: _choose_k_plot_param(wildcards, "height", 12.7),
        dpi = lambda wildcards: _choose_k_plot_param(wildcards, "dpi", 300)
    script:
        "../scripts/plot_dapc_bic_from_log.R"

# Rule to plot DAPC results on map with mapmixture (for specific K)
rule mapmixture_dapc:
    input:
        unpack(_dapc_map_inputs),
    output:
        plot = "results/{project}/dapc/plots/{project}.dapc.K{k}.map.pdf",
        plot_rds = "results/{project}/dapc/plots/{project}.dapc.K{k}.map.rds"
    wildcard_constraints:
        k = PLOT_K_WILDCARD_CONSTRAINT
    params:
        lambda wildcards: _mapmixture_map_params(wildcards)
    log:
        "logs/{project}/mapmixture_dapc.K{k}.log"
    conda:
        "../envs/mapmixture.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/plot_dapc_map.R"
