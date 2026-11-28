# Rules for plotting STRUCTURE, fastStructure, and ADMIXTURE results on maps using mapmixture

_MAPMIXTURE_MAP_METHODS = (
    "structure",
    "faststructure",
    "admixture",
    "tess3",
    "snmf",
    "alstructure",
    "construct",
)

# Install mapmixture once (map rules depend on this to avoid parallel CRAN installs).
rule install_mapmixture:
    output:
        touch(".snakemake/mapmixture_installed")
    conda:
        "../envs/mapmixture.yaml"
    shell:
        """
        Rscript -e 'lib <- .libPaths()[1]; options(repos="https://cloud.r-project.org/"); pkgs <- c("mapmixture", "elevatr", "tidyterra", "ggnewscale"); for (p in pkgs) if (!requireNamespace(p, quietly=TRUE, lib.loc=lib)) install.packages(p, lib=lib); missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE, lib.loc=lib)]; if (length(missing)) stop("Failed to install required R packages: ", paste(missing, collapse=", "))'
        """


rule mapmixture_ancestry:
    """Plot aligned ancestry Q matrices on the shared mapmixture basemap."""
    input:
        unpack(_ancestry_map_inputs),
    output:
        plot="results/{project}/{method}/plots/{project}.{method}.K{k}.map.pdf",
        plot_rds="results/{project}/{method}/plots/{project}.{method}.K{k}.map.rds",
    wildcard_constraints:
        k=PLOT_K_WILDCARD_CONSTRAINT,
        method="|".join(_MAPMIXTURE_MAP_METHODS),
    params:
        lambda wildcards: _mapmixture_map_rule_params(
            wildcards, wildcards.method, wildcards.method
        ),
    log:
        "logs/{project}/mapmixture_{method}.K{k}.log",
    benchmark:
        "benchmarks/{project}/mapmixture_{method}.K{k}.txt",
    conda:
        "../envs/mapmixture.yaml",
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"],
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"],
    script:
        "../scripts/plot_structure_map.R"


# Rule to generate structure barplots from STRUCTURE results
rule barplot_structure:
    input:
        qmatrix = "results/{project}/structure/aligned/{project}.structure.K{k}.Qmatrix.aligned.txt",
        indpopdata = rules.generate_popdata.output.indpopdata,
        install = rules.install_mapmixture.output,
    output:
        barplot = "results/{project}/structure/plots/{project}.structure.K{k}.barplot.pdf",
        barplot_rds = "results/{project}/structure/plots/{project}.structure.K{k}.barplot.rds"
    wildcard_constraints:
        k = PLOT_K_WILDCARD_CONSTRAINT
    params:
        lambda wildcards: _barplot_rule_params(wildcards, "structure", "structure")
    log:
        "logs/{project}/structure_barplot.K{k}.log"
    conda:
        "../envs/mapmixture.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/plot_structure_barplots.R"

# Rule to generate structure barplots from fastStructure results
rule barplot_faststructure:
    input:
        qmatrix = "results/{project}/faststructure/aligned/{project}.faststructure.K{k}.Qmatrix.aligned.txt",
        indpopdata = rules.generate_popdata.output.indpopdata,
        install = rules.install_mapmixture.output,
    output:
        barplot = "results/{project}/faststructure/plots/{project}.faststructure.K{k}.barplot.pdf",
        barplot_rds = "results/{project}/faststructure/plots/{project}.faststructure.K{k}.barplot.rds"
    wildcard_constraints:
        k = PLOT_K_WILDCARD_CONSTRAINT
    params:
        lambda wildcards: _barplot_rule_params(wildcards, "faststructure", "faststructure")
    log:
        "logs/{project}/faststructure_barplot.K{k}.log"
    conda:
        "../envs/mapmixture.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/plot_structure_barplots.R"

# Rule to generate structure barplots from ADMIXTURE results
rule barplot_admixture:
    input:
        qmatrix = "results/{project}/admixture/aligned/{project}.admixture.K{k}.Qmatrix.aligned.txt",
        indpopdata = rules.generate_popdata.output.indpopdata,
        install = rules.install_mapmixture.output,
    output:
        barplot = "results/{project}/admixture/plots/{project}.admixture.K{k}.barplot.pdf",
        barplot_rds = "results/{project}/admixture/plots/{project}.admixture.K{k}.barplot.rds"
    wildcard_constraints:
        k = PLOT_K_WILDCARD_CONSTRAINT
    params:
        lambda wildcards: _barplot_rule_params(wildcards, "admixture", "admixture")
    log:
        "logs/{project}/admixture_barplot.K{k}.log"
    conda:
        "../envs/mapmixture.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/plot_structure_barplots.R"