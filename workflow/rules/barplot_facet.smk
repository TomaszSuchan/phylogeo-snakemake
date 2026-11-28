# Facet panels combining per-K ancestry barplot RDS objects (K >= 2).

_BARPLOT_FACET_METHODS = (
    "structure",
    "faststructure",
    "admixture",
    "snmf",
    "tess3",
    "alstructure",
    "construct",
)


def _barplot_facet_plot_params(wildcards, method_label):
    """Layout for multi-K barplot facet panels (single column)."""
    mm = config["projects"][wildcards.project]["parameters"].get("mapmixture", {})
    facet = config["projects"][wildcards.project]["parameters"].get("barplot_facet_plot", {})
    return {
        "method_label": method_label,
        "label_width": _fig_cm_to_in(facet.get("label_width"), 1.016),
        "panel_gap": facet.get("panel_gap", 8),
        "legend_pad": _fig_cm_to_in(facet.get("legend_pad"), 1.016),
        "flip_axis": mm.get("flip_axis", False),
    }


rule plot_ancestry_barplot_facet:
    input:
        unpack(_ancestry_barplot_facet_inputs),
    output:
        pdf="results/{project}/{method}/plots/{project}.{method}.barplot-facet.pdf",
        rds="results/{project}/{method}/plots/{project}.{method}.barplot-facet.rds",
    wildcard_constraints:
        method="|".join(_BARPLOT_FACET_METHODS),
    params:
        lambda wildcards: _barplot_facet_plot_params(
            wildcards, _ancestry_vis_method_label(wildcards.method)
        ),
    log:
        "logs/{project}/plot_{method}_barplot_facet.log",
    conda:
        "../envs/r-plot.yaml",
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"],
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"],
    script:
        "../scripts/plot_structure_barplot_facet.R"


rule plot_ancestry_barplot_facet_vertical:
    input:
        unpack(_ancestry_barplot_facet_inputs),
    output:
        pdf="results/{project}/{method}/plots/{project}.{method}.barplot-facet-vertical.pdf",
        rds="results/{project}/{method}/plots/{project}.{method}.barplot-facet-vertical.rds",
    wildcard_constraints:
        method="|".join(_BARPLOT_FACET_METHODS),
    params:
        lambda wildcards: _barplot_facet_plot_params(
            wildcards, _ancestry_vis_method_label(wildcards.method)
        ),
    log:
        "logs/{project}/plot_{method}_barplot_facet_vertical.log",
    conda:
        "../envs/r-plot.yaml",
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"],
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"],
    script:
        "../scripts/plot_structure_barplot_facet_vertical.R"