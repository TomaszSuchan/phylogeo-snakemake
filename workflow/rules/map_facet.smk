# Facet panels combining per-K ancestry map panel RDS objects (K >= 2).
# patchwork::wrap_plots on pre-rendered grobs; choose-K plots are separate outputs.

_MAP_FACET_METHODS = (
    "structure",
    "faststructure",
    "admixture",
    "dapc",
    "snmf",
    "tess3",
    "alstructure",
)


def _map_facet_plot_params(wildcards, method_label):
    """Layout for multi-K map facet panels (page size follows map_background)."""
    bg = config["projects"][wildcards.project]["parameters"].get("map_background", {})
    facet = config["projects"][wildcards.project]["parameters"].get("map_facet_plot", {})
    return {
        "method_label": method_label,
        "ncol": facet.get("ncol", 2),
        "panel_width": _fig_cm_to_in(bg.get("width"), 25.4),
        "panel_height": _fig_cm_to_in(bg.get("height"), 20.32),
    }


rule plot_ancestry_map_facet:
    input:
        unpack(_ancestry_map_facet_inputs),
    output:
        pdf="results/{project}/{method}/plots/{project}.{method}.map-facet.pdf",
        rds="results/{project}/{method}/plots/{project}.{method}.map-facet.rds",
    wildcard_constraints:
        method="|".join(_MAP_FACET_METHODS),
    params:
        lambda wildcards: _map_facet_plot_params(
            wildcards, _ancestry_vis_method_label(wildcards.method)
        ),
    log:
        "logs/{project}/plot_{method}_map_facet.log",
    conda:
        "../envs/r-plot.yaml",
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"],
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"],
    script:
        "../scripts/plot_structure_map_facet.R"