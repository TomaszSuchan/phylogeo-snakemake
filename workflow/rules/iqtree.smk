rule iqtree:
    input:
        phy=rules.loci_to_alignment.output.phy
    output:
        treefile="results/{project}/iqtree/{project}.iqtree.treefile",
        iqtree="results/{project}/iqtree/{project}.iqtree.iqtree",
        log="results/{project}/iqtree/{project}.iqtree.log"
    benchmark:
        "benchmarks/{project}/iqtree.txt"
    params:
        prefix="results/{project}/iqtree/{project}.iqtree",
        model=lambda wildcards: config["projects"][wildcards.project]["parameters"]["iqtree"].get("model", "MFP"),
        bootstraps=lambda wildcards: config["projects"][wildcards.project]["parameters"]["iqtree"].get("bootstraps", "1000"),
        outgroup=lambda wildcards: (f"-o {config['projects'][wildcards.project]['parameters']['iqtree']['outgroup']}"
                                    if config["projects"][wildcards.project]["parameters"].get("iqtree", {}).get("outgroup")
                                    else "")
    conda:
        "../envs/iqtree.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["iqtree"]["threads"]
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["iqtree"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["iqtree"]["runtime"]
    shell:
        """
        iqtree -s {input.phy} -m {params.model} -B {params.bootstraps} \
               {params.outgroup} -T {threads} -pre {params.prefix}
        """

rule iqtree_robust:
    input:
        phy=rules.loci_to_alignment.output.phy
    output:
        treefile="results/{project}/iqtree_robust/{project}.iqtree_robust.treefile",
        iqtree="results/{project}/iqtree_robust/{project}.iqtree_robust.iqtree",
        log="results/{project}/iqtree_robust/{project}.iqtree_robust.log"
    benchmark:
        "benchmarks/{project}/iqtree_robust.txt"
    params:
        prefix="results/{project}/iqtree_robust/{project}.iqtree_robust",
        model=lambda wildcards: config["projects"][wildcards.project]["parameters"]["iqtree"].get("model", "MFP"),
        robust_phy=lambda wildcards: config['projects'][wildcards.project]["parameters"]["iqtree"].get("robust-phy", "0.95"),
        bootstraps=lambda wildcards: config["projects"][wildcards.project]["parameters"]["iqtree"].get("bootstraps", "1000"),
        outgroup=lambda wildcards: (f"-o {config['projects'][wildcards.project]['parameters']['iqtree']['outgroup']}"
                                    if config["projects"][wildcards.project]["parameters"].get("iqtree", {}).get("outgroup")
                                    else "")
    conda:
        "../envs/iqtree.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["iqtree"]["threads"]
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["iqtree"]["mem_mb"],
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["iqtree"]["runtime"]
    shell:
        """
        iqtree -s {input.phy} -m {params.model} -B {params.bootstraps} \
               {params.outgroup} -T {threads} -pre {params.prefix} --robust-phy {params.robust_phy}
        """

_IQTREE_PLOT_TAGS_STANDARD = ("iqtree", "iqtree_trimal")
_IQTREE_PLOT_TAGS_ROBUST = ("iqtree_robust", "iqtree_trimal_robust")

_IQTREE_PLOT_BENCHMARK = {
    "iqtree": "plot_tree.txt",
    "iqtree_robust": "plot_tree_robust.txt",
    "iqtree_trimal": "iqtree_trimal_plot.txt",
    "iqtree_trimal_robust": "iqtree_trimal_robust_plot.txt",
}


def _iqtree_plot_treefile_standard(wildcards):
    project = wildcards.project
    tag = wildcards.iqtree_plot_tag
    if tag == "iqtree":
        return rules.iqtree.output.treefile.format(project=project)
    if tag == "iqtree_trimal":
        return rules.iqtree_trimal.output.treefile.format(project=project)
    raise ValueError(f"Unknown standard iqtree plot tag {tag!r}")


def _iqtree_plot_treefile_robust(wildcards):
    project = wildcards.project
    tag = wildcards.iqtree_plot_tag
    if tag == "iqtree_robust":
        return rules.iqtree_robust.output.treefile.format(project=project)
    if tag == "iqtree_trimal_robust":
        return rules.iqtree_trimal_robust.output.treefile.format(project=project)
    raise ValueError(f"Unknown robust iqtree plot tag {tag!r}")


rule plot_tree:
    input:
        treefile=_iqtree_plot_treefile_standard,
    output:
        unrooted_pdf="results/{project}/{iqtree_plot_tag}/plots/{project}.tree_plot.unrooted.pdf",
        unrooted_rds="results/{project}/{iqtree_plot_tag}/plots/{project}.tree_plot.unrooted.rds",
        rooted_pdf="results/{project}/{iqtree_plot_tag}/plots/{project}.tree_plot.rooted.pdf",
        rooted_rds="results/{project}/{iqtree_plot_tag}/plots/{project}.tree_plot.rooted.rds",
        unrooted_tree="results/{project}/{iqtree_plot_tag}/{project}.iqtree.unrooted.treefile",
        rooted_tree="results/{project}/{iqtree_plot_tag}/{project}.iqtree.rooted.treefile",
    wildcard_constraints:
        iqtree_plot_tag="|".join(_IQTREE_PLOT_TAGS_STANDARD),
    log:
        "logs/{project}/plot_tree_{iqtree_plot_tag}.log",
    benchmark:
        "benchmarks/{project}/{iqtree_plot_tag}_plot.txt",
    params:
        support_threshold=lambda wildcards: config["projects"][wildcards.project]["parameters"]["iqtree"].get("support_threshold", 70),
        outgroup=lambda wildcards: config["projects"][wildcards.project]["parameters"]["iqtree"].get("outgroup", ""),
    conda:
        "../envs/r-ggtree.yaml",
    threads: 1,
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"].get("default", {}).get("mem_mb", 8000),
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"].get("default", {}).get("runtime", 10),
    script:
        "../scripts/plot_tree.R"


rule plot_tree_robust:
    input:
        treefile=_iqtree_plot_treefile_robust,
    output:
        unrooted_pdf="results/{project}/{iqtree_plot_tag}/plots/{project}.tree_plot.unrooted.pdf",
        unrooted_rds="results/{project}/{iqtree_plot_tag}/plots/{project}.tree_plot.unrooted.rds",
        rooted_pdf="results/{project}/{iqtree_plot_tag}/plots/{project}.tree_plot.rooted.pdf",
        rooted_rds="results/{project}/{iqtree_plot_tag}/plots/{project}.tree_plot.rooted.rds",
        unrooted_tree="results/{project}/{iqtree_plot_tag}/{project}.iqtree_robust.unrooted.treefile",
        rooted_tree="results/{project}/{iqtree_plot_tag}/{project}.iqtree_robust.rooted.treefile",
    wildcard_constraints:
        iqtree_plot_tag="|".join(_IQTREE_PLOT_TAGS_ROBUST),
    log:
        "logs/{project}/plot_tree_{iqtree_plot_tag}.log",
    benchmark:
        "benchmarks/{project}/{iqtree_plot_tag}_plot.txt",
    params:
        support_threshold=lambda wildcards: config["projects"][wildcards.project]["parameters"]["iqtree"].get("support_threshold", 70),
        outgroup=lambda wildcards: config["projects"][wildcards.project]["parameters"]["iqtree"].get("outgroup", ""),
    conda:
        "../envs/r-ggtree.yaml",
    threads: 1,
    resources:
        mem_mb=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"].get("default", {}).get("mem_mb", 8000),
        runtime=lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"].get("default", {}).get("runtime", 10),
    script:
        "../scripts/plot_tree.R"
