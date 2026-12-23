def _pca_plot_miss_from_dir(pca_plot_dir):
    prefix = "pcaone_miss"
    if not pca_plot_dir.startswith(prefix):
        return None
    return pca_plot_dir[len(prefix):]


def _pca_plot_pcoa_distance(pca_plot_tag):
    prefix = "PCoA_"
    if not pca_plot_tag.startswith(prefix):
        return None
    return pca_plot_tag[len(prefix):]


def _plot_pca_eigvecs(wildcards):
    d = wildcards.pca_plot_dir
    project = wildcards.project
    if d == "pcaone":
        return rules.pcaone.output.pcaone_eigenvectors2.format(project=project)
    if d == "pcaone_EMU":
        return rules.pcaone_emu.output.pcaone_eigenvectors2.format(project=project)
    if d == "emupca":
        return rules.emu_pca.output.emupca_eigenvectors.format(project=project)
    if d == "PCoA":
        distance = _pca_plot_pcoa_distance(wildcards.pca_plot_tag)
        return rules.pcoa_distance.output.eigvecs.format(project=project, distance=distance)
    miss = _pca_plot_miss_from_dir(d)
    if miss is not None:
        return rules.pcaone_miss.output.eigenvectors2.format(project=project, miss=miss)
    raise ValueError(f"Unknown pca_plot_dir {d!r} for plot_pca eigvecs")


def _plot_pca_eigvals(wildcards):
    d = wildcards.pca_plot_dir
    project = wildcards.project
    if d == "pcaone":
        return rules.pcaone.output.pcaone_eigenvalues.format(project=project)
    if d == "pcaone_EMU":
        return rules.pcaone_emu.output.pcaone_eigenvalues.format(project=project)
    if d == "emupca":
        return rules.emu_pca.output.emupca_eigenvalues.format(project=project)
    if d == "PCoA":
        distance = _pca_plot_pcoa_distance(wildcards.pca_plot_tag)
        return rules.pcoa_distance.output.eigvals.format(project=project, distance=distance)
    miss = _pca_plot_miss_from_dir(d)
    if miss is not None:
        return rules.pcaone_miss.output.eigenvalues.format(project=project, miss=miss)
    raise ValueError(f"Unknown pca_plot_dir {d!r} for plot_pca eigvals")


def _plot_pca_indmiss(wildcards):
    miss = _pca_plot_miss_from_dir(wildcards.pca_plot_dir)
    project = wildcards.project
    if miss is not None:
        return rules.calculate_missing_indv_miss.output.imiss.format(project=project, miss=miss)
    return rules.vcf_qc.output.imiss.format(
        project=project, stage="analysis", qc_tag="analysis_snps"
    )


def _plot_pca_style_plot_type(wildcards):
    if wildcards.pca_style in ("labeled", "missing"):
        return wildcards.pca_style
    return "colored"


def _plot_pca_style_color_by(wildcards):
    if wildcards.pca_style in ("labeled", "missing"):
        return ""
    return wildcards.pca_style


def _plot_pca_style_group_colors(wildcards):
    if wildcards.pca_style in ("labeled", "missing"):
        return None
    return _group_setting(
        "pca_plot",
        wildcards.project, wildcards.pca_style, "colors"
    )


rule plot_pca_single:
    input:
        eigvecs=_plot_pca_eigvecs,
        eigvals=_plot_pca_eigvals,
        indpopdata=rules.generate_popdata.output.indpopdata,
        indmiss=_plot_pca_indmiss,
    output:
        pdf="results/{project}/{pca_plot_dir}/plots/{project}.{pca_plot_tag}-PC{pc1}_PC{pc2}-{pca_style}.pdf",
        rds="results/{project}/{pca_plot_dir}/plots/{project}.{pca_plot_tag}-PC{pc1}_PC{pc2}-{pca_style}.rds",
    wildcard_constraints:
        # Keep ancestry barplot/map facets (e.g. snmf.barplot-facet-vertical) out of PCA rules.
        pca_plot_dir="pcaone|pcaone_EMU|emupca|PCoA|pcaone_miss[^/]*",
    log:
        "logs/{project}/plot_pca_single_{pca_plot_dir}_{pca_plot_tag}_PC{pc1}_PC{pc2}_{pca_style}.log",
    params:
        pc1=lambda wildcards: wildcards.pc1,
        pc2=lambda wildcards: wildcards.pc2,
        color_by=_plot_pca_style_color_by,
        group_colors=_plot_pca_style_group_colors,
        plot_type=_plot_pca_style_plot_type,
        axis_title_size=lambda wildcards: _plot_param(wildcards.project, "pca_plot", "axis_title_size"),
        axis_text_size=lambda wildcards: _plot_param(wildcards.project, "pca_plot", "axis_text_size"),
        point_size=lambda wildcards: _plot_param(wildcards.project, "pca_plot", "point_size"),
        width=lambda wildcards: _plot_param(wildcards.project, "pca_plot", "width"),
        height=lambda wildcards: _plot_param(wildcards.project, "pca_plot", "height"),
        dpi=lambda wildcards: _plot_param(wildcards.project, "pca_plot", "dpi"),
    threads: lambda wildcards: _res(wildcards, "default", "threads")
    resources:
        mem_mb=lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime=lambda wildcards: _res(wildcards, "default", "runtime"),
    group: "plot_pca"
    conda:
        "../envs/r-plot.yaml"
    script:
        "../scripts/plot_pca_single.R"


rule plot_pca_facet:
    input:
        eigvecs=_plot_pca_eigvecs,
        eigvals=_plot_pca_eigvals,
        indpopdata=rules.generate_popdata.output.indpopdata,
        indmiss=_plot_pca_indmiss,
    output:
        pdf="results/{project}/{pca_plot_dir}/plots/{project}.{pca_plot_tag}-facet-{pca_style}.pdf",
        rds="results/{project}/{pca_plot_dir}/plots/{project}.{pca_plot_tag}-facet-{pca_style}.rds",
    wildcard_constraints:
        pca_plot_dir="pcaone|pcaone_EMU|emupca|PCoA|pcaone_miss[^/]*",
    log:
        "logs/{project}/plot_pca_facet_{pca_plot_dir}_{pca_plot_tag}_{pca_style}.log",
    params:
        color_by=_plot_pca_style_color_by,
        group_colors=_plot_pca_style_group_colors,
        pc_max=lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pca_plot", {}).get("pc_max", 2),
        plot_type=_plot_pca_style_plot_type,
        axis_title_size=lambda wildcards: _plot_param(wildcards.project, "pca_plot", "axis_title_size"),
        axis_text_size=lambda wildcards: _plot_param(wildcards.project, "pca_plot", "axis_text_size"),
        point_size=lambda wildcards: _plot_param(wildcards.project, "pca_plot", "point_size"),
        width=lambda wildcards: _plot_param(wildcards.project, "pca_plot", "width"),
        height=lambda wildcards: _plot_param(wildcards.project, "pca_plot", "height"),
        dpi=lambda wildcards: _plot_param(wildcards.project, "pca_plot", "dpi"),
    threads: lambda wildcards: _res(wildcards, "default", "threads")
    resources:
        mem_mb=lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime=lambda wildcards: _res(wildcards, "default", "runtime"),
    group: "plot_pca"
    conda:
        "../envs/r-plot.yaml"
    script:
        "../scripts/plot_pca_facet.R"