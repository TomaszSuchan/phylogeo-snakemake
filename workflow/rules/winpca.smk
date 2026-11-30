# WinPCA — windowed principal component analysis along chromosomes


def _winpca_params(wildcards):
    return config["projects"][wildcards.project]["parameters"].get("winpca", {})


def _winpca_resources(wildcards, key):
    return config["projects"][wildcards.project]["parameters"]["resources"][key]


def _winpca_color_flag(wildcards):
    # Prefer winpca.colors; else parameters.group_colors for winpca.color_by.
    colors = _winpca_params(wildcards).get("colors") or {}
    if not colors:
        color_by = _winpca_params(wildcards).get("color_by", "Region")
        colors = _metadata_group_colors(wildcards.project, color_by) or {}
    if not colors:
        return ""
    parts = [f"{g}:{h.lstrip('#')}" for g, h in colors.items()]
    return '-c "' + ",".join(parts) + '"'


def _winpca_numeric_flag(wildcards):
    wp = _winpca_params(wildcards)
    return "--n" if wp.get("numeric", False) else ""


def _winpca_snp_windows_flag(wildcards):
    return "--x" if _winpca_params(wildcards).get("snp_windows", False) else ""


def _winpca_read_selected_contigs(project):
    ck = checkpoints.winpca_select_contigs.get(project=project).get()
    with open(ck.output.selected_contigs, encoding="utf-8") as handle:
        return [line.strip() for line in handle if line.strip()]


def winpca_plot_aggregate_input(wildcards):
    """Final WinPCA HTML targets after checkpoint contig selection (auto chromosomes)."""
    project = wildcards.project
    contigs = _winpca_read_selected_contigs(project)
    plot_dir = f"results/{project}/winpca"
    paths = []
    for chrom in contigs:
        paths.extend([
            f"{plot_dir}/{project}.{chrom}.pc_1.html",
            f"{plot_dir}/{project}.{chrom}.pc_2.html",
            f"{plot_dir}/{project}.{chrom}.hetp.html",
        ])
    if len(contigs) >= 2:
        paths.extend([
            f"{plot_dir}/genomeplot.pc_1.html",
            f"{plot_dir}/genomeplot.pc_2.html",
            f"{plot_dir}/genomeplot.hetp.html",
        ])
    return paths


def _winpca_genomeplot_inputs(wildcards):
    contigs = _winpca_read_selected_contigs(wildcards.project)
    if len(contigs) < 2:
        return []
    project = wildcards.project
    return [
        f"results/{project}/winpca/{project}.{chrom}.pc_1.tsv.gz"
        for chrom in contigs
    ] + [
        f"results/{project}/winpca/{project}.{chrom}.pc_2.tsv.gz"
        for chrom in contigs
    ] + [
        f"results/{project}/winpca/{project}.{chrom}.hetp.tsv.gz"
        for chrom in contigs
    ]


def _winpca_genomeplot_ids(wildcards):
    contigs = _winpca_read_selected_contigs(wildcards.project)
    project = wildcards.project
    return ",".join(f"{project}.{chrom}" for chrom in contigs)


rule install_winpca:
    """
    Install WinPCA once into the Snakemake conda environment.
    The base env (python only) is small enough for Snakemake to build on the
    login node; the winpca solve itself needs ~4 GB and runs here as a job.
    """
    input:
        env="workflow/envs/winpca.yaml",
    output:
        touch(".snakemake/winpca_installed")
    conda:
        "../envs/winpca.yaml"
    threads: _file_res("default-long", "threads")
    resources:
        mem_mb = _file_res("default-long", "mem_mb"),
        runtime = _file_res("default-long", "runtime")
    shell:
        """
        ls "$CONDA_PREFIX"/conda-meta/winpca-1.3-*.json > /dev/null 2>&1 || conda install -y -p "$CONDA_PREFIX" -c conda-forge -c bioconda winpca=1.3
        winpca --help > /dev/null
        """


checkpoint winpca_select_contigs:
    """
    Summarise SNP density per contig and select chromosome-scale contigs for WinPCA.
    """
    input:
        vcf = rules.select_biallelic_snps.output.biallelic_vcf
    output:
        contig_snps = "results/{project}/winpca/{project}.contig_snps.tsv",
        selected_contigs = "results/{project}/winpca/{project}.selected_contigs.txt",
    log:
        "logs/{project}/winpca_select_contigs.log"
    benchmark:
        "benchmarks/{project}/winpca_select_contigs.txt"
    params:
        min_snps = lambda wildcards: _winpca_params(wildcards).get("min_snps", 1000),
        window_size = lambda wildcards: _winpca_params(wildcards).get("window_size", 1000000),
        snp_windows = lambda wildcards: int(_winpca_params(wildcards).get("snp_windows", False)),
        chromosome_csv = lambda wildcards: ",".join(
            _winpca_params(wildcards).get("chromosomes") or []
        ),
    conda:
        "../envs/bcftools.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _winpca_resources(wildcards, "default")["mem_mb"],
        runtime = lambda wildcards: _winpca_resources(wildcards, "default")["runtime"]
    shell:
        r"""
        exec &> {log}
        bcftools query -f '%CHROM\t%POS\n' {input.vcf} | awk -v OFS='\t' '
        {{
            c = $1; p = $2
            if (!(c in n)) {{ first[c] = p; last[c] = p; n[c] = 0 }}
            n[c]++
            if (p < first[c]) first[c] = p
            if (p > last[c]) last[c] = p
        }}
        END {{
            for (c in n) print c, n[c], first[c], last[c]
        }}' | sort -k1,1 > {output.contig_snps}
        awk -v OFS='\t' -v min_snps={params.min_snps} -v window={params.window_size} \
            -v snpwin={params.snp_windows} -v chromlist="{params.chromosome_csv}" '
        BEGIN {{
            if (chromlist != "") {{
                n = split(chromlist, parts, ",")
                for (i = 1; i <= n; i++) {{
                    c = parts[i]
                    if (c != "") want[c] = 1
                }}
            }}
        }}
        {{
            chrom = $1; ns = $2 + 0; fp = $3 + 0; lp = $4 + 0
            if (length(want) && !(chrom in want)) next
            if (ns < min_snps) next
            if (snpwin) {{
                if (ns < 2 * window) next
            }} else {{
                if (lp - fp < 2 * window) next
            }}
            print chrom
        }}' {output.contig_snps} > {output.selected_contigs}
        """


rule winpca_pca:
    """
    Run WinPCA in sliding windows along one chromosome (full VCF; region restricts analysis).
    """
    input:
        vcf = rules.select_biallelic_snps.output.biallelic_vcf,
        contig_snps = lambda wildcards: checkpoints.winpca_select_contigs.get(
            project=wildcards.project
        ).get().output.contig_snps,
        install = rules.install_winpca.output
    output:
        pc_1 = "results/{project}/winpca/{project}.{chrom}.pc_1.tsv.gz",
        pc_2 = "results/{project}/winpca/{project}.{chrom}.pc_2.tsv.gz",
        hetp = "results/{project}/winpca/{project}.{chrom}.hetp.tsv.gz",
        stat = "results/{project}/winpca/{project}.{chrom}.stat.tsv.gz",
    log:
        "logs/{project}/winpca_pca.{chrom}.log"
    benchmark:
        "benchmarks/{project}/winpca_pca.{chrom}.txt"
    params:
        prefix = lambda wildcards: f"results/{wildcards.project}/winpca/{wildcards.project}.{wildcards.chrom}",
        window_size = lambda wildcards: _winpca_params(wildcards).get("window_size", 1000000),
        increment = lambda wildcards: _winpca_params(wildcards).get("increment", 100000),
        min_maf = lambda wildcards: _winpca_params(wildcards).get("min_maf", 0.01),
        polarize = lambda wildcards: _winpca_params(wildcards).get("polarize", "global"),
        snp_windows = _winpca_snp_windows_flag,
    conda:
        "../envs/winpca.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _winpca_resources(wildcards, "winpca")["mem_mb"],
        runtime = lambda wildcards: _winpca_resources(wildcards, "winpca")["runtime"]
    shell:
        r"""
        exec &> {log}
        region=$(awk -v c="{wildcards.chrom}" '$1 == c {{ print $1 ":" $3 "-" $4; exit }}' {input.contig_snps})
        winpca pca {params.prefix} {input.vcf} "$region" -t {threads} \
            -w {params.window_size} -i {params.increment} -m {params.min_maf} -p {params.polarize} \
            {params.snp_windows}
        """


rule winpca_chromplot:
    """
    Per-chromosome interactive HTML plots of windowed PC scores (plotly; HTML only).
    """
    input:
        pc_1 = rules.winpca_pca.output.pc_1,
        pc_2 = rules.winpca_pca.output.pc_2,
        hetp = rules.winpca_pca.output.hetp,
        contig_snps = lambda wildcards: checkpoints.winpca_select_contigs.get(
            project=wildcards.project
        ).get().output.contig_snps,
        indpopdata = rules.generate_popdata.output.indpopdata,
        install = rules.install_winpca.output
    output:
        pc_1_html = "results/{project}/winpca/{project}.{chrom}.pc_1.html",
        pc_2_html = "results/{project}/winpca/{project}.{chrom}.pc_2.html",
        hetp_html = "results/{project}/winpca/{project}.{chrom}.hetp.html",
    log:
        "logs/{project}/winpca_chromplot.{chrom}.log"
    benchmark:
        "benchmarks/{project}/winpca_chromplot.{chrom}.txt"
    params:
        prefix = lambda wildcards: f"results/{wildcards.project}/winpca/{wildcards.project}.{wildcards.chrom}",
        color_by = lambda wildcards: _winpca_params(wildcards).get("color_by", "Region"),
        color_flag = _winpca_color_flag,
        numeric_flag = _winpca_numeric_flag,
    conda:
        "../envs/winpca.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _winpca_resources(wildcards, "winpca_plot")["mem_mb"],
        runtime = lambda wildcards: _winpca_resources(wildcards, "winpca_plot")["runtime"]
    shell:
        r"""
        exec &> {log}
        region=$(awk -v c="{wildcards.chrom}" '$1 == c {{ print $1 ":" $3 "-" $4; exit }}' {input.contig_snps})
        outdir=$(dirname {params.prefix})
        mkdir -p "$outdir"
        winpca chromplot {params.prefix} "$region" -p 1 -m {input.indpopdata} -g {params.color_by} \
            {params.numeric_flag} {params.color_flag}
        winpca chromplot {params.prefix} "$region" -p 2 -m {input.indpopdata} -g {params.color_by} \
            {params.numeric_flag} {params.color_flag}
        winpca chromplot {params.prefix} "$region" -p het -m {input.indpopdata} -g {params.color_by} \
            {params.numeric_flag} {params.color_flag}
        """


rule winpca_genomeplot:
    """
    Genome-wide HTML plots combining windowed PC scores across selected chromosomes.
    Requires at least two chromosomes (see get_all_targets / aggregate rule).
    """
    input:
        pca_tables = _winpca_genomeplot_inputs,
        indpopdata = rules.generate_popdata.output.indpopdata,
        install = rules.install_winpca.output
    output:
        pc_1_html = "results/{project}/winpca/genomeplot.pc_1.html",
        pc_2_html = "results/{project}/winpca/genomeplot.pc_2.html",
        hetp_html = "results/{project}/winpca/genomeplot.hetp.html",
    log:
        "logs/{project}/winpca_genomeplot.log"
    benchmark:
        "benchmarks/{project}/winpca_genomeplot.txt"
    params:
        run_prefix = lambda wildcards: f"results/{wildcards.project}/winpca/",
        run_ids = _winpca_genomeplot_ids,
        color_by = lambda wildcards: _winpca_params(wildcards).get("color_by", "Region"),
        color_flag = _winpca_color_flag,
        numeric_flag = _winpca_numeric_flag,
    conda:
        "../envs/winpca.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _winpca_resources(wildcards, "winpca_plot")["mem_mb"],
        runtime = lambda wildcards: _winpca_resources(wildcards, "winpca_plot")["runtime"]
    shell:
        r"""
        exec &> {log}
        mkdir -p {params.run_prefix}
        winpca genomeplot {params.run_prefix} {params.run_ids} -p 1 -m {input.indpopdata} -g {params.color_by} \
            {params.numeric_flag} {params.color_flag}
        winpca genomeplot {params.run_prefix} {params.run_ids} -p 2 -m {input.indpopdata} -g {params.color_by} \
            {params.numeric_flag} {params.color_flag}
        winpca genomeplot {params.run_prefix} {params.run_ids} -p het -m {input.indpopdata} -g {params.color_by} \
            {params.numeric_flag} {params.color_flag}
        """


rule winpca_plot_aggregate:
    """
    Aggregate WinPCA plot targets when chromosomes are auto-selected (checkpoint).
    """
    input:
        winpca_plot_aggregate_input
    output:
        touch("results/{project}/winpca/{project}.winpca_plots.done")