rule prepare_invariant_vcf:
    """
    Merge invariant + polymorphic rows in .loci order. Template must be the original ipyrad
    VCF (same row order as .loci); sorted raw_sorted.vcf.gz would mismatch template checks.
    """
    input:
        loci = lambda wildcards: config["projects"][wildcards.project]["ipyrad_prefix"] + ".loci",
        template_vcf = lambda wildcards: ipyrad_original_vcf(wildcards),
        # Post-relatedness and post-individual-missingness keep list
        samples_file = rules.filter_individuals_by_missingness.output.samples,
        script = "workflow/scripts/extract-invariant-vcf/extract_invariant_vcf.py"
    output:
        allsites_vcf = temporary("results/{project}/filtered_data/{project}.allsites.vcf")
    log:
        "logs/{project}/prepare_invariant_vcf.log"
    benchmark:
        "benchmarks/{project}/prepare_invariant_vcf.txt"
    conda:
        "../envs/python.yaml"
    threads: lambda wildcards: _res(wildcards, "prepare_invariant_vcf", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "prepare_invariant_vcf", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "prepare_invariant_vcf", "runtime")
    shell:
        """
        python {input.script} {input.loci} -o {output.allsites_vcf} --samples-file {input.samples_file} --template-vcf {input.template_vcf} &> {log}
        """

rule prepare_invariant_vcf_gz:
    input:
        vcf = rules.prepare_invariant_vcf.output.allsites_vcf
    output:
        vcf = "results/{project}/filtered_data/{project}.allsites.vcf.gz"
    log:
        "logs/{project}/prepare_invariant_vcf_gz.log"
    benchmark:
        "benchmarks/{project}/prepare_invariant_vcf_gz.txt"
    conda:
        "../envs/vcftools.yaml"
    threads: lambda wildcards: _res(wildcards, "default-long", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default-long", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default-long", "runtime")
    shell:
        """
        vcf-sort {input.vcf} 2> {log} | bgzip -c > {output.vcf}
        """

def _allsites_f_missing(wildcards):
    return float(_vcf_filtering(wildcards).get("f_missing", 1.0))


def _allsites_polymorphic_filter(wildcards):
    return bool(_vcf_filtering(wildcards).get("allsites_polymorphic_filter", False))


def _allsites_filter_expr(wildcards):
    """bcftools expression for rows to keep: f_missing on all rows, MAC/MAF on variable sites only.

    A site can also be invariant because the samples that varied were removed.
    """
    parts = []
    if _allsites_f_missing(wildcards) < 1:
        parts.append(f"F_MISSING <= {_allsites_f_missing(wildcards)}")
    if _allsites_polymorphic_filter(wildcards):
        parts.append(
            "(INFO/INVARIANT=1 || SUM(INFO/AC)=0 || MAX(INFO/AC)=INFO/AN || "
            f"({allele_count_expr(wildcards)}))"
        )
    return " && ".join(parts)


def allsites_analysis_vcf(wildcards):
    """All-sites VCF read by pixy, genome scan and Stairway Plot 2."""
    suffix = ".filtered" if _allsites_filter_expr(wildcards) else ""
    return f"results/{wildcards.project}/filtered_data/{wildcards.project}.allsites{suffix}.vcf.gz"


def allsites_analysis_index(wildcards):
    return allsites_analysis_vcf(wildcards) + ".csi"


rule index_allsites_vcf:
    input:
        vcf = "results/{project}/filtered_data/{project}.{allsites}.vcf.gz"
    output:
        index = "results/{project}/filtered_data/{project}.{allsites}.vcf.gz.csi"
    wildcard_constraints:
        allsites = r"allsites(\.filtered)?"
    log:
        "logs/{project}/index_{allsites}_vcf.log"
    benchmark:
        "benchmarks/{project}/index_{allsites}_vcf.txt"
    conda:
        "../envs/bcftools.yaml"
    threads: lambda wildcards: _res(wildcards, "default-long", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default-long", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default-long", "runtime")
    shell:
        """
        bcftools index -f {input.vcf} &> {log}
        """


rule filter_allsites_vcf:
    """Apply vcf_filtering to the all-sites VCF. Scheduled only when a filter is set."""
    input:
        vcf = rules.prepare_invariant_vcf_gz.output.vcf,
    output:
        vcf = "results/{project}/filtered_data/{project}.allsites.filtered.vcf.gz"
    log:
        "logs/{project}/filter_allsites_vcf.log"
    benchmark:
        "benchmarks/{project}/filter_allsites_vcf.txt"
    params:
        expr = _allsites_filter_expr,
    conda:
        "../envs/bcftools.yaml"
    threads: lambda wildcards: _res(wildcards, "default-long", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default-long", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default-long", "runtime")
    shell:
        """
        bcftools +fill-tags {input.vcf} -Ou -- -t NS,AC,AN,AF 2> {log} | \
        bcftools view -i '{params.expr}' -Oz -o {output.vcf} - >> {log} 2>&1
        """


rule generate_pixy_popmap:
    """
    Create a pixy popmap from indpopdata, using a configurable grouping column.
    """
    input:
        indpopdata = rules.generate_popdata.output.indpopdata
    output:
        popmap = "results/{project}/pixy/{project}.{grouping}.pixy_popmap.txt"
    params:
        group_by = lambda wildcards: wildcards.grouping
    log:
        "logs/{project}/generate_pixy_popmap.{grouping}.log"
    benchmark:
        "benchmarks/{project}/generate_pixy_popmap.{grouping}.txt"
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    script:
        "../scripts/generate_pixy_popmap_from_indpopdata.py"

def _pixy_multiallelic(wildcards):
    """Option for sites with more than two alleles, also used by the genome scan."""
    pixy = config["projects"][wildcards.project]["parameters"]["pixy"]
    return "--include_multiallelic_snps" if pixy["include_multiallelic_snps"] else ""


_PIXY_DIVERSITY_STATS = ("pi", "watterson_theta", "tajima_d")


# Windows are read in 5 Mb chunks: pixy starts tabix for every chunk, so its default of
# 100 kb is many times slower on RAD data and gives the same results.
rule pixy_diversity:
    """Pi, Watterson's theta and Tajima's D from one pass over the all-sites VCF."""
    input:
        vcf = allsites_analysis_vcf,
        vcf_index = allsites_analysis_index,
        popmap = rules.generate_pixy_popmap.output.popmap
    output:
        expand("results/{{project}}/pixy/{{project}}.{{grouping}}.pixy_{stat}.txt", stat=_PIXY_DIVERSITY_STATS)
    log:
        "logs/{project}/pixy_diversity.{grouping}.log"
    benchmark:
        "benchmarks/{project}/pixy_diversity.{grouping}.txt"
    params:
        stats = " ".join(_PIXY_DIVERSITY_STATS),
        window_size = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pixy", {}).get("window_size", 10000),
        multiallelic = _pixy_multiallelic,
        output_folder = "results/{project}/pixy/",
        output_prefix = "{project}.{grouping}.pixy",
    conda:
        "../envs/pixy.yaml"
    threads: lambda wildcards: _res(wildcards, "pixy", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "pixy", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "pixy", "runtime")
    shell:
        """
        pixy --stats {params.stats} --tajima_components --vcf {input.vcf} --populations {input.popmap} \
             --n_cores {threads} --window_size {params.window_size} --chunk_size 5000000 {params.multiallelic} \
             --output_folder {params.output_folder} --output_prefix {params.output_prefix} &> {log}
        """


rule pixy_fst:
    input:
        vcf = allsites_analysis_vcf,
        vcf_index = allsites_analysis_index,
        popmap = rules.generate_pixy_popmap.output.popmap
    output:
        fst = "results/{project}/pixy/{project}.{grouping}.pixy_{fst_type}_fst.txt"
    log:
        "logs/{project}/pixy_fst.{grouping}.{fst_type}.log"
    benchmark:
        "benchmarks/{project}/pixy_fst.{grouping}.{fst_type}.txt"
    params:
        window_size = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pixy", {}).get("window_size", 10000),
        multiallelic = _pixy_multiallelic,
        output_folder = "results/{project}/pixy/",
        output_prefix = "{project}.{grouping}.pixy_{fst_type}"
    conda:
        "../envs/pixy.yaml"
    threads: lambda wildcards: _res(wildcards, "pixy", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "pixy", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "pixy", "runtime")
    wildcard_constraints:
        fst_type = "wc|hudson"
    shell:
        """
        case "{wildcards.fst_type}" in
            wc)
                header=$(printf 'pop1\tpop2\tchromosome\twindow_pos_1\twindow_pos_2\tavg_wc_fst\tno_snps\twc_fst_a\twc_fst_b\twc_fst_c')
                ;;
            hudson)
                header=$(printf 'pop1\tpop2\tchromosome\twindow_pos_1\twindow_pos_2\tavg_hudson_fst\tno_snps\thudson_fst_num\thudson_fst_den')
                ;;
            *)
                echo "Unsupported fst_type {wildcards.fst_type}. Pixy supports wc and hudson." >> {log}
                exit 1
                ;;
        esac
        n_pops=$(awk -F'\t' 'NF>=2 && $2!="" {{if (!($2 in p)) n++; p[$2]=1}} END {{print n+0}}' {input.popmap})
        if [ "$n_pops" -lt 2 ]; then
            echo "Skipping pixy fst ({wildcards.fst_type}) for grouping {wildcards.grouping}: only $n_pops population(s) (fst requires >= 2)" >> {log}
            printf '%s\n' "$header" > {output.fst}
        else
            pixy --stats fst --fst_type {wildcards.fst_type} --fst_components \
                 --vcf {input.vcf} --populations {input.popmap} \
                 --n_cores {threads} --window_size {params.window_size} --chunk_size 5000000 {params.multiallelic} \
                 --output_folder {params.output_folder} --output_prefix {params.output_prefix} &> {log}
        fi
        """


rule pixy_dxy:
    input:
        vcf = allsites_analysis_vcf,
        vcf_index = allsites_analysis_index,
        popmap = rules.generate_pixy_popmap.output.popmap
    output:
        dxy = "results/{project}/pixy/{project}.{grouping}.pixy_dxy.txt"
    log:
        "logs/{project}/pixy_dxy.{grouping}.log"
    benchmark:
        "benchmarks/{project}/pixy_dxy.{grouping}.txt"
    params:
        window_size = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pixy", {}).get("window_size", 10000),
        multiallelic = _pixy_multiallelic,
        output_folder = "results/{project}/pixy/",
        output_prefix = "{project}.{grouping}.pixy"
    conda:
        "../envs/pixy.yaml"
    threads: lambda wildcards: _res(wildcards, "pixy", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "pixy", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "pixy", "runtime")
    shell:
        """
        n_pops=$(awk -F'\t' 'NF>=2 && $2!="" {{if (!($2 in p)) n++; p[$2]=1}} END {{print n+0}}' {input.popmap})
        if [ "$n_pops" -lt 2 ]; then
            echo "Skipping pixy dxy for grouping {wildcards.grouping}: only $n_pops population(s) (dxy requires >= 2)" >> {log}
            printf 'pop1\tpop2\tchromosome\twindow_pos_1\twindow_pos_2\tavg_dxy\tno_sites\n' > {output.dxy}
        else
            pixy --stats dxy --vcf {input.vcf} --populations {input.popmap} \
                 --n_cores {threads} --window_size {params.window_size} --chunk_size 5000000 {params.multiallelic} \
                 --output_folder {params.output_folder} --output_prefix {params.output_prefix} &> {log}
        fi
        """


rule pixy_stat_summary:
    input:
        stat_table = "results/{project}/pixy/{project}.{grouping}.pixy_{stat}.txt",
    output:
        summary = "results/{project}/pixy/{project}.{grouping}.pixy_{stat}-summary.txt",
    wildcard_constraints:
        stat = "|".join(_PIXY_DIVERSITY_STATS),
    log:
        "logs/{project}/pixy_{stat}_summary.{grouping}.log",
    benchmark:
        "benchmarks/{project}/pixy_{stat}_summary.{grouping}.txt",
    params:
        stat = lambda wildcards: wildcards.stat,
        bootstrap_replicates = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pixy", {}).get("bootstrap_replicates", 1000)
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "pixy_summary", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "pixy_summary", "runtime")
    script:
        "../scripts/pixy_summary.py"


rule pixy_fst_summary:
    input:
        fst = rules.pixy_fst.output.fst
    output:
        fst = "results/{project}/pixy/{project}.{grouping}.pixy_{fst_type}_fst-summary.txt"
    log:
        "logs/{project}/pixy_fst_summary.{grouping}.{fst_type}.log"
    benchmark:
        "benchmarks/{project}/pixy_fst_summary.{grouping}.{fst_type}.txt"
    wildcard_constraints:
        fst_type = "wc|hudson"
    params:
        stat = "fst",
        bootstrap_replicates = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pixy", {}).get("bootstrap_replicates", 1000)
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "pixy_summary", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "pixy_summary", "runtime")
    script:
        "../scripts/pixy_summary.py"


rule pixy_dxy_summary:
    input:
        dxy = rules.pixy_dxy.output.dxy
    output:
        dxy = "results/{project}/pixy/{project}.{grouping}.pixy_dxy-summary.txt"
    log:
        "logs/{project}/pixy_dxy_summary.{grouping}.log"
    benchmark:
        "benchmarks/{project}/pixy_dxy_summary.{grouping}.txt"
    params:
        stat = "dxy",
        bootstrap_replicates = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pixy", {}).get("bootstrap_replicates", 1000)
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "pixy_summary", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "pixy_summary", "runtime")
    script:
        "../scripts/pixy_summary.py"


# Rule to plot FST heatmap with dendrogram
rule plot_pixy_fst_heatmap:
    input:
        fst_summary = rules.pixy_fst_summary.output.fst
    output:
        pdf = "results/{project}/pixy/plots/{project}.{grouping}.pixy_{fst_type}_fst_heatmap.pdf",
        rds = "results/{project}/pixy/plots/{project}.{grouping}.pixy_{fst_type}_fst_heatmap.rds"
    params:
        width = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "width"),
        height = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "height"),
        axis_title_size = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "axis_title_size"),
        axis_text_size = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "axis_text_size"),
        fst_type = lambda wildcards: wildcards.fst_type,
    log:
        "logs/{project}/plot_pixy_fst_heatmap.{grouping}.{fst_type}.log"
    benchmark:
        "benchmarks/{project}/plot_pixy_fst_heatmap.{grouping}.{fst_type}.txt"
    wildcard_constraints:
        fst_type = "wc|hudson"
    conda:
        "../envs/r-plot.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    script:
        "../scripts/plot_pixy_fst_heatmap.R"

# Rule to plot DXY heatmap with dendrogram
rule plot_pixy_dxy_heatmap:
    input:
        dxy_summary = rules.pixy_dxy_summary.output.dxy
    output:
        pdf = "results/{project}/pixy/plots/{project}.{grouping}.pixy_dxy_heatmap.pdf",
        rds = "results/{project}/pixy/plots/{project}.{grouping}.pixy_dxy_heatmap.rds"
    params:
        width = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "width"),
        height = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "height"),
        axis_title_size = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "axis_title_size"),
        axis_text_size = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "axis_text_size"),
    log:
        "logs/{project}/plot_pixy_dxy_heatmap.{grouping}.log"
    benchmark:
        "benchmarks/{project}/plot_pixy_dxy_heatmap.{grouping}.txt"
    conda:
        "../envs/r-plot.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    script:
        "../scripts/plot_pixy_dxy_heatmap.R"

# Rule to plot diversity-stat barplots with confidence intervals (one plot per group_by column)
rule plot_pixy_stat_barplot:
    input:
        summary = "results/{project}/pixy/{project}.{grouping}.pixy_{stat}-summary.txt",
        popdata = rules.generate_popdata.output.indpopdata
    output:
        pdf = "results/{project}/pixy/plots/{project}.{grouping}.pixy_{stat}.pdf",
        rds = "results/{project}/pixy/plots/{project}.{grouping}.pixy_{stat}.rds"
    wildcard_constraints:
        stat = "|".join(_PIXY_DIVERSITY_STATS)
    log:
        "logs/{project}/plot_pixy_{stat}_barplot_{grouping}.log"
    params:
        stat = lambda wildcards: wildcards.stat,
        grouping = lambda wildcards: wildcards.grouping,
        group_colors = lambda wildcards: _group_setting(
            "pixy",
            wildcards.project, wildcards.grouping, "colors"
        ),
        sort_order = lambda wildcards: _group_setting(
            "pixy",
            wildcards.project, wildcards.grouping, "sort_order"
        ),
        population_sort_by = lambda wildcards: _group_setting(
            "pixy",
            wildcards.project, wildcards.grouping, "sort_by"
        ),
        width = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "width"),
        height = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "height"),
        dpi = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "dpi"),
        axis_title_size = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "axis_title_size"),
        axis_text_size = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "axis_text_size"),
    conda:
        "../envs/r-plot.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    script:
        "../scripts/plot_pixy_summary_barplot.R"


rule plot_pixy_diversity_combined:
    """
    Stacked panels of pi, Watterson's theta, and Tajima's D (ROH classes-style facet).
    """
    input:
        pi_summary = "results/{project}/pixy/{project}.{grouping}.pixy_pi-summary.txt",
        watterson_theta_summary = "results/{project}/pixy/{project}.{grouping}.pixy_watterson_theta-summary.txt",
        tajima_d_summary = "results/{project}/pixy/{project}.{grouping}.pixy_tajima_d-summary.txt",
        popdata = rules.generate_popdata.output.indpopdata
    output:
        pdf = "results/{project}/pixy/plots/{project}.{grouping}.pixy_diversity_combined.pdf",
        rds = "results/{project}/pixy/plots/{project}.{grouping}.pixy_diversity_combined.rds"
    log:
        "logs/{project}/plot_pixy_diversity_combined_{grouping}.log"
    params:
        grouping = lambda wildcards: wildcards.grouping,
        group_colors = lambda wildcards: _group_setting(
            "pixy",
            wildcards.project, wildcards.grouping, "colors"
        ),
        sort_order = lambda wildcards: _group_setting(
            "pixy",
            wildcards.project, wildcards.grouping, "sort_order"
        ),
        population_sort_by = lambda wildcards: _group_setting(
            "pixy",
            wildcards.project, wildcards.grouping, "sort_by"
        ),
        width = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "width"),
        height = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "height"),
        dpi = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "dpi"),
        axis_title_size = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "axis_title_size"),
        axis_text_size = lambda wildcards: _plot_param(wildcards.project, "pixy.plot", "axis_text_size"),
    conda:
        "../envs/r-plot.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    script:
        "../scripts/plot_pixy_diversity_combined.R"

# Rule to plot Pi on map
rule plot_pixy_pi_map:
    input:
        unpack(_pixy_pi_map_inputs),
    output:
        pdf = "results/{project}/pixy/plots/{project}.pixy_pi_map.pdf",
        rds = "results/{project}/pixy/plots/{project}.pixy_pi_map.rds"
    params:
        lambda wildcards: _pixy_pi_map_params(wildcards)
    log:
        "logs/{project}/plot_pixy_pi_map.log"
    benchmark:
        "benchmarks/{project}/plot_pixy_pi_map.txt"
    conda:
        "../envs/mapmixture.yaml"  # Reuse mapmixture environment
    threads: 1
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    script:
        "../scripts/plot_pixy_maps.R"
