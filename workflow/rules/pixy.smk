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

def _allsites_filter_enabled(wildcards):
    vf = config["projects"][wildcards.project]["parameters"].get("vcf_filtering", {})
    return bool(vf.get("allsites_polymorphic_filter", False))


def _allsites_f_missing(wildcards):
    return float(_vcf_filtering(wildcards).get("f_missing", 1) or 1)


def _allsites_miss_enabled(wildcards):
    return _allsites_f_missing(wildcards) < 1.0


def _allsites_polymorphic_expr(wildcards):
    """Stacked MAC + optional MAF for polymorphic rows (INVARIANT rows kept separately)."""
    vf = _vcf_filtering(wildcards)
    maf = float(vf.get("maf", 0) or 0)
    mac = int(vf.get("mac", 1))
    parts = [f"N_ALT==1", f"MAC>{mac}"]
    if maf > 0:
        parts.append(f"AF[0]>={maf} && AF[0]<=1-{maf}")
    return " && ".join(parts)


def allsites_miss_vcf(wildcards):
    """All-sites VCF after optional global f_missing pass."""
    project = wildcards.project
    if _allsites_miss_enabled(wildcards):
        return f"results/{project}/filtered_data/{project}.allsites.miss.vcf.gz"
    return f"results/{project}/filtered_data/{project}.allsites.vcf.gz"


def allsites_analysis_vcf(wildcards):
    """All-sites product consumed by pixy / genome-scan / Stairway."""
    project = wildcards.project
    if _allsites_filter_enabled(wildcards):
        return f"results/{project}/filtered_data/{project}.allsites.freq.vcf.gz"
    return allsites_miss_vcf(wildcards)


def allsites_analysis_index(wildcards):
    return allsites_analysis_vcf(wildcards) + ".csi"


rule prepare_invariant_vcf_gz_index:
    input:
        vcf = rules.prepare_invariant_vcf_gz.output.vcf
    output:
        index = "results/{project}/filtered_data/{project}.allsites.vcf.gz.csi"
    log:
        "logs/{project}/prepare_invariant_vcf_gz_index.log"
    benchmark:
        "benchmarks/{project}/prepare_invariant_vcf_gz_index.txt"
    conda:
        "../envs/bcftools.yaml"
    threads: lambda wildcards: _res(wildcards, "default-long", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default-long", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default-long", "runtime")
    shell:
        """
        bcftools index {input.vcf}  &> {log}
        """


rule filter_allsites_missing:
    """Apply the same global f_missing threshold used on the SNP branch."""
    input:
        vcf = rules.prepare_invariant_vcf_gz.output.vcf,
        index = rules.prepare_invariant_vcf_gz_index.output.index,
    output:
        vcf = "results/{project}/filtered_data/{project}.allsites.miss.vcf.gz"
    log:
        "logs/{project}/filter_allsites_missing.log"
    benchmark:
        "benchmarks/{project}/filter_allsites_missing.txt"
    params:
        missing_threshold = _allsites_f_missing,
    conda:
        "../envs/bcftools.yaml"
    threads: lambda wildcards: _res(wildcards, "default-long", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default-long", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default-long", "runtime")
    shell:
        """
        bcftools +fill-tags {input.vcf} -Ou -- -t F_MISSING,NS,AC,AN,AF 2>> {log} | \
        bcftools filter -e 'F_MISSING > {params.missing_threshold}' -Oz -o {output.vcf} >> {log} 2>&1
        """


rule index_allsites_missing:
    input:
        vcf = rules.filter_allsites_missing.output.vcf
    output:
        index = "results/{project}/filtered_data/{project}.allsites.miss.vcf.gz.csi"
    log:
        "logs/{project}/index_allsites_missing.log"
    benchmark:
        "benchmarks/{project}/index_allsites_missing.txt"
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


rule filter_allsites_frequency:
    """Keep INFO/INVARIANT rows. Apply stacked MAC/MAF only to polymorphic rows.

    Scheduled only when vcf_filtering.allsites_polymorphic_filter is true.
    """
    input:
        vcf = allsites_miss_vcf,
        index = lambda wildcards: allsites_miss_vcf(wildcards) + ".csi",
    output:
        vcf = "results/{project}/filtered_data/{project}.allsites.freq.vcf.gz"
    log:
        "logs/{project}/filter_allsites_frequency.log"
    benchmark:
        "benchmarks/{project}/filter_allsites_frequency.txt"
    params:
        expr = _allsites_polymorphic_expr,
    conda:
        "../envs/bcftools.yaml"
    threads: lambda wildcards: _res(wildcards, "default-long", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default-long", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default-long", "runtime")
    shell:
        """
        bcftools +fill-tags {input.vcf} -Ou -- -t NS,AC,AN,AF 2>> {log} | \
        bcftools view -i 'INFO/INVARIANT=1 || MAC==0 || ({params.expr})' \
            -Oz -o {output.vcf} - >> {log} 2>&1
        """


rule index_allsites_frequency:
    input:
        vcf = rules.filter_allsites_frequency.output.vcf
    output:
        index = "results/{project}/filtered_data/{project}.allsites.freq.vcf.gz.csi"
    log:
        "logs/{project}/index_allsites_frequency.log"
    benchmark:
        "benchmarks/{project}/index_allsites_frequency.txt"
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

_PIXY_DIVERSITY_STATS = ("pi", "watterson_theta", "tajima_d")


def _pixy_stat_summary_input(wildcards):
    stat = wildcards.stat
    return rules.pixy_stat.output.stat_table.format(
        project=wildcards.project,
        grouping=wildcards.grouping,
        stat=stat,
    )


rule pixy_stat:
    input:
        vcf = allsites_analysis_vcf,
        vcf_index = allsites_analysis_index,
        popmap = rules.generate_pixy_popmap.output.popmap
    output:
        stat_table = "results/{project}/pixy/{project}.{grouping}.pixy_{stat}.txt"
    wildcard_constraints:
        stat = "|".join(_PIXY_DIVERSITY_STATS)
    log:
        "logs/{project}/pixy_{stat}.{grouping}.log"
    benchmark:
        "benchmarks/{project}/pixy_{stat}.{grouping}.txt"
    params:
        window_size = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pixy", {}).get("window_size", 10000),
        output_folder = "results/{project}/pixy/",
        output_prefix = "{project}.{grouping}.pixy",
        tajima_components = lambda wildcards: (
            "--tajima_components" if wildcards.stat == "tajima_d" else ""
        ),
    conda:
        "../envs/pixy.yaml"
    threads: lambda wildcards: _res(wildcards, "pixy", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "pixy", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "pixy", "runtime")
    shell:
        """
        mkdir -p {params.output_folder}
        pixy --stats {wildcards.stat} {params.tajima_components} --vcf {input.vcf} --populations {input.popmap} \
             --n_cores {threads} --window_size {params.window_size} \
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
        mkdir -p {params.output_folder}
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
        n_pops=$(awk -F'\t' 'NF>=2 && $2!="" {{p[$2]=1}} END {{print length(p)+0}}' {input.popmap})
        if [ "$n_pops" -lt 2 ]; then
            echo "Skipping pixy fst ({wildcards.fst_type}) for grouping {wildcards.grouping}: only $n_pops population(s) (fst requires >= 2)" >> {log}
            printf '%s\n' "$header" > {output.fst}
        else
            pixy --stats fst --fst_type {wildcards.fst_type} --fst_components \
                 --vcf {input.vcf} --populations {input.popmap} \
                 --n_cores {threads} --window_size {params.window_size} \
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
        mkdir -p {params.output_folder}
        n_pops=$(awk -F'\t' 'NF>=2 && $2!="" {{p[$2]=1}} END {{print length(p)+0}}' {input.popmap})
        if [ "$n_pops" -lt 2 ]; then
            echo "Skipping pixy dxy for grouping {wildcards.grouping}: only $n_pops population(s) (dxy requires >= 2)" >> {log}
            printf 'pop1\tpop2\tchromosome\twindow_pos_1\twindow_pos_2\tavg_dxy\tno_sites\n' > {output.dxy}
        else
            pixy --stats dxy --vcf {input.vcf} --populations {input.popmap} \
                 --n_cores {threads} --window_size {params.window_size} \
                 --output_folder {params.output_folder} --output_prefix {params.output_prefix} &> {log}
        fi
        """


rule pixy_stat_summary:
    input:
        stat_table = _pixy_stat_summary_input,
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
        width = lambda wildcards: _pixy_plot_style_params(wildcards)["width"],
        height = lambda wildcards: _pixy_plot_style_params(wildcards)["height"],
        axis_title_size = lambda wildcards: _pixy_plot_style_params(wildcards)["axis_title_size"],
        axis_text_size = lambda wildcards: _pixy_plot_style_params(wildcards)["axis_text_size"],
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
        width = lambda wildcards: _pixy_plot_style_params(wildcards)["width"],
        height = lambda wildcards: _pixy_plot_style_params(wildcards)["height"],
        axis_title_size = lambda wildcards: _pixy_plot_style_params(wildcards)["axis_title_size"],
        axis_text_size = lambda wildcards: _pixy_plot_style_params(wildcards)["axis_text_size"],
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
        group_colors = lambda wildcards: _pixy_group_setting(
            wildcards.project, wildcards.grouping, "colors"
        ),
        sort_order = lambda wildcards: _pixy_group_setting(
            wildcards.project, wildcards.grouping, "sort_order"
        ),
        population_sort_by = lambda wildcards: _pixy_group_setting(
            wildcards.project, wildcards.grouping, "sort_by"
        ),
        width = lambda wildcards: _pixy_plot_style_params(wildcards)["width"],
        height = lambda wildcards: _pixy_plot_style_params(wildcards)["height"],
        axis_title_size = lambda wildcards: _pixy_plot_style_params(wildcards)["axis_title_size"],
        axis_text_size = lambda wildcards: _pixy_plot_style_params(wildcards)["axis_text_size"],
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
        group_colors = lambda wildcards: _pixy_group_setting(
            wildcards.project, wildcards.grouping, "colors"
        ),
        sort_order = lambda wildcards: _pixy_group_setting(
            wildcards.project, wildcards.grouping, "sort_order"
        ),
        population_sort_by = lambda wildcards: _pixy_group_setting(
            wildcards.project, wildcards.grouping, "sort_by"
        ),
        width = lambda wildcards: _pixy_plot_style_params(wildcards)["width"],
        height = lambda wildcards: _pixy_plot_style_params(wildcards)["height"],
        axis_title_size = lambda wildcards: _pixy_plot_style_params(wildcards)["axis_title_size"],
        axis_text_size = lambda wildcards: _pixy_plot_style_params(wildcards)["axis_text_size"],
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
