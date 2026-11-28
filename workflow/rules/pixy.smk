rule prepare_invariant_vcf:
    """
    Merge invariant + polymorphic rows in .loci order. Template must be the original ipyrad
    VCF (same row order as .loci); sorted raw_sorted.vcf.gz would mismatch template checks.
    """
    input:
        loci = lambda wildcards: config["projects"][wildcards.project]["ipyrad_prefix"] + ".loci",
        template_vcf = lambda wildcards: ipyrad_original_vcf(wildcards),
        # Use canonical keep list (already includes relatedness filtering when enabled)
        samples_file = rules.filter_related_individuals.output.samples_to_keep,
        script = "workflow/scripts/extract-invariant-vcf/extract_invariant_vcf.py"
    output:
        allsites_vcf = temporary("results/{project}/filtered_data/{project}.allsites.vcf")
    log:
        "logs/{project}/prepare_invariant_vcf.log"
    benchmark:
        "benchmarks/{project}/prepare_invariant_vcf.txt"
    conda:
        "../envs/python.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["prepare_invariant_vcf"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["prepare_invariant_vcf"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["prepare_invariant_vcf"]["runtime"]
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
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default-long"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default-long"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default-long"]["runtime"]
    shell:
        """
        vcf-sort {input.vcf} 2> {log} | bgzip -c > {output.vcf}
        """

def _allsites_filter_enabled(wildcards):
    vf = config["projects"][wildcards.project]["parameters"].get("vcf_filtering", {})
    return bool(vf.get("allsites_polymorphic_filter", False))


def _allsites_polymorphic_expr(wildcards):
    """MAC or MAF for polymorphic rows. INFO/INVARIANT rows are kept by the view expression."""
    vf = config["projects"][wildcards.project]["parameters"].get("vcf_filtering", {})
    maf = float(vf.get("maf", 0) or 0)
    mac = vf.get("mac", 1)
    if maf > 0:
        return f"N_ALT==1 && AF[0]>={maf} && AF[0]<=1-{maf}"
    return f"N_ALT==1 && MAC>{mac}"


def allsites_analysis_vcf(wildcards):
    """Sorted all-sites VCF, or the frequency-filtered copy when the flag is on."""
    project = wildcards.project
    name = "allsites.freq" if _allsites_filter_enabled(wildcards) else "allsites"
    return f"results/{project}/filtered_data/{project}.{name}.vcf.gz"


def allsites_analysis_index(wildcards):
    return allsites_analysis_vcf(wildcards) + ".csi"


rule filter_allsites_frequency:
    """Keep INFO/INVARIANT rows. Apply MAC or MAF only to polymorphic rows.

    Scheduled only when vcf_filtering.allsites_polymorphic_filter is true.
    A bare MAC/MAF filter on the whole file would drop ALT='.' rows.
    """
    input:
        vcf = rules.prepare_invariant_vcf_gz.output.vcf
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
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default-long"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default-long"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default-long"]["runtime"]
    shell:
        """
        bcftools view -i 'INFO/INVARIANT=1 || ({params.expr})' \
            -Oz -o {output.vcf} {input.vcf} &> {log}
        """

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
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default-long"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default-long"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default-long"]["runtime"]
    shell:
        """
        bcftools index {input.vcf}  &> {log}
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
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default-long"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default-long"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default-long"]["runtime"]
    shell:
        """
        bcftools index {input.vcf}  &> {log}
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
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/generate_pixy_popmap_from_indpopdata.py"

rule pixy_pi:
    input:
        vcf = allsites_analysis_vcf,
        vcf_index = allsites_analysis_index,
        popmap = rules.generate_pixy_popmap.output.popmap
    output:
        pi = "results/{project}/pixy/{project}.{grouping}.pixy_pi.txt"
    log:
        "logs/{project}/pixy_pi.{grouping}.log"
    benchmark:
        "benchmarks/{project}/pixy_pi.{grouping}.txt"
    params:
        window_size = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pixy", {}).get("window_size", 10000),
        output_folder = "results/{project}/pixy/",
        output_prefix = "{project}.{grouping}.pixy"
    conda:
        "../envs/pixy.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["runtime"]
    shell:
        """
        mkdir -p {params.output_folder}
        pixy --stats pi --vcf {input.vcf} --populations {input.popmap} \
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
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["runtime"]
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
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["runtime"]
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


rule pixy_watterson_theta:
    input:
        vcf = allsites_analysis_vcf,
        vcf_index = allsites_analysis_index,
        popmap = rules.generate_pixy_popmap.output.popmap
    output:
        watterson_theta = "results/{project}/pixy/{project}.{grouping}.pixy_watterson_theta.txt"
    log:
        "logs/{project}/pixy_watterson_theta.{grouping}.log"
    benchmark:
        "benchmarks/{project}/pixy_watterson_theta.{grouping}.txt"
    params:
        window_size = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pixy", {}).get("window_size", 10000),
        output_folder = "results/{project}/pixy/",
        output_prefix = "{project}.{grouping}.pixy"
    conda:
        "../envs/pixy.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["runtime"]
    shell:
        """
        mkdir -p {params.output_folder}
        pixy --stats watterson_theta --vcf {input.vcf} --populations {input.popmap} \
             --n_cores {threads} --window_size {params.window_size} \
             --output_folder {params.output_folder} --output_prefix {params.output_prefix} &> {log}
        """


rule pixy_tajima_d:
    input:
        vcf = allsites_analysis_vcf,
        vcf_index = allsites_analysis_index,
        popmap = rules.generate_pixy_popmap.output.popmap
    output:
        tajima_d = "results/{project}/pixy/{project}.{grouping}.pixy_tajima_d.txt"
    log:
        "logs/{project}/pixy_tajima_d.{grouping}.log"
    benchmark:
        "benchmarks/{project}/pixy_tajima_d.{grouping}.txt"
    params:
        window_size = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pixy", {}).get("window_size", 10000),
        output_folder = "results/{project}/pixy/",
        output_prefix = "{project}.{grouping}.pixy"
    conda:
        "../envs/pixy.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy"]["runtime"]
    shell:
        """
        mkdir -p {params.output_folder}
        pixy --stats tajima_d --tajima_components --vcf {input.vcf} --populations {input.popmap} \
             --n_cores {threads} --window_size {params.window_size} \
             --output_folder {params.output_folder} --output_prefix {params.output_prefix} &> {log}
        """


rule pixy_pi_summary:
    input:
        pi = rules.pixy_pi.output.pi
    output:
        pi = "results/{project}/pixy/{project}.{grouping}.pixy_pi-summary.txt",
    log:
        "logs/{project}/pixy_pi_summary.{grouping}.log"
    benchmark:
        "benchmarks/{project}/pixy_pi_summary.{grouping}.txt"
    params:
        stat = "pi",
        bootstrap_replicates = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pixy", {}).get("bootstrap_replicates", 1000)
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy_summary"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy_summary"]["runtime"]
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
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy_summary"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy_summary"]["runtime"]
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
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy_summary"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy_summary"]["runtime"]
    script:
        "../scripts/pixy_summary.py"


rule pixy_watterson_theta_summary:
    input:
        watterson_theta = rules.pixy_watterson_theta.output.watterson_theta
    output:
        watterson_theta = "results/{project}/pixy/{project}.{grouping}.pixy_watterson_theta-summary.txt"
    log:
        "logs/{project}/pixy_watterson_theta_summary.{grouping}.log"
    benchmark:
        "benchmarks/{project}/pixy_watterson_theta_summary.{grouping}.txt"
    params:
        stat = "watterson_theta",
        bootstrap_replicates = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pixy", {}).get("bootstrap_replicates", 1000)
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy_summary"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy_summary"]["runtime"]
    script:
        "../scripts/pixy_summary.py"


rule pixy_tajima_d_summary:
    input:
        tajima_d = rules.pixy_tajima_d.output.tajima_d
    output:
        tajima_d = "results/{project}/pixy/{project}.{grouping}.pixy_tajima_d-summary.txt"
    log:
        "logs/{project}/pixy_tajima_d_summary.{grouping}.log"
    benchmark:
        "benchmarks/{project}/pixy_tajima_d_summary.{grouping}.txt"
    params:
        stat = "tajima_d",
        bootstrap_replicates = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("pixy", {}).get("bootstrap_replicates", 1000)
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy_summary"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pixy_summary"]["runtime"]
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
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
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
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/plot_pixy_dxy_heatmap.R"

# Rule to plot Pi barplot with confidence intervals (one plot per group_by column)
rule plot_pixy_pi_barplot:
    input:
        summary = "results/{project}/pixy/{project}.{grouping}.pixy_pi-summary.txt",
        popdata = rules.generate_popdata.output.indpopdata
    output:
        pdf = "results/{project}/pixy/plots/{project}.{grouping}.pixy_pi.pdf",
        rds = "results/{project}/pixy/plots/{project}.{grouping}.pixy_pi.rds"
    log:
        "logs/{project}/plot_pixy_pi_barplot_{grouping}.log"
    params:
        stat = "pi",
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
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/plot_pixy_summary_barplot.R"


rule plot_pixy_watterson_theta_barplot:
    input:
        summary = "results/{project}/pixy/{project}.{grouping}.pixy_watterson_theta-summary.txt",
        popdata = rules.generate_popdata.output.indpopdata
    output:
        pdf = "results/{project}/pixy/plots/{project}.{grouping}.pixy_watterson_theta.pdf",
        rds = "results/{project}/pixy/plots/{project}.{grouping}.pixy_watterson_theta.rds"
    log:
        "logs/{project}/plot_pixy_watterson_theta_barplot_{grouping}.log"
    params:
        stat = "watterson_theta",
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
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/plot_pixy_summary_barplot.R"


rule plot_pixy_tajima_d_barplot:
    input:
        summary = "results/{project}/pixy/{project}.{grouping}.pixy_tajima_d-summary.txt",
        popdata = rules.generate_popdata.output.indpopdata
    output:
        pdf = "results/{project}/pixy/plots/{project}.{grouping}.pixy_tajima_d.pdf",
        rds = "results/{project}/pixy/plots/{project}.{grouping}.pixy_tajima_d.rds"
    log:
        "logs/{project}/plot_pixy_tajima_d_barplot_{grouping}.log"
    params:
        stat = "tajima_d",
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
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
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
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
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
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/plot_pixy_maps.R"
