# Rule for PCAone analysis using EMU
rule pcaone_emu:
    input:
        bed = rules.vcf_to_plink.output.bed,
        bim = rules.vcf_to_plink.output.bim,
        fam = rules.vcf_to_plink.output.fam
    output:
        pcaone_eigenvectors = "results/{project}/pcaone_EMU/{project}.PCA_EMU.eigvecs",
        pcaone_eigenvectors2 = "results/{project}/pcaone_EMU/{project}.PCA_EMU.eigvecs2",
        pcaone_eigenvalues = "results/{project}/pcaone_EMU/{project}.PCA_EMU.eigvals"
    log:
        "logs/{project}/pcaone_emu.log"
    benchmark:
        "benchmarks/{project}/pcaone_emu.txt"
    params:
        SVD_method = lambda wildcards: config["projects"][wildcards.project]["parameters"]["PCAone"].get("EMU_SVD_method", 2),
        PCnum = lambda wildcards: config["projects"][wildcards.project]["parameters"]["PCAone"].get("PCnum", 10),
        output_prefix = "results/{project}/pcaone_EMU/{project}.PCA_EMU",
        # Get the bfile prefix (remove .bed extension)
        bfile_prefix = lambda wildcards, input: input.bed.replace('.bed', '')
    conda:
        "../envs/pcaone.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pcaone_emu"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pcaone_emu"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pcaone_emu"]["runtime"]
    shell:
        """
        PCAone --threads {threads} \
        -d {params.SVD_method} \
        --pc {params.PCnum} \
        --emu \
        --bfile {params.bfile_prefix} \
        --out {params.output_prefix} &> {log}
        """

# Rule to run PCAone analysis
rule pcaone:
    input:
        bed = rules.vcf_to_plink.output.bed,
        bim = rules.vcf_to_plink.output.bim,
        fam = rules.vcf_to_plink.output.fam
    output:
        pcaone_eigenvectors = "results/{project}/pcaone/{project}.PCA.eigvecs",
        pcaone_eigenvectors2 = "results/{project}/pcaone/{project}.PCA.eigvecs2",
        pcaone_eigenvalues = "results/{project}/pcaone/{project}.PCA.eigvals",
        pcaone_loadings = "results/{project}/pcaone/{project}.PCA.loadings",
        pcaone_mbim = "results/{project}/pcaone/{project}.PCA.mbim"
    log:
        "logs/{project}/pcaone.log"
    benchmark:
        "benchmarks/{project}/pcaone.txt"
    params:
        SVD_method = lambda wildcards: config["projects"][wildcards.project]["parameters"]["PCAone"].get("SVD_method", 3),
        PCnum = lambda wildcards: config["projects"][wildcards.project]["parameters"]["PCAone"].get("PCnum", 10),
        output_prefix = "results/{project}/pcaone/{project}.PCA",
        # Get the bfile prefix (remove .bed extension)
        bfile_prefix = lambda wildcards, input: input.bed.replace('.bed', '')
    conda:
        "../envs/pcaone.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pcaone"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pcaone"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pcaone"]["runtime"]
    shell:
        """
        PCAone --threads {threads} \
        -d {params.SVD_method} \
        --pc {params.PCnum} \
        --printv \
        --bfile {params.bfile_prefix} \
        --out {params.output_prefix} &> {log}
        """

# Rule to build a per-SNP PCA loadings table (which SNPs drive each axis).
# PCAone's .loadings file has one row per SNP (same order as the PLINK .bed,
# which preserves the input VCF order) and one column per PC. We attach
# snp_id/chrom/pos from the *VCF* rather than the .bim, because the PLINK export
# uses `--allow-extra-chr 0` and flattens every non-integer contig name to "0".
# The VCF keeps the real chromosome (e.g. LR999934.1) and position.
# Full SVD (--printv) writes one loading column per sample. The table keeps
# only the leading PCAone.PCnum axes, the same axes as the eigenvectors.
rule pcaone_loadings_table:
    input:
        loadings = rules.pcaone.output.pcaone_loadings,
        vcf = lambda wildcards: get_filtered_vcf_output(wildcards)
    output:
        table = "results/{project}/pcaone/{project}.PCA.loadings.tsv"
    params:
        n_pc = lambda wildcards: config["projects"][wildcards.project]["parameters"]["PCAone"].get("PCnum", 10)
    log:
        "logs/{project}/pcaone_loadings_table.log"
    conda:
        "../envs/bcftools.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    shell:
        r"""
        (
        nvcf=$(zcat {input.vcf} | grep -vc '^#')
        nload=$(wc -l < {input.loadings})
        if [ "$nvcf" -ne "$nload" ]; then
            echo "ERROR: VCF variant count ($nvcf) and .loadings ($nload) row counts differ; cannot join by order" >&2
            exit 1
        fi
        paste \
            <(zcat {input.vcf} | awk -F'\t' 'BEGIN{{OFS="\t"}} !/^#/ {{print $3, $1, $2}}') \
            <(awk 'BEGIN{{OFS="\t"}} {{$1=$1; print}}' {input.loadings}) \
        | awk -v K={params.n_pc} 'BEGIN{{OFS="\t"}}
               {{
                   if (NR==1) {{
                       if (K+0 < 1) K = 1
                       ncol = 3 + K
                       if (ncol > NF) ncol = NF
                       printf "snp_id\tchrom\tpos"
                       for (i=4; i<=ncol; i++) printf "\tPC%d", i-3
                       printf "\n"
                   }}
                   printf "%s", $1
                   for (i=2; i<=ncol; i++) printf "\t%s", $i
                   printf "\n"
               }}'
        ) > {output.table} 2> {log}
        """


# Rule to summarise which SNPs drive each PCA axis. Produces two tables from the
# per-SNP loadings. The loadings table already contains only PC1..PC{PCnum};
# `n_pc` is the same value, and is capped at the columns actually present.
#   * every SNP ranked by |loading| within each PC  (long/tidy)
#   * every SNP assigned to its dominant axis (PC with the largest |loading|)
# Both carry the real chrom/pos recovered in pcaone_loadings_table.
rule pcaone_top_loadings:
    input:
        table = rules.pcaone_loadings_table.output.table
    output:
        ranked = "results/{project}/pcaone/{project}.PCA.loadings.ranked_per_PC.tsv",
        assign = "results/{project}/pcaone/{project}.PCA.loadings.axis_assignment.tsv"
    params:
        n_pc = lambda wildcards: config["projects"][wildcards.project]["parameters"]["PCAone"].get("PCnum", 10)
    log:
        "logs/{project}/pcaone_top_loadings.log"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    shell:
        r"""
        (
        # Every SNP ranked by absolute loading within each PC. loading_sq
        # (= loading^2) is the fraction of that PC's variance carried by the SNP
        # (they sum to 1 across all SNPs, so the per-SNP average is 1/M).
        K={params.n_pc}
        n_cols=$(awk -F'\t' 'NR==1 {{print NF-3; exit}}' {input.table})
        if [ "$K" -gt "$n_cols" ]; then K=$n_cols; fi
        tail -n +2 {input.table} \
        | awk -F'\t' -v K="$K" 'BEGIN{{OFS="\t"}}
               {{ for (k=1; k<=K; k++) {{ c=3+k; v=$c; a=(v<0)?-v:v; print k, a, $1, $2, $3, v }} }}' \
        | LC_ALL=C sort -k1,1n -k2,2gr \
        | awk -F'\t' 'BEGIN{{OFS="\t"; print "pc","rank","snp_id","chrom","pos","loading","abs_loading","loading_sq"}}
               {{ cnt[$1]++; print "PC"$1, cnt[$1], $3, $4, $5, $6, $2, $2*$2 }}' \
        > {output.ranked}

        # Assign every SNP to the PC (among the leading K) where |loading| is largest.
        tail -n +2 {input.table} \
        | awk -F'\t' -v K="$K" 'BEGIN{{OFS="\t"; print "snp_id","chrom","pos","best_pc","loading","abs_loading","loading_sq"}}
               {{ best=0; bestv=-1; bestl=0;
                  for (k=1; k<=K; k++) {{ c=3+k; v=$c; a=(v<0)?-v:v; if (a>bestv) {{ bestv=a; best=k; bestl=v }} }}
                  print $1, $2, $3, "PC"best, bestl, bestv, bestv*bestv }}' \
        > {output.assign}
        ) 2> {log}
        """


# Manhattan-style plot of per-SNP loadings along the genome for the leading PCs,
# to visualise whether an axis is driven by markers spread across the genome
# (neutral/polygenic) or concentrated in a region. Points are coloured by
# chromosome only when real chromosome data is present (see the R script).
rule plot_pca_loadings_manhattan:
    input:
        table = rules.pcaone_top_loadings.output.ranked
    output:
        pdf = "results/{project}/pcaone/plots/{project}.PCA-loadings-manhattan.pdf",
        rds = "results/{project}/pcaone/plots/{project}.PCA-loadings-manhattan.rds"
    params:
        n_pc = lambda wildcards: _plot_param(wildcards.project, "pca_plot", "manhattan_pcs"),
        axis_title_size = lambda wildcards: _plot_param(wildcards.project, "pca_plot", "axis_title_size"),
        axis_text_size = lambda wildcards: _plot_param(wildcards.project, "pca_plot", "axis_text_size"),
        point_size = lambda wildcards: _plot_param(wildcards.project, "pca_plot", "manhattan_point_size"),
        width = lambda wildcards: _plot_param(wildcards.project, "pca_plot", "manhattan_width"),
        height = lambda wildcards: _plot_param(wildcards.project, "pca_plot", "manhattan_height"),
        dpi = lambda wildcards: _plot_param(wildcards.project, "pca_plot", "dpi"),
    log:
        "logs/{project}/plot_pca_loadings_manhattan.log"
    threads: 1
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    group: "plot_pca"
    conda:
        "../envs/r-plot.yaml"
    script:
        "../scripts/plot_pca_loadings_manhattan.R"

# Rule to run PCAone for each miss data threshold
rule pcaone_miss:
    input:
        bed = rules.missing_vcf_to_plink.output.bed,
        bim = rules.missing_vcf_to_plink.output.bim,
        fam = rules.missing_vcf_to_plink.output.fam
    output:
        eigenvectors = "results/{project}/pcaone_miss{miss}/{project}.PCA_miss{miss}.eigvecs",
        eigenvectors2 = "results/{project}/pcaone_miss{miss}/{project}.PCA_miss{miss}.eigvecs2",
        eigenvalues = "results/{project}/pcaone_miss{miss}/{project}.PCA_miss{miss}.eigvals"
    log:
        "logs/{project}/pcaone_miss_{miss}.log"
    benchmark:
        "benchmarks/{project}/pcaone_miss_{miss}.txt"
    params:
        SVD_method = lambda wildcards: config["projects"][wildcards.project]["parameters"]["PCAone"].get("SVD_method", 3),
        PCnum = lambda wildcards: config["projects"][wildcards.project]["parameters"]["PCAone"].get("PCnum", 10),
        output_prefix = lambda wildcards: f"results/{wildcards.project}/pcaone_miss{wildcards.miss}/{wildcards.project}.PCA_miss{wildcards.miss}",
        bfile_prefix = lambda wildcards: f"results/{wildcards.project}/filtered_data/{wildcards.project}.biallelic_snps_thinned_miss{wildcards.miss}"
    conda:
        "../envs/pcaone.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pcaone"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pcaone"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["pcaone"]["runtime"]
    shell:
        """
        PCAone --threads {threads} \
        -d {params.SVD_method} \
        --pc {params.PCnum} \
        --bfile {params.bfile_prefix} \
        --out {params.output_prefix} &> {log}
        """
