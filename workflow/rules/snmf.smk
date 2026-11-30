# sNMF (LEA) ancestry estimation, choose-K, and plotting.
#
# sNMF is a fast, IBD-robust complement to STRUCTURE/ADMIXTURE: it estimates
# ancestry by sparse non-negative matrix factorisation (Frichot et al. 2014) and
# selects K from the cross-entropy of masked genotypes. It is non-spatial, so
# barplots are always produced and map plots only when popdata coordinates exist
# (same gating as ADMIXTURE/fastStructure).


def _snmf_params(wildcards):
    return config["projects"][wildcards.project]["parameters"].get("snmf", {})


rule snmf_genotypes:
    """
    Stream the analysis VCF to an LEA/sNMF .geno file via bcftools (no full VCF load).

    .geno: one row per SNP, one digit per individual (0/1/2 alt copies, 9 = missing),
    no separators. Sample order matches VCF / indpopdata. With snmf.ploidy=1,
    diploid-encoded haploid/pseudohaploid calls (0/0, 1/1) are collapsed to 0/1.
    """
    input:
        vcf = lambda wildcards: get_filtered_vcf_output(wildcards),
        indpopdata = rules.generate_popdata.output.indpopdata
    output:
        geno = "results/{project}/filtered_data/{project}.snmf.geno",
        samples = "results/{project}/filtered_data/{project}.snmf.samples.txt"
    log:
        "logs/{project}/snmf_genotypes.log"
    benchmark:
        "benchmarks/{project}/snmf_genotypes.txt"
    params:
        ploidy = lambda wildcards: int(_snmf_params(wildcards).get("ploidy", 2))
    conda:
        "../envs/bcftools.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    shell:
        r"""
        set -euo pipefail
        exec > {log} 2>&1

        echo "=== sNMF/LEA genotype conversion (streaming) ==="
        echo "VCF: {input.vcf}"
        echo "ploidy: {params.ploidy}"

        bcftools query -l {input.vcf} > {output.samples}
        n_samples=$(wc -l < {output.samples} | tr -d ' ')
        echo "VCF samples: ${{n_samples}}"

        # Require every VCF sample in indpopdata$Ind (same check as the old R script).
        awk 'NR==FNR {{ if (NR>1) ind[$1]=1; next }}
             {{ if (!($1 in ind)) {{ print "Samples in VCF are missing from indpopdata: " $1 > "/dev/stderr"; exit 1 }} }}' \
            {input.indpopdata} {output.samples}

        # Stream GT → .geno digits. Trailing empty field from bcftools tabs is skipped.
        # ploidy=1 + multi-allele GT (e.g. 1/1): collapse to 0/1 for LEA haploid coding.
        bcftools query -f '[%GT\t]\n' {input.vcf} | awk -v ploidy={params.ploidy} -v nsamples="$n_samples" '
        BEGIN {{ FS = "\t"; n_var = 0; n_miss = 0; max_d = 0; all_miss = 0 }}
        {{
            out = ""
            n = 0
            scored = 0
            for (i = 1; i <= NF; i++) {{
                gt = $i
                if (gt == "") continue
                n++
                if (gt == "." || gt == "./." || gt == ".|.") {{
                    out = out "9"; n_miss++; continue
                }}
                nalleles = split(gt, a, /[\/|]/)
                missing = 0; dosage = 0
                for (j = 1; j <= nalleles; j++) {{
                    if (a[j] == ".") {{ missing = 1; break }}
                    if ((a[j] + 0) > 0) dosage++
                }}
                if (missing) {{
                    out = out "9"; n_miss++; continue
                }}
                if (ploidy == 1 && nalleles > 1) {{
                    d = (dosage > 0) ? 1 : 0
                }} else {{
                    d = dosage
                    if (d > ploidy) {{
                        printf("Genotype dosages exceed configured ploidy (%d). GT=%s dosage=%d\n", ploidy, gt, d) > "/dev/stderr"
                        exit 1
                    }}
                }}
                if (d > max_d) max_d = d
                out = out d
                scored++
            }}
            if (n != nsamples) {{
                printf("Expected %d samples, got %d on genotype line %d\n", nsamples, n, n_var + 1) > "/dev/stderr"
                exit 1
            }}
            if (scored == 0) all_miss++
            print out
            n_var++
        }}
        END {{
            printf("VCF variants: %d\n", n_var) > "/dev/stderr"
            printf("Missing genotypes: %d\n", n_miss) > "/dev/stderr"
            printf("Max dosage written: %d\n", max_d) > "/dev/stderr"
            if (all_miss > 0)
                printf("WARNING: %d loci have no scored genotypes (all individuals missing).\n", all_miss) > "/dev/stderr"
        }}' > {output.geno}

        n_loci=$(wc -l < {output.geno} | tr -d ' ')
        echo "Wrote .geno file: {output.geno}"
        echo "  dimensions: ${{n_loci}} loci x ${{n_samples}} individuals"
        echo "Wrote sample order file: {output.samples}"
        """


rule snmf_choose_k:
    """
    Run sNMF across all configured K values and summarise cross-entropy.
    """
    input:
        geno = rules.snmf_genotypes.output.geno
    output:
        results_rds = "results/{project}/snmf/{project}.snmf.chooseK.results.rds",
        choose_k_results = "results/{project}/snmf/{project}.snmf.chooseK_results.txt",
        cv_summary = "results/{project}/snmf/{project}.snmf.cv_summary.txt"
    log:
        "logs/{project}/snmf_choose_k.log"
    benchmark:
        "benchmarks/{project}/snmf_choose_k.txt"
    params:
        k_values = lambda wildcards: config["projects"][wildcards.project]["parameters"]["k_values"],
        repetitions = lambda wildcards: _snmf_params(wildcards).get("repetitions", 10),
        alpha = lambda wildcards: _snmf_params(wildcards).get("alpha", 10),
        tolerance = lambda wildcards: _snmf_params(wildcards).get("tolerance", 1e-05),
        iterations = lambda wildcards: _snmf_params(wildcards).get("iterations", 200),
        ploidy = lambda wildcards: _snmf_params(wildcards).get("ploidy", 2),
        percentage = lambda wildcards: _snmf_params(wildcards).get("percentage", 0.05),
        seed = lambda wildcards: _snmf_params(wildcards).get("seed", 42)
    conda:
        "../envs/snmf.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["snmf"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["snmf"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["snmf"]["runtime"]
    script:
        "../scripts/snmf_choose_k.R"


rule plot_snmf_cv:
    """
    Plot sNMF cross-entropy across K (Evanno-style ggplot aesthetics).
    """
    input:
        cv_summary = rules.snmf_choose_k.output.cv_summary
    output:
        pdf = "results/{project}/snmf/plots/{project}.snmf.cv_plot.pdf",
        rds = "results/{project}/snmf/plots/{project}.snmf.cv_plot.rds"
    log:
        "logs/{project}/plot_snmf_cv.log"
    params:
        ylab = "Cross-entropy",
        crossentropy = True,
        width = lambda wildcards: _choose_k_plot_param(wildcards, "width", 25.4),
        height = lambda wildcards: _choose_k_plot_param(wildcards, "height", 12.7),
        dpi = lambda wildcards: _choose_k_plot_param(wildcards, "dpi", 300)
    conda:
        "../envs/snmf.yaml"
    threads: 1
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/plot_choose_k_score.R"


rule snmf_analysis:
    """
    Run sNMF ancestry estimation for a given K (best of several repetitions).
    """
    input:
        geno = rules.snmf_genotypes.output.geno,
        samples = rules.snmf_genotypes.output.samples
    output:
        qmatrix = "results/{project}/snmf/{project}.snmf.K{k}.Qmatrix.txt",
        cross_entropy = "results/{project}/snmf/{project}.snmf.K{k}.cross_entropy.txt",
        results_rds = "results/{project}/snmf/{project}.snmf.K{k}.results.rds"
    log:
        "logs/{project}/snmf.K{k}.log"
    benchmark:
        "benchmarks/{project}/snmf.K{k}.txt"
    params:
        k = lambda wildcards: int(wildcards.k),
        repetitions = lambda wildcards: _snmf_params(wildcards).get("repetitions", 10),
        alpha = lambda wildcards: _snmf_params(wildcards).get("alpha", 10),
        tolerance = lambda wildcards: _snmf_params(wildcards).get("tolerance", 1e-05),
        iterations = lambda wildcards: _snmf_params(wildcards).get("iterations", 200),
        ploidy = lambda wildcards: _snmf_params(wildcards).get("ploidy", 2),
        percentage = lambda wildcards: _snmf_params(wildcards).get("percentage", 0.05),
        seed = lambda wildcards: _snmf_params(wildcards).get("seed", 42)
    conda:
        "../envs/snmf.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["snmf"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["snmf"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["snmf"]["runtime"]
    script:
        "../scripts/snmf_analysis.R"




rule barplot_snmf:
    """
    Draw sNMF ancestry barplots with the shared mapmixture barplot script.
    """
    input:
        qmatrix = "results/{project}/snmf/aligned/{project}.snmf.K{k}.Qmatrix.aligned.txt",
        indpopdata = rules.generate_popdata.output.indpopdata,
        install = rules.install_mapmixture.output,
    output:
        barplot = "results/{project}/snmf/plots/{project}.snmf.K{k}.barplot.pdf",
        barplot_rds = "results/{project}/snmf/plots/{project}.snmf.K{k}.barplot.rds"
    wildcard_constraints:
        k = PLOT_K_WILDCARD_CONSTRAINT
    params:
        lambda wildcards: _barplot_rule_params(wildcards, "snmf", "snmf")
    log:
        "logs/{project}/snmf_barplot.K{k}.log"
    benchmark:
        "benchmarks/{project}/snmf_barplot.K{k}.txt"
    conda:
        "../envs/mapmixture.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/plot_structure_barplots.R"
