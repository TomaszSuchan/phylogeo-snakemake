import hashlib

def _structure_size(wildcards, input):
    """Numbers of individuals and loci in the STRUCTURE file."""
    with open(input.ustr) as rows:
        n_loci = len(next(rows).split("\t")) - 2  # without the name and the extra column
        n_rows = 1 + sum(1 for _ in rows)
    return n_rows // _ploidy(wildcards.project), n_loci


def generate_unique_seed(wildcards):
    """Generate a deterministic but unique seed based on wildcards"""
    # Combine wildcards to create a unique identifier for this specific job
    # This is deterministic - same wildcards always produce same seed
    job_id = f"{wildcards.project}_{wildcards.k}_{wildcards.r}"
    # Create a hash and convert to a 10-digit integer
    hash_obj = hashlib.sha256(job_id.encode())
    seed = int(hash_obj.hexdigest()[:10], 16) % 10000000000
    return seed

# Rule for structure
rule structure:
    input:
        ustr = rules.vcf_to_structure.output.str
    output:
        stroutput = "results/{project}/structure/{project}.structure.K{k}.R{r}_f"
    benchmark:
        "benchmarks/{project}/structure.K{k}.R{r}.txt"
    params:
        mainparams = "data/mainparams",
        ploidy = lambda wildcards: _ploidy(wildcards.project),
        extraparams = "data/extraparams",
        nind = lambda wildcards, input: _structure_size(wildcards, input)[0],
        nloci = lambda wildcards, input: _structure_size(wildcards, input)[1],
        basename = lambda wildcards: f"results/{wildcards.project}/structure/{wildcards.project}.structure.K{wildcards.k}.R{wildcards.r}",
        seed = lambda wildcards: generate_unique_seed(wildcards)
    conda:
        "../envs/structure.yaml"
    threads: lambda wildcards: _res(wildcards, "structure", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "structure", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "structure", "runtime")
    shell:
        """
        # PLOIDY has no command-line option
        sed 's/^#define PLOIDY .*/#define PLOIDY {params.ploidy}/' {params.mainparams} > {params.basename}.mainparams
        structure \
            -K {wildcards.k} \
            -L {params.nloci} \
            -N {params.nind} \
            -m {params.basename}.mainparams \
            -e {params.extraparams} \
            -i {input.ustr} \
            -o {params.basename} \
            -D {params.seed}
        rm {params.basename}.mainparams
        """

# Summarize STRUCTURE runs with pophelper and output Q matrix for mapmixture
rule structure_summarize_pophelper:
    input:
        lambda wildcards: expand(
            "results/{project}/structure/{project}.structure.K{k}.R{r}_f",
            project=wildcards.project,
            k=wildcards.k,
            r=range(1, config["projects"][wildcards.project]["parameters"]["structure"].get("replicates", 1) + 1)
        )
    output:
        qmatrix = "results/{project}/structure/{project}.structure.K{k}.Qmatrix.txt",
        aligned_runs = "results/{project}/structure/{project}.structure.K{k}.aligned_runs.rds"
    log:
        "logs/{project}/structure_summarize_pophelper.K{k}.log"
    conda:
        "../envs/r-pophelper.yaml"
    threads: lambda wildcards: _res(wildcards, "default", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    script:
        "../scripts/structure_summarize_pophelper.R"

# Plot aligned K values
rule plot_aligned_k:
    input:
        lambda wildcards: expand(
            "results/{project}/structure/{project}.structure.K{k}.R{r}_f",
            project=wildcards.project,
            k=config["projects"][wildcards.project]["parameters"]["k_values"],
            r=range(1, config["projects"][wildcards.project]["parameters"]["structure"].get("replicates", 1) + 1)
        )
    output:
        "results/{project}/structure/{project}.K_aligned.pdf"
    log:
        "logs/{project}/plot_K_aligned.log"
    params:
        dpi = lambda wildcards: _plot_param(wildcards.project, "choose_k_plot", "dpi")
    conda:
        "../envs/r-pophelper.yaml"
    threads: lambda wildcards: _res(wildcards, "default", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    script:
        "../scripts/plot_k_aligned.R"

# Plot Evanno deltaK
rule plot_evanno:
    input:
        lambda wildcards: expand(
            "results/{project}/structure/{project}.structure.K{k}.R{r}_f",
            project=wildcards.project,
            k=config["projects"][wildcards.project]["parameters"]["k_values"],
            r=range(1, config["projects"][wildcards.project]["parameters"]["structure"].get("replicates", 1) + 1)
        )
    output:
        pdf = "results/{project}/structure/plots/{project}.evanno_plot.pdf",
        rds = "results/{project}/structure/plots/{project}.evanno_plot.rds"
    log:
        "logs/{project}/plot_evanno.log"
    params:
        width = lambda wildcards: _plot_param(wildcards.project, "choose_k_plot", "width"),
        height = lambda wildcards: _plot_param(wildcards.project, "choose_k_plot", "height"),
        dpi = lambda wildcards: _plot_param(wildcards.project, "choose_k_plot", "dpi")
    conda:
        "../envs/r-pophelper.yaml"
    threads: lambda wildcards: _res(wildcards, "default", "threads")
    resources:
        mem_mb = lambda wildcards: _res(wildcards, "default", "mem_mb"),
        runtime = lambda wildcards: _res(wildcards, "default", "runtime")
    script:
        "../scripts/plot_evanno.R"