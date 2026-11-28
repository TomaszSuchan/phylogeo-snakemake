"""
Rules for evalAdmix - evaluation of admixture analysis results.
evalAdmix evaluates the fit of admixture models by calculating correlation of residuals.
Works with ADMIXTURE, fastStructure, and STRUCTURE outputs.
"""

# Rule to install evaladmix from source (if not already installed)
rule install_evaladmix:
    output:
        touch(".snakemake/evaladmix_installed")
    log:
        "logs/evaladmix_install.log"
    conda:
        "../envs/evaladmix.yaml"
    shell:
        """
        set -e  # Exit on error
        set -x  # Print commands for debugging
        
        # Check if evalAdmix is already installed
        if ! command -v evalAdmix &> /dev/null; then
            echo "evalAdmix not found. Installing from source..."
            echo "Repository: https://github.com/GenisGE/evalAdmix"
            
            # Clone and build evaladmix from GitHub
            TMPDIR=$(mktemp -d)
            echo "Using temporary directory: $TMPDIR"
            cd $TMPDIR || {{ echo "Failed to cd to $TMPDIR"; exit 1; }}
            
            echo "Cloning evalAdmix repository from https://github.com/GenisGE/evalAdmix..."
            git clone https://github.com/GenisGE/evalAdmix.git || {{ echo "git clone failed"; exit 1; }}
            
            cd evalAdmix || {{ echo "Failed to cd to evalAdmix directory"; exit 1; }}
            
            echo "Building evalAdmix..."
            make || {{ echo "make failed. Checking Makefile..."; cat Makefile; exit 1; }}
            
            # Check if binary was created
            if [ ! -f evalAdmix ]; then
                echo "ERROR: evalAdmix binary not found after make"
                ls -la
                exit 1
            fi
            
            echo "Installing evalAdmix to $CONDA_PREFIX/bin"
            mkdir -p $CONDA_PREFIX/bin || {{ echo "Failed to create bin directory"; exit 1; }}
            cp evalAdmix $CONDA_PREFIX/bin/ || {{ echo "Failed to copy evalAdmix"; exit 1; }}
            
            # Verify installation
            if [ ! -f $CONDA_PREFIX/bin/evalAdmix ]; then
                echo "ERROR: evalAdmix not found in $CONDA_PREFIX/bin after installation"
                exit 1
            fi
            
            chmod +x $CONDA_PREFIX/bin/evalAdmix
            cd - || true
            rm -rf $TMPDIR
            echo "evalAdmix installed successfully at $CONDA_PREFIX/bin/evalAdmix"
        else
            echo "evalAdmix already installed at $(command -v evalAdmix)"
        fi
        """

_EVALADMIX_METHODS = ("admixture", "faststructure", "structure")


def _evaladmix_inputs(wildcards):
    method = wildcards.method
    inputs = {
        "bed": rules.vcf_to_plink.output.bed,
        "bim": rules.vcf_to_plink.output.bim,
        "fam": rules.vcf_to_plink.output.fam,
        "install": rules.install_evaladmix.output,
    }
    project = wildcards.project
    k = wildcards.k
    if method == "admixture":
        inputs["qfile"] = rules.admixture.output.Q.format(project=project, k=k)
        inputs["pfile"] = rules.admixture.output.P.format(project=project, k=k)
    elif method == "faststructure":
        inputs["qfile"] = rules.faststructure.output.meanQ.format(project=project, k=k)
        inputs["pfile"] = rules.faststructure.output.meanP.format(project=project, k=k)
    elif method == "structure":
        inputs["qfile"] = rules.structure_summarize_pophelper.output.qmatrix.format(
            project=project, k=k
        )
        inputs["pfile"] = rules.structure_extract_pfile.output.pfile.format(project=project, k=k)
    else:
        raise ValueError(f"Unknown evalAdmix method {method!r}")
    return inputs


rule evaladmix:
    """
    Run evalAdmix for ADMIXTURE, fastStructure, or STRUCTURE results.
    """
    input:
        unpack(_evaladmix_inputs),
    output:
        corres = "results/{project}/{method}/evaladmix/{project}.{method}.K{k}.corres",
    wildcard_constraints:
        method = "|".join(_EVALADMIX_METHODS),
    log:
        "logs/{project}/evaladmix_{method}.K{k}.log",
    benchmark:
        "benchmarks/{project}/evaladmix_{method}.K{k}.txt",
    params:
        plink_prefix = "results/{project}/filtered_data/{project}.biallelic_snps_thinned",
        output_prefix = lambda wildcards, output: str(output.corres),
    conda:
        "../envs/evaladmix.yaml",
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"],
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"],
    shell:
        """
        if [ "{wildcards.method}" = "structure" ]; then
            set -e
            mkdir -p $(dirname {output.corres})
            tr '\t' ' ' < {input.qfile} > results/{wildcards.project}/structure/evaladmix/{wildcards.project}.structure.K{wildcards.k}.Q.tmp
            evalAdmix \
                -plink {params.plink_prefix} \
                -fname {input.pfile} \
                -qname results/{wildcards.project}/structure/evaladmix/{wildcards.project}.structure.K{wildcards.k}.Q.tmp \
                -o {params.output_prefix} \
                -P {threads} \
                > {log} 2>&1
            rm -f results/{wildcards.project}/structure/evaladmix/{wildcards.project}.structure.K{wildcards.k}.Q.tmp
            if [ ! -f {params.output_prefix}.txt ] && [ ! -f {output.corres} ]; then
                echo "ERROR: evalAdmix did not create output file" >&2
                echo "Expected: {output.corres} or {params.output_prefix}.txt" >&2
                ls -la $(dirname {output.corres})/ || true
                exit 1
            fi
            if [ -f {params.output_prefix}.txt ] && [ ! -f {output.corres} ]; then
                mv {params.output_prefix}.txt {output.corres}
            fi
        else
            evalAdmix \
                -plink {params.plink_prefix} \
                -fname {input.pfile} \
                -qname {input.qfile} \
                -o {params.output_prefix} \
                -P {threads} \
                > {log} 2>&1
        fi
        """

rule structure_extract_pfile:
    """
    Extract P file (ancestral frequencies) from STRUCTURE output.
    This is a simplified extraction - for accurate results, a more sophisticated parser
    would extract actual allele frequencies from STRUCTURE output files.
    """
    input:
        structure_runs = lambda wildcards: expand(
            "results/{project}/structure/{project}.structure.K{k}.R{r}_f",
            project=wildcards.project,
            k=wildcards.k,
            r=range(1, config["projects"][wildcards.project]["parameters"]["structure"].get("replicates", 1) + 1)
        )
    output:
        pfile = "results/{project}/structure/evaladmix/{project}.structure.K{k}.P"
    log:
        "logs/{project}/structure_extract_pfile.K{k}.log"
    benchmark:
        "benchmarks/{project}/structure_extract_pfile.K{k}.txt"
    conda:
        "../envs/r-pophelper.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"]
    script:
        "../scripts/extract_structure_pfile.R"

_EVALADMIX_PLOT_LABELS = {
    "admixture": "ADMIXTURE",
    "faststructure": "fastStructure",
    "structure": "STRUCTURE",
}


def _evaladmix_plot_inputs(wildcards):
    method = wildcards.method
    project = wildcards.project
    k = wildcards.k
    inputs = {
        "corres": rules.evaladmix.output.corres.format(
            project=project, method=method, k=k
        ),
        "indpopdata": rules.generate_popdata.output.indpopdata,
        "visfuns": "workflow/scripts/visFuns.R",
    }
    if method == "admixture":
        inputs["qfile"] = rules.admixture.output.Q.format(project=project, k=k)
    elif method == "faststructure":
        inputs["qfile"] = rules.faststructure.output.meanQ.format(project=project, k=k)
    elif method == "structure":
        inputs["qfile"] = rules.structure_summarize_pophelper.output.qmatrix.format(
            project=project, k=k
        )
    else:
        raise ValueError(f"Unknown evalAdmix method {method!r}")
    return inputs


rule plot_evaladmix:
    """
    Plot evalAdmix correlation matrix for an ancestry method.
    """
    input:
        unpack(_evaladmix_plot_inputs),
    output:
        pdf = "results/{project}/{method}/evaladmix/plots/{project}.{method}.K{k}.evaladmix.pdf",
        rds = "results/{project}/{method}/evaladmix/plots/{project}.{method}.K{k}.evaladmix.rds",
    wildcard_constraints:
        method = "|".join(_EVALADMIX_METHODS),
    log:
        "logs/{project}/plot_evaladmix_{method}.K{k}.log",
    benchmark:
        "benchmarks/{project}/plot_evaladmix_{method}.K{k}.txt",
    params:
        method = lambda wildcards: _EVALADMIX_PLOT_LABELS[wildcards.method],
        k = lambda wildcards: wildcards.k,
        width = lambda wildcards: _project_param_inches(wildcards.project, ("evaladmix", "width"), 25.4),
        height = lambda wildcards: _project_param_inches(wildcards.project, ("evaladmix", "height"), 22.86),
    conda:
        "../envs/r-plot.yaml",
    threads: 1
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["default"]["runtime"],
    script:
        "../scripts/plot_evaladmix.R"


