# EMU-PCA: EM-PCA for ultra-low coverage sequencing data (Rosemeis/emu)
# Uses PLINK binary files; outputs .eigvecs (tab-sep with #FID IID PC1...) and .eigvals
# https://github.com/Rosemeis/emu

rule emu_pca:
    input:
        bed = rules.vcf_to_plink.output.bed,
        bim = rules.vcf_to_plink.output.bim,
        fam = rules.vcf_to_plink.output.fam
    output:
        emupca_eigenvectors = "results/{project}/emupca/{project}.emupca.eigvecs",
        emupca_eigenvalues = "results/{project}/emupca/{project}.emupca.eigvals"
    log:
        "logs/{project}/emu_pca.log"
    benchmark:
        "benchmarks/{project}/emu_pca.txt"
    params:
        eig = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("EMU", {}).get("eig", 2),
        eig_out = lambda wildcards: config["projects"][wildcards.project]["parameters"].get("EMU", {}).get("eig_out", 10),
        output_prefix = "results/{project}/emupca/{project}.emupca",
        bfile_prefix = lambda wildcards, input: input.bed.replace(".bed", "")
    conda:
        "../envs/emu-pca.yaml"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["emupca"]["threads"]
    resources:
        mem_mb = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["emupca"]["mem_mb"],
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["resources"]["emupca"]["runtime"]
    shell:
        """
        emu --bfile {params.bfile_prefix} \
            --eig {params.eig} \
            --eig-out {params.eig_out} \
            --threads {threads} \
            --out {params.output_prefix} &> {log}
        """
