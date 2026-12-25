# phylogeo-snakemake

Snakemake pipeline for population genetics and phylogeographic data analysis from ipyrad output (`.vcf` and `.loci` files).

### How software is installed

Most tools run in per-rule conda environments defined in `workflow/envs/*.yaml`. With `--use-conda`, Snakemake creates those environments in `.snakemake/conda/` (hashed by the YAML contents) before jobs are submitted. Environments use **conda-forge** and **bioconda** only.

A few R packages are not on conda and are installed once by dedicated rules from CRAN or GitHub (for example `mapmixture`, `elevatr`, `alstructure`, `tess3r`, `conStruct`). Those rules run inside the conda env from the matching YAML, then call `install.packages()` or `remotes::install_github()` as needed.

Always use **mamba** as the conda frontend (`--conda-frontend mamba`): it solves environments faster and with less memory than plain `conda`.

**HPC note:** Snakemake builds missing conda environments on the machine that runs the Snakemake driver (often the login node). Some solves (for example `pixy`) can hit login-node memory limits and fail at `Solving environment...` with no clear error. If that happens, create environments on a compute node first, then launch the workflow from the login node as usual:

```bash
# 1) On a compute node with enough RAM and walltime
srun --partition=plgrid --account=your-cpu-account --mem=32G --cpus-per-task=4 --time=120:00 bash
cd phylogeo-snakemake
source /path/to/miniforge3/bin/activate snakemake   # or your snakemake env

snakemake --conda-create-envs-only \
  --use-conda --conda-frontend mamba \
  --configfile config/your_project.yaml

# 2) Back on the login node — envs already exist
exit

# 3) run the snakemake pipeline as usula from the login node

snakemake --executor slurm \
  --default-resources slurm_account=your-cpu-account slurm_partition=plgrid runtime=300 \
  --cores 48 --jobs 300 \
  --use-conda --conda-frontend mamba \
  --configfile config/your_project.yaml
```

On scratch filesystems with inode quotas, run `conda clean -a -y` periodically; conda package caches and many Snakemake envs each hold thousands of files.

## Cloning

This repository uses a git submodule. Clone with:

```bash
git clone --recurse-submodules https://github.com/TomaszSuchan/phylogeo-snakemake.git
```

If you already have a clone without the submodule:

```bash
git submodule update --init --recursive
```

## Inputs

- **Main configuration**: pass explicitly with `--configfile` (e.g. `config/config.yaml`)
- **Per-project ipyrad output**: `<ipyrad_prefix>.vcf` or `<ipyrad_prefix>.vcf.gz`, and (for pixy, genome_scan, and tree analyses) `<ipyrad_prefix>.loci`  
  - `ipyrad_prefix` is defined per project in `config/config.yaml` under `projects.<project_name>.ipyrad_prefix`
- **Population map (individual → population)**: `data/popmap.txt`
- **Population metadata with coordinates** (optional but required for map-based analyses): `data/popdata.txt`
- **STRUCTURE run parameters** (optional, if `structure` analysis is enabled): `data/mainparams`, `data/extraparams`

## Configuration

All settings are in `config/config.yaml` (or a study-specific file passed with `--configfile`). At parse time the workflow deep-merges three parameter layers for each project (later wins): shipped defaults from `config/config.yaml`, the top-level `parameters` block of the config file you pass, and that project's own `parameters` block (including any YAML `<<:` merge-key content). Project-specific paths, analysis flags, and overrides live under `projects.<project_name>`.


**Config path notation:** In this README, settings are cited with dot paths that mirror `config/config.yaml`. Global defaults use `parameters.<section>.<key>` (for example `parameters.tess3.method`). Project-specific overrides use `projects.<project_name>.<key>` (for example `projects.MyProject.samples`). Analysis enable flags live under `projects.<project_name>.analyses.<method>`. In Snakefile code the same values are read as `config["parameters"][...]` or `config["projects"][...]`.

**Figure settings:** widths and heights are in centimetres everywhere. `parameters.plot_defaults` sets the size, resolution and font sizes of every figure. To change one analysis, set the same key in its own block, for example `parameters.pixy.plot.width`. Figure types shared by several analyses have a block of their own: `map_background`, `choose_k_plot`, `qc_histogram`, `pca_plot`, `map_facet_plot` and `barplot_facet_plot`.

Start by copying the commented `my_study` template in `config/config.yaml`, then edit only the values that differ from the defaults. A minimal project looks like this:

```yaml
projects:
  MyProject:
    ipyrad_prefix: "data/myproject"
    analyses:
      pcaone: true
      pixy: false
      structure: false
    parameters:
      <<: *global_params
      popmap: "data/myproject.popmap.txt"
      popdata: "data/myproject.popdata.txt"
      vcf_filtering:
        f_missing: 0.2
```

In this example, `MyProject` receives the merged shipped + file + project parameters; only the paths and `vcf_filtering` block shown differ from the inherited defaults. Partial section overrides (e.g. only `f_missing` under `vcf_filtering`) keep sibling keys from the same section via deep merge, not only from YAML anchors.

### Choosing Project Inputs

- `projects.<project_name>.ipyrad_prefix`: path prefix before the extension. If this is `data/myproject`, the workflow looks for `data/myproject.vcf` or `data/myproject.vcf.gz`; pixy, genome-scan, and tree analyses also need `data/myproject.loci`.
- `projects.<project_name>.samples`: optional comma-separated sample IDs used to subset the whole project before filtering. Omit it or leave it empty to use all samples in the VCF.
- `parameters.popmap`: two-column individual-to-population file. Use this when you only need population assignment.
- `parameters.popseparator`: separator used to parse population names from sample IDs when no `popmap` is available.
- `parameters.popdata`: richer metadata table used for maps, grouping, colors, labels, and stratified summaries. Required columns are `Site`, `Lat`, and `Lon`; additional columns can be used by parameters such as `parameters.pca_plot.color_by`, `parameters.pixy.group_by`, `parameters.mapmixture.group_by`, and `parameters.amova.strata`.

Column names are matched exactly, including spelling and case. If `popdata` contains `Region`, use `Region`, not `region`.

### Choosing Analyses

Per-project analysis flags include `structure`, `faststructure`, `admixture`, `evaladmix`, `tess3`, `snmf`, `alstructure`, `construct`, `treemix`, `fstats`, `dapc`, `spca`, `winpca`, `pcaone`, `pcaone_emu`, `pcaone_miss`, `emupca`, `gen_dist`, `pcoa`, `neighbornet`, `mapi`, `pixy`, `genome_scan`, `relatedness`, `roh`, `amova`, `iqtree`, `iqtree_trimal`, `iqtree_robust`, `njtree`, `rapidnj_snp`, `fineradstructure`, `popgenstats`, `gone2`, `currentne2`, and `stairwayplot2`. Set a flag to `true` to request that module's final outputs. Flag names are checked against the `ANALYSES` list in `workflow/Snakefile`: an unknown flag stops the workflow and names the closest valid flag.

Some flags need companion settings:

- `evaladmix` needs at least one of `admixture`, `faststructure`, `structure`, or `pcaone` also enabled.
- `parameters.ploidy` (default `2`) is the ploidy of the samples. See [Ploidy](#ploidy) for what to set and which analyses can be used.
- `tess3`, `construct`, `dapc` maps, `spca`, `mapi`, population maps, ancestry maps, pixy maps, and other geographic outputs need `popdata` with usable coordinates.
- `gen_dist` is required for `pcoa`, `mapi`, and NeighborNet distance inputs; the workflow requests needed distance files automatically when those modules are enabled.
- `pixy`, `genome_scan`, `iqtree`, `iqtree_trimal`, `iqtree_robust`, and `njtree` need the original ipyrad `.loci` file. Tree analyses build a concatenated alignment from `.loci` restricted to samples in `samples_to_keep.txt`.
- `genome_scan` needs `parameters.genome_scan.population_column`, `parameters.genome_scan.pop1`, and `parameters.genome_scan.pop2`.
- `amova` needs a non-empty `parameters.amova.strata` list.
- `fstats` tests populations given by `parameters.fstats.population_column`. D and f-branch are calculated only if `parameters.fstats.outgroup` is set.
- `treemix` groups samples by `parameters.treemix.population_column`, which must be a column in `indpopdata.txt` such as `Site` or a metadata column from `popdata`.

### Which data each analysis uses

Every analysis reads one of these files. All of them contain the samples left after `samples`, relatedness filtering and `max_ind_missing`. Files are in `results/<project>/filtered_data/`.

| File | Variants | Used by |
|---|---|---|
| `allsites.vcf.gz` | variant and invariant sites, optional `f_missing`; MAC and MAF only with `allsites_polymorphic_filter` (`allsites.filtered.vcf.gz`) | `pixy`, `genome_scan`, `stairwayplot2` |
| `filtered.vcf.gz` | variable sites after `f_missing`, MAC and MAF | `roh`, `fineradstructure`, `amova`, `gone2`, `currentne2`, Weir-Cockerham statistics in `popgenstats` |
| `biallelic.vcf.gz` | biallelic SNPs of `filtered.vcf.gz` | `gen_dist`, `pcoa`, `neighbornet`, `mapi`, `winpca`, `fstats`, dosage-based statistics in `popgenstats` |
| `analysis_snps.vcf.gz` | SNPs of `biallelic.vcf.gz` after `thinning_strategy` | `structure`, `faststructure`, `admixture`, `evaladmix`, `snmf`, `alstructure`, `tess3`, `construct`, `dapc`, `spca`, `pcaone`, `pcaone_emu`, `pcaone_miss`, `emupca`, `treemix`, `relatedness`, `rapidnj_snp` |
| `.loci` alignment | whole loci, no variant filters | `iqtree`, `iqtree_trimal`, `iqtree_robust`, `njtree` |

`analysis_snps.bed/.bim/.fam` and `analysis_snps.str` are the PLINK and STRUCTURE exports of `analysis_snps.vcf.gz`.

### Choosing Resources

Resources are configured under `parameters.resources`. Each block uses:

- `parameters.resources.<module>.threads` (and similarly `mem_mb`, `runtime`). Example fields:

- `parameters.resources.<module>.threads`: CPU cores requested by the rule.
- `parameters.resources.<module>.mem_mb`: memory in megabytes.
- `parameters.resources.<module>.runtime`: walltime in minutes, especially useful for cluster executors.

Override resources per project when your dataset is larger or your cluster has different limits. Expensive modules commonly needing adjustment include `structure`, `construct`, `pixy`, `pcaone`, `iqtree`, `fineradstructure`, and `genome_scan`.

## Ploidy

### What to set

| Data | `parameters.ploidy` |
|---|---|
| Diploids | `2` (default) |
| Haploids, including haploids or inbred lines written as `0/0` and `1/1` | `1` |
| Polyploids from a caller that writes copy numbers (`0/0/0/1`) | their ploidy; the highest one if it differs between samples |
| Polyploids from ipyrad | `2`, and see the warnings below |

The setting does not tell the workflow what the plants really are. It must describe the genotypes in the VCF. ipyrad calls every sample as a diploid: AAAB, AABB and ABBB all become `0/1`, and nothing in the VCF shows that the sample is a polyploid. Find out the ploidy before calling genotypes, for example by flow cytometry.

To list the ploidies written in a VCF:

```bash
bcftools query -f '[%SAMPLE\t%GT\n]' your.vcf.gz | awk -F'\t' '$2 !~ /\./ {n = split($2, a, "[/|]"); c[$1 "\t" n "x"]++} END {for (i in c) print i "\t" c[i]}' | sort
```

### Polyploids called as diploids (ipyrad)

**Change the relatedness filter first. It is on by default and removes unrelated polyploids**, because extra heterozygotes look like shared ancestry to KING. In a simulated tetraploid dataset it kept 2 of 48 individuals. Set `relatedness_filtering.king_threshold: 0.354` to remove only clones (47 of 48 kept, correct), or `enabled: false`.

**Change these ipyrad settings before the assembly:**

- `max_alleles_consens`: set it to the ploidy, for example `4`; with mixed ploidy to the highest one. It limits the haplotypes of an individual at a whole locus, not the alleles at a SNP. With the default of `2`, simulated tetraploids lost 21% of their loci, and the remaining loci had 33% fewer heterozygous sites, because the most variable loci are lost.
- `max_Hs_consens` and `max_shared_Hs_locus`: consider higher values. They remove loci with many heterozygous sites, which can be real in polyploids.

This matters although most analyses use only biallelic SNPs: in 99% of the lost cases, the individual had at most two alleles at every SNP. The settings do not give polyploid genotypes. ipyrad still calls bases as in a diploid, so keep `parameters.ploidy: 2`. The limits also remove merged gene copies (paralogs), so higher values let more of them through. Compare assemblies with both settings if you can.

### Which analyses can be used, and how reliable they are

The table is based on simulated data with known history: 48 individuals, 6 sites in 2 regions, about 450 loci. The code is in `.test/validation/`. "Good" means that the simulated regions or values were recovered. Above `ploidy: 2` the workflow stops at start-up if an analysis marked "stops" is on.

| Analysis | Polyploids, copy numbers known | Polyploids called as diploids |
|---|---|---|
| `structure` | good, also for mixed ploidy | good; with mixed ploidy, clusters at higher K partly follow ploidy |
| `snmf` | good; stops if ploidy is mixed | good; **with mixed ploidy the third cluster was ploidy, not a population** |
| `tess3`, `alstructure`, `dapc` | good; stop if ploidy is mixed | good |
| `admixture`, `faststructure` | stops | good |
| `gen_dist`, `pcoa` | good, also for mixed ploidy | good; distances correlate with the true ones at r = 0.96-0.99 |
| `spca` | good, also for mixed ploidy | good |
| `amova` | good; percentages depend on ploidy, so do not compare them between ploidies | the same |
| `construct` | good, also for mixed ploidy; run long chains and check that they agree | regions separated at K = 3, not always at K = 2 |
| `neighbornet`, `mapi`, `treemix` | good, also for mixed ploidy; NeighborNet lost up to two of six sites when ploidy was mixed | the same |
| `njtree` | separates the regions but **not the sites**, because heterozygous positions are left out; use `neighbornet` instead | the same |
| `iqtree`, `iqtree_trimal`, `iqtree_robust` | allowed, but not run on polyploids yet | not tested |
| `pcaone` | stops | good |
| `emupca`, `winpca`, `evaladmix`, `rapidnj_snp`, `fineradstructure`, `fstats` | stops | not tested against known values |
| `relatedness` and the KING filter | stops | **wrong**, except for finding clones |
| `popgenstats`, `pixy`, `genome_scan`, `roh`, `stairwayplot2`, `gone2`, `currentne2` | stops | **do not use**: they need copy numbers. F<sub>IS</sub> was -0.45 where 0 is right |

### Samples of different ploidy in one project

- Diploids are further from each other than tetraploids are, only because fewer allele copies are sampled (0.125 against 0.098 within sites). This alone is not population structure.
- Compare every cluster and every ordination axis with ploidy before calling it a population.
- Polyploids called as diploids have more heterozygotes than diploids, so mixing them with diploids is the riskiest case. Use it only for the main groups.

Clones among polyploids are pairs with a Kosman distance near zero in `gen_dist/<project>.kosman_distance.tsv`. They can be left out with `samples`.

## Running

Use conda/mamba for all rules (`--use-conda --conda-frontend mamba`). See **How software is installed** above if environment creation fails on the login node.

Local or interactive run:

```bash
snakemake --configfile config/config.yaml --use-conda --conda-frontend mamba
```

On HPC, specify the executor and resources:

```bash
snakemake --configfile config/config.yaml --executor slurm --cores 10 \
  --default-resources slurm_account=plgapollo2-cpu slurm_partition=plgrid \
  --use-conda --conda-frontend mamba --jobs 10
```

Other useful flags: `--rerun-incomplete`, `--rerun-triggers mtime`. Add `-n` for a dry-run.

Optional: set strict channel priority once in your conda installation:

```bash
conda config --set channel_priority strict
```

## Tests

`pytest .test` checks the workflow in under a minute, and GitHub runs it after every push. `.test/README.md` describes the tests and a full run of all analyses on simulated data.

## Workflow

### Preprocessing and Filtering Pipeline

The pipeline applies filtering steps in the following order:

#### 1. Initial VCF Processing
- **Sort VCF**: Sort, compress, and index ipyrad VCF output
- **Index VCF**: Create index file for sorted VCF

#### 2. Sample Subsetting (Optional)
- **User-defined sample subset**: If `projects.<project_name>.samples` is provided (comma-separated list), only those samples are retained. Use this to run the whole workflow on selected individuals; because it happens before all filters, downstream summaries only see the retained samples.
- **Parameter path**: `projects.<project_name>.samples`
- **Type**: STRING (comma-separated sample IDs)

#### 3. Relatedness Filtering (Optional)
- **KING-based filtering**: Filter related/clonal individuals using plink2 KING method
- **Parameters** (from `parameters.relatedness_filtering`):
  - `parameters.relatedness_filtering.enabled` <BOOLEAN>: Enable/disable relatedness filtering (default: `true`). Keep it on when close kin could bias PCA, ancestry clustering, allele frequencies, or diversity summaries.
  - `parameters.relatedness_filtering.king_threshold` <FLOAT>: KING kinship threshold for filtering (default: `0.0884`, equivalent to PI-HAT > 0.2, 2nd-degree relatives)
    - Common values: `0.354` (duplicates/twins), `0.177` (1st-degree), `0.0884` (2nd-degree), `0.0442` (3rd-degree). Lower values are stricter and remove more distant relatives.
  - `parameters.relatedness_filtering.mac` <INTEGER>: Minimum minor allele count of SNPs used by KING (default: `2`). `1` filters out sites with no variation, `2` also removes singletons. It works like `vcf_filtering.mac`, but is a separate setting because KING runs first, on all individuals.
  - `parameters.relatedness_filtering.group_by` <LIST[STRING]>: List of columns from popdata to group barplots by (default: `["Site"]`). If the key is missing, no grouped barplots are made. These columns must exist in `indpopdata`.
- **Output**: Retained samples in `filtered_data/<project>.samples_to_keep.txt` plus the KING table. Relatedness-only removals are written to `stats_samples/<project>.samples_removed_relatedness.txt` and categorised in `<project>.relatedness_filtered_samples.txt`, with barplots `plots/<project>.removed_individuals_by_<group>.pdf`. The combined exclusion list (relatedness + individual missingness) is `stats_samples/<project>.samples_removed.txt` and is summarised in `methods.md`.

#### 4. Individual Missingness Filtering (After Relatedness)
- **Filter**: Drop individuals whose genotype missingness exceeds `parameters.vcf_filtering.max_ind_missing` (computed on the post-relatedness sample set).
- **Parameters**:
  - `parameters.vcf_filtering.max_ind_missing` <FLOAT>: Max allowed per-individual missingness (default: `1.0` = keep all). Example: `0.75` removes samples missing >75% of genotypes.
- **Output**: `filtered_data/<project>.samples_after_ind_missing.txt` (downstream keep list), `stats_samples/<project>.imiss_filter_report.tsv`, and removals in `stats_samples/<project>.samples_removed_imiss.txt`. Those removals are compiled into `samples_removed.txt` and named in `methods.md`.

#### 5. Site Missing Data Filtering (After Individual Missingness)
- **Variant-level missing data filter**: Applied after relatedness and individual-missingness filtering
- **Parameters** (from `parameters.vcf_filtering`):
  - `parameters.vcf_filtering.f_missing` <FLOAT>: Maximum missing data threshold for variant filtering (default: `1.0`)
    - Variants missing in > `f_missing` proportion of samples are filtered out
    - `1` keeps all variants, `0.5` keeps variants genotyped in at least half of samples, and `0` removes variants with any missing data. Lower values are stricter and reduce missingness but also reduce SNP count. This is a site-level filter that drops poorly-genotyped loci, not rare alleles. 
- **Note**: If `f_missing >= 1`, site missing-data filtering is skipped. The same threshold is also applied to the all-sites VCF used by pixy / genome scan / Stairway when enabled.

#### 6. MAC, MAF and biallelic filtering
- **MAC and MAF**: applied together with `f_missing`, so every analysis of variants gets them. The minor allele count is the number of copies that are not the most common allele. This works for any ploidy and for sites with more than two alleles.
- **Biallelic**: a separate step after MAC and MAF, only for tools that cannot use more than two alleles.
- **All-sites VCF**: `pixy`, `genome_scan` and `stairwayplot2` measure rare variants, so MAC and MAF do not apply to them unless `allsites_polymorphic_filter` is on.
- **Parameters** (from `parameters.vcf_filtering`):
  - `parameters.vcf_filtering.mac` <INTEGER>: Minimum minor allele count (default: `2`). `1` filters out sites with no variation, `2` also removes singletons. In polyploids this counts allele copies, so one tetraploid can carry two. Private allele counts, allelic richness, Ho and He in `popgenstats` depend on this value, so compare them only between data sets filtered in the same way.
  - `parameters.vcf_filtering.maf` <FLOAT>: Minimum minor allele frequency (default: `0`, i.e. no MAF filter). `0.01` is a light filter; `0.05` focuses on common variants.
  - `parameters.vcf_filtering.allsites_polymorphic_filter` <BOOLEAN>: When true, apply `mac` and `maf` to the variable sites of the all-sites VCF too. Invariant sites are always kept. Default: `false`, because these filters bias π, θ, Tajima's D and the site frequency spectrum.
- **How minor allele count (MAC) works**: all `mac` settings keep sites with MAC >= the set value. MAC counts copies of the allele, not individuals. A diploid carries two copies:

  | Allele found in | Copies | Name | `mac: 2` | `mac: 3` |
  |---|---|---|---|---|
  | one heterozygote (`0/1`) | 1 | singleton | removed | removed |
  | one homozygote (`1/1`) | 2 | private doubleton | kept | removed |
  | two heterozygotes | 2 | doubleton | kept | removed |
  | one homozygote + one heterozygote | 3 | – | kept | kept |

  In diploids, `mac: 2` therefore keeps alleles found in only one individual if it is homozygous. `mac: 3` removes them all, but also removes alleles shared by exactly two heterozygotes. The minor allele can be REF or ALT.
- **Order of the MAC filters**: each step counts the samples present at that point.
  1. `relatedness_filtering.mac` (default `2`): all individuals, before relatives are removed. Only affects which SNPs KING uses.
  2. `vcf_filtering.mac` (default `2`): individuals left after the relatedness and individual missingness filters.
  3. `gone2_currentne2_common.mac` (default `2`): each population separately, on sites that already passed `vcf_filtering.mac`.
- **Effect of sequencing data on MAC**: missing genotypes add no copies, so a doubleton with one carrier not genotyped counts as a singleton. Allele dropout, common in RAD-seq, and low coverage can make a heterozygote look homozygous, so a true singleton can count as a private doubleton and pass `mac: 2`.
- **Ledger**: `stats_vcf/<project>.filter_ledger.tsv` records filter settings and sample/site counts used by `methods.md`.

#### 7. VCF Thinning (One SNP per RAD Fragment)
- **Thinning / LD-pruning strategy**: Controlled by `parameters.thinning_strategy`:
  - `"thinning"`: Select one SNP per RAD fragment to ensure unlinked markers (default)
  - `"ld_pruning"`: Perform LD-based pruning using `plink` (see LD pruning parameters below)
  - `"none"`: Keep all biallelic SNPs without thinning or pruning
  - Most population structure workflows should use `"thinning"` or `"ld_pruning"` to reduce correlations among SNPs.
- **Parameters for `"thinning"`** (from `parameters.vcf_thinning`):
  - `parameters.vcf_thinning.min_coverage` <INTEGER>: Minimum number of samples with data at a locus (default: `0`). Increase it when selected SNPs should be broadly represented across samples.
  - `parameters.vcf_thinning.method` <STRING>: SNP selection method - `random`, `max_coverage`, or `weighted` (default: `max_coverage`). `max_coverage` picks the best-covered SNP per RAD fragment; `weighted` favours better-covered SNPs without always taking the maximum.
  - `parameters.vcf_thinning.ties` <STRING>: How to handle tied coverage values - `first` or `random` (default: `random`). `random` avoids systematic first-SNP bias; `first` is reproducible if input order is stable.
  - `parameters.vcf_thinning.ns_tag` <STRING>: VCF INFO field tag for number of samples with data (default: `NS`)
  - `parameters.vcf_thinning.id_pattern` <STRING>: Regex pattern to extract RAD fragment ID from variant names (default: `loc(\d+)_`). Change it if your VCF IDs do not use ipyrad-style locus IDs.
  - `parameters.vcf_thinning.seed` <INTEGER>: Random seed for `random` and `weighted` selection and for `random` ties (default: `42`). A fixed seed gives the same thinned VCF on every rerun; change it to draw a different SNP set.
- **Parameters for `"ld_pruning"`** (from `parameters.ld_pruning`):
  - `parameters.ld_pruning.r2` <FLOAT>: \(r^2\) threshold for LD pruning (default: `0.2`). Lower values are stricter and keep fewer, more independent SNPs.
  - `parameters.ld_pruning.window_size` <INTEGER>: Physical window size in kilobases (default: `50`). PLINK2 compares pairs only within this distance and only on the same chromosome, then advances the window by one variant. It rejects any other step when the window is in kilobases. On a de novo ipyrad VCF each locus is its own short contig, so a window of this size covers that locus and does not pair SNPs from different loci.
- **Key outputs** (per project, under `results/<project>/filtered_data/`):
  - `.../{project}.filtered.vcf.gz`: variable sites after `f_missing`, MAC and MAF
  - `.../{project}.biallelic.vcf.gz`: biallelic SNPs (before thinning / LD pruning)
  - `.../{project}.analysis_snps.vcf.gz`: the final SNP set, whatever the strategy
  - `.../{project}.analysis_snps.bed/.bim/.fam`: the same SNPs in PLINK format

#### 8. Format Conversion
- **PLINK format**: Export the final analysis VCF to PLINK format (`.bed/.bim/.fam`)
- **Structure format**: Export the final analysis VCF to Structure format (`.str`)
- **Missing data filtered PLINK files**: Generate PLINK files filtered by missing data thresholds defined in `parameters.PCAone.miss` for PCAone robustness analysis
  - Output PLINK prefixes are written under `results/<project>/filtered_data/`

#### Summary of Filtering Order
1. Sort and index input VCF
2. (Optional) Subset to user-specified samples
3. (Optional) Filter related individuals using KING method
4. (Optional) Filter individuals by missingness (`parameters.vcf_filtering.max_ind_missing`)
5. Filter variants by site missingness (`f_missing`), MAC and MAF (`mac`, `maf`)
6. Keep biallelic SNPs, for tools that need them
7. Apply thinning / LD-based pruning strategy (`parameters.thinning_strategy`)
8. Export to various formats (PLINK, Structure)
9. (For PCAone) Generate additional VCFs filtered by multiple missing data thresholds

### VCF statistics, missingness, and sequencing depth

- **Inputs**: the original, filtered and final analysis VCFs from the preprocessing pipeline
- **Outputs** (per project, under `results/<project>/stats_vcf/`):
  - `original/`: missingness tables (`*.imiss`, `*.lmiss`), sequencing-depth tables, summary stats, and histograms for the original (subset) VCF
  - `filtered/`: the same set of files for the post-filtering, pre-thinning VCF
  - `analysis/`: the same set of files for the final analysis VCF
- **VCF summary (`*.vcf_stats.txt`)**: chromosome / RAD-locus / variant / sample counts, plus SNPs-per-locus distribution.
- **Locus length (`loci/*.loci_length_stats.txt`)**: from the ipyrad `.loci` file (restricted to `samples_to_keep`). Reports alignment width (padded `len(seq)`, usually constant within a locus) and effective length (non-gap / non-N bases), which varies among individuals at the same locus; includes per-locus min/median/max effective length and within-locus range.
- **Sequencing depth outputs**:
  - `*.idepth`: per-individual mean depth (same layout as `vcftools --depth`), useful for identifying low-coverage samples
  - `*.ldepth.mean`: per-site mean depth (same layout as `vcftools --site-mean-depth`), useful for identifying poorly covered or unusually high-depth loci
  - `*.depth_summary.txt`: combined report with overall mean depth across called genotypes, per-individual and per-site mean-depth summaries, and counts below common depth thresholds (`<3`, `<5`, `<10`) or above high depth (`>100`)
- **Reporting guidance**: use the overall mean depth across called genotypes as the headline sequencing-depth value in methods, and inspect per-individual and per-site summaries separately because low-depth samples and low-depth loci have different biological and QC implications.

### Analysis modules and tools descriptions

The sections below summarise all analysis modules currently implemented in the workflow. Each entry focuses on what the tool does, what data it uses, and which parameters users usually need to choose.

The input of each module is listed in [Which data each analysis uses](#which-data-each-analysis-uses). "Final analysis VCF" below means `analysis_snps.vcf.gz`.

### Population structure and ancestry

**STRUCTURE** uses Bayesian clustering to estimate ancestry proportions and infer the number of genetic clusters (`K`). It uses the STRUCTURE-format export of the final analysis VCF together with `data/mainparams` and `data/extraparams`. `parameters.k_values` is the candidate K range: `K=1` means no subdivision, while larger values allow more clusters. Start broad enough to include plausible structure, inspect model-choice summaries, then narrow if needed. `parameters.structure.replicates` is the number of independent runs per K; more replicates help detect unstable runs and improve consensus Q matrices, but runtime scales roughly linearly.

**fastStructure** is a faster variational-Bayesian alternative to STRUCTURE for ancestry estimation across multiple `K` values. It uses the PLINK export of the final analysis VCF and the same `parameters.k_values` logic as STRUCTURE. `parameters.faststructure.tol` controls convergence tolerance; smaller values ask for stricter convergence and can increase runtime. `parameters.faststructure.prior` can be `"simple"` for a general-purpose prior or `"logistic"` when ancestry is expected to vary with covariates.

**ADMIXTURE** estimates ancestry proportions by maximum likelihood and reports cross-validation error for model choice across `K`. It uses the PLINK export of the final analysis VCF. The main parameter is `parameters.k_values`; include a wide enough range to bracket the likely number of clusters, then use the CV-error and downstream biological interpretation to choose which K values to present.

**sNMF** estimates ancestry proportions by sparse non-negative matrix factorisation (Frichot et al. 2014), implemented in the LEA R package, and is included as a fast, IBD-robust complement to STRUCTURE/ADMIXTURE. It uses the final analysis VCF and `indpopdata.txt`; genotypes are converted to an LEA `.geno` file (alternate-allele dosage `0..ploidy`, missing genotypes coded `9` and handled natively). Because sNMF fits ancestry and ancestral allele frequencies by regularised least squares rather than by an explicit Hardy-Weinberg/linkage-equilibrium likelihood, it is robust to departures from those assumptions — in particular the continuous allele-frequency gradients created by isolation by distance (IBD), which can lead likelihood-based clustering to over-split clinal variation into spurious discrete clusters. It runs once per value in `parameters.k_values`. `parameters.snmf.repetitions` sets the number of independent runs per K; sNMF's least-squares optimisation can reach different local optima, so several runs are fit and the one with the lowest cross-entropy is kept (the default of `10` follows the LEA vignette). `parameters.snmf.alpha` is the regularisation parameter on ancestry coefficients: larger values (e.g. `100`) penalise overfitting and are recommended for small or noisy SNP sets, so it is worth comparing a few values. `parameters.snmf.tolerance` and `parameters.snmf.iterations` map to the `snmf()` convergence tolerance and maximum iterations. The number of ancestral populations is chosen from the **cross-entropy criterion** (Alexander & Lange 2011), computed on a masked fraction of held-out genotypes set by `parameters.snmf.percentage` (default `0.05`): the workflow fits all `parameters.k_values`, summarises cross-entropy across repetitions, and produces an Evanno-style cross-entropy-versus-K plot in which the best-supported K is the minimum or the point where cross-entropy plateaus. `parameters.snmf.seed` fixes the random seed for reproducibility, and `parameters.resources.snmf.threads` sets the number of CPUs passed to `snmf()`. Outputs include per-K Q matrices, per-K and summary cross-entropy tables, the cross-entropy choose-K plot, and mapmixture barplots (always) and pie maps (when `popdata` coordinates are available), using the same shared `mapmixture` / `parameters.map_background` styling as the other ancestry methods. Unlike tess3r and conStruct, sNMF is **non-spatial**: pair it with tess3r/conStruct when you want an explicitly spatial view, and use sNMF when you want a fast non-spatial ancestry estimate that remains stable under IBD.

**ALStructure** estimates the same PSD admixture model (ancestry proportions `Q` and ancestral allele frequencies `P`) as STRUCTURE/ADMIXTURE, but fits it with the likelihood-free algorithm of Cabreros & Storey (2019): it first estimates the low-dimensional latent subspace spanned by the ancestry matrix from the spectrum of a bias-corrected genotype covariance matrix, then recovers `P` and `Q` by alternating least squares. Because this is a deterministic spectral procedure rather than MCMC (STRUCTURE) or block-relaxation EM (ADMIXTURE), it has **no random restarts to compare and no local-optima/convergence problems**, and it is comparatively robust to **unbalanced sampling** (very uneven sample sizes across populations bias STRUCTURE-type likelihoods but affect the subspace estimate far less). It is the same model family as SCOPE but installs as a pure-R package (`StoreyLab/alstructure`, fetched once by the `install_alstructure` rule), so it needs no compiler or external binary. It uses the final analysis VCF and `indpopdata.txt`; genotypes are converted to alternate-allele dosages (`0..ploidy`) and missing values are imputed internally by per-locus means. The distinctive feature is **native K estimation**: `estimate_d()` (Leek 2011) estimates the number of ancestral populations from the rank of the latent subspace, and the workflow also writes the latent-subspace eigenvalue scree across `parameters.k_values` and plots it (the elbow corroborates the `estimate_d` value) — so K selection is built into the method rather than requiring a separate cross-validation sweep. `parameters.alstructure.svd_method` is `"base"` (exact) or `"truncated_svd"` (faster on very large SNP sets); `parameters.alstructure.tolerance` and `parameters.alstructure.max_iters` control ALS convergence; `parameters.alstructure.order_method` (`"ave_admixture"` or `"var_explained"`) sets the cluster ordering; `parameters.alstructure.seed` fixes the ALS initialisation for reproducibility. ALStructure requires at least two latent populations (`estimate_d` enforces `d >= 2` and the factorisation collapses at `d = 1`), so `K = 1` in `parameters.k_values` is skipped automatically (as for DAPC). Ancestry is fit once per remaining value in `parameters.k_values`, with outputs comprising the `estimate_d` choose-K table and eigenvalue plot, per-K Q matrices, and mapmixture barplots (always) and pie maps (when `popdata` coordinates exist), using the same shared `mapmixture`/`parameters.map_background` styling as the other ancestry methods. Use ALStructure when you want a fast, deterministic, convergence-stable ancestry estimate with an automatic K estimate; it pairs naturally with sNMF (least-squares, IBD-robust) and ADMIXTURE (likelihood, CV-error K) as a methodological triangulation, and with tess3r/conStruct for an explicitly spatial view.

**evalAdmix** evaluates the fit of ancestry models by calculating correlations of residuals after ADMIXTURE, fastStructure, or STRUCTURE inference. It uses the same PLINK export of the final analysis VCF together with the corresponding `Q` matrix, and the bias-corrected estimator (`-method corrected`), which does not need the `P` matrix. With `pcaone` enabled, the same evaluation is applied to the PCA: the panel for `K` shows the correlations left after the first `K - 1` principal components, so it can be read next to the ancestry panel for the same `K` and used to judge how many components carry population structure. `K` values above `PCAone.PCnum + 1` are skipped. It has no main numeric parameter in `config.yaml`; use it when you want residual-correlation diagnostics to check whether an inferred admixture model adequately captures covariance among individuals.

**mapmixture** is the shared geographic visualisation layer for ancestry analyses. It uses ancestry coefficients from STRUCTURE, fastStructure, ADMIXTURE, sNMF, ALStructure, tess3r, conStruct, and DAPC together with `indpopdata.txt` to generate population pie-chart maps and barplots. `parameters.mapmixture.pie_size`, `parameters.mapmixture.pie_border`, and `parameters.mapmixture.pie_opacity` control ancestry pies on maps; `parameters.mapmixture.structure_colors` assigns colours to ancestry components, so provide at least as many colours as the largest K you plot. For barplots, `parameters.mapmixture.group_by` selects one or more `indpopdata.txt` columns used to label/group individuals. Each of those columns can set `sort_order` (an explicit list of that column's values) and `sort_by` (a metadata column used only when `sort_order` is empty). `parameters.mapmixture.site_order` still overrides that order. Ancestry colours come only from `parameters.mapmixture.structure_colors`, a list applied in cluster order, because the populations that share a cluster change with K. Shared map appearance comes from `parameters.map_background`: `parameters.map_background.basemap` chooses simple/Natural Earth/elevation backgrounds, `parameters.map_background.crs` defines map coordinates, `parameters.map_background.width`/`height`/`dpi` control output size, and `parameters.map_background.arrow`/`scalebar` control cartographic decorations.

**tess3r** estimates spatial ancestry coefficients with geographically constrained non-negative matrix factorisation. It uses the final analysis VCF and `indpopdata.txt`, requires coordinates, and runs once per value in `parameters.k_values`. Genotypes are converted from VCF GT fields to alternate-allele dosage matrices (0..`ploidy`, compatible with the lfmm layout described in the [tess3r vignette](https://bcm-uga.github.io/TESS3_encho_sen/articles/main-vignette.html)). `parameters.tess3.method` selects the fitting algorithm (`"projected.ls"` is the fast default; `"qp"` is mainly a slower sensitivity check). `parameters.tess3.replicates`, `parameters.tess3.max_iteration`, and `parameters.tess3.tolerance` map to `tess3()` arguments `rep`, `max.iteration`, and `tolerance`. The choose-K run fits all `parameters.k_values` in one call and produces an Evanno-style score plot: by default it summarises training RMSE (`mask: 0`, `crossvalid: false`, `crossentropy: false`, matching `plot.tess3()` defaults); set `parameters.tess3.mask > 0` and `parameters.tess3.crossvalid: true` for masked cross-validation RMSE, or `parameters.tess3.crossentropy: true` to plot cross-entropy instead. Interpolated ancestry surfaces use tess3r's `plot.tess3Q` / `ggtess3Q` defaults unless overridden: `parameters.tess3.map_method` (`"map.max"` or `"map.all"`), `parameters.tess3.interpolation_knots` (`FieldsKrigModel(10)`), and an interpolation grid derived from shared `parameters.map_background` `width`/`height`/`dpi` (rx = width×dpi/10, ry = height×dpi/10). The workflow produces three map styles per K: mapmixture pie maps (shared `parameters.map_background` styling), base-R tess3r interpolation PDFs, and ggplot maps that overlay `ggtess3Q` on the mapmixture basemap (`parameters.tess3.plot.point_size` controls sample markers). `parameters.resources.tess3.threads` controls OpenMP cores. Outputs also include per-K Q matrices, cross-entropy tables, tess3r native max-cluster PNGs, and barplots.

**conStruct** models spatial population structure by allowing covariance to decay continuously with geography rather than assuming strictly discrete clusters. It uses the final analysis VCF and `indpopdata.txt`, and it requires geographic metadata. It uses `parameters.k_values` for layer counts. `parameters.construct.n_chains` sets the number of independent MCMC chains and `parameters.construct.n_iterations` sets the number of iterations per chain. The conStruct package's own defaults are `1` chain and `1000` iterations; this pipeline deliberately uses larger values — `2` chains and `50000` iterations — because at least two chains are needed to assess convergence (a single chain cannot be checked against another) and more iterations are generally required to describe the posterior surface well, especially with more genotyped samples. These are still only safer starting points: you should examine the model output to assess convergence and increase `parameters.construct.n_iterations` further (and/or run more chains) if convergence is poor. **Warning:** conStruct is computationally heavy and should be run on a small, aggressively thinned SNP set (roughly 1,000-5,000 loci); for RADseq or whole-genome data, thin the markers down specifically for conStruct (and use tess3r on the fuller set for visualisation) or runtimes and memory can become prohibitive. Geographic coordinates and the pairwise distance matrix are taken from `indpopdata` automatically. Layer-proportion maps and barplots use the same shared `mapmixture` / `parameters.map_background` styling as STRUCTURE, ADMIXTURE, tess3r, and DAPC.

Use conStruct when the main question is whether apparent ancestry components remain after accounting for isolation by distance (IBD). This is the key distinction from spatial ancestry methods such as tess3r: tess3r regularizes ancestry coefficients toward spatially smooth solutions, whereas conStruct explicitly models distance-decay of relatedness within each layer and uses extra layers only when the data contain covariance not explained by geography alone. In taxa with strong continuous IBD, ADMIXTURE/STRUCTURE-like approaches can split the ends of a sampling range into different clusters and label central samples as admixed; conStruct is designed to diagnose that artifact by comparing spatial and non-spatial fits, cross-validation scores, and per-layer covariance contributions. In fragmented systems with real barriers, conStruct and spatial ancestry maps should often support similar biological structure, but conStruct gives a more defensible basis for choosing `K`.

conStruct is computationally much heavier than tess3r-style spatial NMF because its Bayesian covariance model evaluates relationships among samples during MCMC. A practical use case is roughly tens to a few hundred individuals and a representative LD-pruned or thinned SNP set, often around 1,000-5,000 loci. For RADseq or whole-genome datasets with many more markers, thin aggressively for conStruct, then use tess3r on the fuller SNP set for visualization, sensitivity checks, or genome scans.

After running the analysis, inspect the per-parameter and posterior-probability trace plots to diagnose MCMC performance: a well-mixed chain looks "fuzzy", whereas a trend that has not plateaued means the chain has not converged and should be run longer (increase `parameters.construct.n_iterations`), and a chain that jumps between two or more levels signals a multi-modal posterior. Also compare the multiple independent chains (`parameters.construct.n_chains`): they should converge on similar parameter estimates and posterior probabilities — if runs disagree but their posterior probabilities are indistinguishable that indicates true multi-modality, while a subset of runs with consistently higher posterior probability indicates the others are mixing poorly. Finally, watch for "homogeneous minimum layer membership" (HMLM), where all samples show suspiciously similar admixture in one layer; this is driven by missing data (e.g. RADseq allelic dropout), so if you see it, reduce missingness by dropping poorly genotyped samples or loci.

**DAPC** (Discriminant Analysis of Principal Components) provides multivariate clustering and assignment based on the final analysis VCF. `parameters.k_values` defines the cluster counts tested. DAPC itself is fit only for `K>=2`, because a discriminant analysis needs at least two groups. The BIC curve also includes `K=1`, the single-group baseline, computed on the same retained PCA axes. `parameters.dapc.n_pca` is the number of PCA axes retained before discrimination: too few can miss structure, while too many can overfit noise. At most a third of the individuals is used, as adegenet advises, so small datasets use fewer axes than the default 50. `parameters.dapc.n_da` is the number of discriminant axes retained, usually bounded by K minus one. `parameters.dapc.criterion` controls automatic cluster selection; `"diffNgroup"` is a practical default when criterion curves are not obvious.

**sPCA** (Spatial PCA, adegenet 2.1.x) ordinates individuals using axes that combine genetic variance with spatial autocorrelation (Moran's eigenvector maps). It requires spatial metadata in `indpopdata.txt` and follows the [adegenet sPCA tutorial](https://adegenet.r-forge.r-project.org/files/tutorial-spca.pdf) for global/local tests, score plots, and loading plots. `parameters.spca.n_pca` optionally reduces the genotype matrix before sPCA (`null` uses all loci). `parameters.spca.nfposi` and `parameters.spca.nfnega` set retained global and local axes: positive/global axes describe broad clines, while negative/local axes describe fine-scale patches; tune them from the eigenvalue plots. `parameters.spca.type` chooses the neighbour graph: type `1` Delaunay is a flexible default, type `6` K-nearest neighbours needs `k`, and type `5` distance bands need `d1`/`d2`. `parameters.spca.nperm` controls spatial tests; with `999`, the smallest possible p-value is about `0.001`. `parameters.spca.plot.color_by`, `parameters.spca.plot.pc_max`, and `parameters.spca.plot.loading_threshold` control score/loadings plots, while `parameters.spca.map` controls point size, opacity, and score colours on repo-style maps.

**WinPCA** runs windowed principal component analysis along chromosomes with WinPCA 1.3. It is intended for **reference-mapped** assemblies with chromosome-scale contigs (de novo `.loci` projects are skipped). The module reads the unthinned biallelic SNP VCF in place and does **not** subset the VCF per chromosome. Contigs are chosen automatically from SNP density (`parameters.winpca.min_snps`, default `1000`) unless `parameters.winpca.chromosomes` lists explicit contig names. Windowing uses `parameters.winpca.window_size` and `parameters.winpca.increment` in base pairs by default (`parameters.winpca.snp_windows: true` switches to SNP-count windows with `--x`). MAF filtering and polarisation follow `parameters.winpca.min_maf` and `parameters.winpca.polarize`. Interactive **HTML** plots (self-contained plotly) are written per chromosome and, when at least two contigs pass selection, as genome-wide summaries under `results/{project}/winpca/`. Sample colours use `parameters.winpca.color_by` on `indpopdata.txt`; optional `parameters.winpca.colors` supplies `Group:RRGGBB` pairs, and `parameters.winpca.numeric: true` passes `--n` for continuous colouring.

**OrientAGraph** infers a population graph with optional migration edges from population allele counts using TreeMix-compatible inputs and outputs. It uses the final analysis VCF and `indpopdata.txt`; `parameters.treemix.population_column` selects the metadata column used to group individuals into populations. The converter writes the standard TreeMix `ref,alt` allele-count matrix per population, along with a `.clust` file, retained SNP positions, and a population label mapping. `parameters.treemix.migration_edges` lists the `-m` values to run, `parameters.treemix.k` controls the SNP block size (`-k`), and `parameters.treemix.root`, `parameters.treemix.global`, and `parameters.treemix.seed` are passed through to OrientAGraph when set. Set `parameters.treemix.root` to a real outgroup/population label from `treemix.populations.tsv` for final analyses; leaving `parameters.treemix.root` unset (`null`) is mainly for exploratory unrooted runs. Multi-population `-root` lists are only valid when those populations form a clade in the estimated tree. The pinned bioconda build is OrientAGraph **1.1** (the binary still reports itself as 1.0; 1.2 is not on conda). `parameters.treemix.mlno` is a boolean: `true` (default) passes `-mlno`, `false` omits it. `parameters.treemix.allmigs` is likewise boolean (`false` by default); set `true` only for small datasets because exhaustive migration-edge search can be very slow. `parameters.treemix.bootstrap` is an opt-in support workflow, not part of default graph fitting: set `parameters.treemix.bootstrap.enabled: true`, choose final `parameters.treemix.bootstrap.migration_edges` such as `[3]`, and use `parameters.treemix.bootstrap.replicates: 100` for final support checks. Each bootstrap job passes `-bootstrap` once with an independent deterministic seed, then the workflow summarizes final likelihoods and migration-edge support across replicates. Plot outputs include original TreeMix `plot_tree()` graph PDFs, original `plot_resid()` residual PDFs, an OptM migration-edge selection table/plot, a simple likelihood-by-migration-count summary plot, and optional bootstrap likelihood/support summaries. `parameters.treemix.optm.method` selects the OptM method (`Evanno`, `linear`, or `SiZer`), `parameters.treemix.optm.replicates` controls independent runs per `m` for OptM, and `parameters.treemix.plot` controls plot dimensions and resolution. Following Fitak (2021), OptM is most informative with multiple independent runs per migration-edge count (for example `10+` for final analyses) and more than three usable migration-edge levels; if higher requested `m` runs cannot add additional edges, the workflow falls back to a likelihood summary and reports requested versus achieved migration counts.

**fstats** tests for gene flow between populations. All statistics use `biallelic.vcf.gz`; standard errors come from a jackknife over `parameters.fstats.n_blocks` blocks of consecutive SNPs, so linked SNPs are allowed, and p values are corrected for the number of tests. Results are in `results/<project>/fstats/`.

- **f3** (`fstats.f3.tsv`), for every population and every pair of others: a negative f3 shows that the target population is a mixture related to the two sources. A positive f3 does not exclude a mixture, because later drift hides it. It is most useful for recent, balanced mixtures such as contact zones. Needs three populations and no outgroup.
- **f4** (`fstats.f4.tsv`), for every set of four populations: of the three ways to pair them, the one that fits best is tested. If even this one differs from zero, no tree without gene flow fits. The test does not say with certainty which of the four populations exchanged genes. Needs no outgroup.
- **D and f4-ratio** (`fstats.dtrios.tsv`), only with `parameters.fstats.outgroup`: `P1` and `P2` are relatives in the tree, and a significant D means that `P2` and `P3` share more alleles than expected. `f4_ratio` estimates the share of the genome that came from gene flow. `D_min` is the lowest D of the three possible trees; if it is significant too, the result does not depend on the tree.
- **f-branch** (`fstats.fbranch.tsv`), only with an outgroup: one gene flow event makes many trios significant. This matrix assigns the excess sharing to a branch of the tree (row) and a population (column).

The outgroup has to have split off before all other populations and must not have exchanged genes with them. It can be a population of the same species. The tree for D and f-branch is a neighbour-joining tree of f2 distances, or a rooted Newick file with the population names in `parameters.fstats.tree`. Strong gene flow can distort the tree, so compare it with other evidence. f3 and f4 come from ADMIXTOOLS 2, D and f-branch from Dsuite; both are installed from GitHub on the first run.

### Ordination and genetic distances

**PCAone** performs principal component analysis on the PLINK export of the final analysis VCF and is intended as the main fast PCA implementation for large SNP matrices. `parameters.PCAone.PCnum` controls how many PCs are calculated, while `parameters.pca_plot.pc_max` controls how many axes are plotted in pairwise combinations. `parameters.PCAone.SVD_method` selects the PCA algorithm: `3` is full SVD and accurate for smaller datasets, `2` is PCAone's randomized window-based method for large datasets, and `0`/`1` are faster approximate methods. `parameters.pca_plot.color_by` lists metadata columns used to colour/facet plots, and `parameters.pca_plot.colors` provides a manual categorical palette. PCAone additionally writes SNP loadings (`--printv`) to `{project}.PCA.loadings`. Full SVD writes one loading column per sample; the joined table `{project}.PCA.loadings.tsv` keeps only the leading `parameters.PCAone.PCnum` axes (columns `snp_id`, `chrom`, `pos`, `PC1`…`PC{PCnum}`) so you can see which SNPs drive each requested axis; sort by the absolute value of a given `PC` column to rank the most influential markers for that axis. The `chrom`/`pos` values are taken from the analysis VCF (not the PLINK `.bim`), because the PLINK export uses `--allow-extra-chr 0` and flattens every non-integer contig name to `0`; the VCF keeps the real chromosome (e.g. `LR999934.1`) and position.

From this table the workflow derives two convenience summaries over those same `parameters.PCAone.PCnum` PCs: `{project}.PCA.loadings.ranked_per_PC.tsv` lists every SNP ranked by `|loading|` within each PC (a `rank` column gives the within-PC order, so a simple `rank <= N` filter recovers any "top N"), and `{project}.PCA.loadings.axis_assignment.tsv` assigns every SNP to the single PC on which its `|loading|` is largest. Both carry `loading`, `abs_loading`, and `loading_sq` (`= loading²`), where `loading_sq` is the fraction of that PC's variance carried by the SNP (squared loadings sum to 1 across all `M` SNPs, so the per-SNP average is `1/M`). PCAone loadings are normalised so that `Σ loading² = 1` per PC; consequently a SNP contributing the "average" (uninformative) amount has `|loading| ≈ 1/√M`, which is also the null standard deviation of the loadings. As a rough guide, markers with `|loading|` below `1/√M` are not meaningfully driving the axis, while clear drivers sit in the tail above roughly `3–4 × 1/√M`. These are descriptive cutoffs, not significance tests, and LD between nearby RAD SNPs inflates neighbouring loadings.

**PCAone with EMU** uses the EMU mode within PCAone to model missing genotypes during PCA. It uses the same inputs and output structure as standard PCAone, but is preferable when missingness is substantial and should be handled during ordination rather than by prior filtering. It uses the same `parameters.PCAone.PCnum` and `parameters.pca_plot` settings as PCAone. `parameters.PCAone.EMU_SVD_method` selects the SVD method for EMU mode (`0`–`2`; do not use full SVD `3` here). The default is **`2`** (window-based randomized SVD / winSVD), which is stable and fast for typical RAD datasets; `0` (IRAM in-core) can segfault on some inputs.

**PCAone with missing-data thresholds** repeats PCAone after creating separate SNP datasets filtered at each value in `parameters.PCAone.miss`. This allows explicit sensitivity analysis of ordination results to marker missingness. Each threshold is run independently, so long `miss` lists multiply runtime and result sets.

**EMU-PCA** runs the standalone `emu` program rather than PCAone's internal EMU mode. It is intended for low-coverage or uncertainty-prone genotype data where expectation-maximisation-based PCA is preferred. It uses the PLINK export of the final analysis VCF and the same plotting family as PCAone. `parameters.EMU.eig` is the number of PCs used to estimate the missing genotypes (about K − 1), `parameters.EMU.eig_out` is the number of PCs written, and `parameters.pca_plot` controls colours and plotted axis combinations.

**Genetic distances** are computed from all biallelic SNPs (`biallelic.vcf.gz`), because distance-based methods do not need unlinked markers. Genotypes are twice the frequency of the alternate allele within the individual: `0`, `1`, `2` in diploids and `0`, `0.5`, `1`, `1.5`, `2` in tetraploids. The Kosman-Leonard distance is the share of allele copies that differ, averaged over the SNPs genotyped in both individuals. For biallelic SNPs it is the same as the p-distance. NeighborNet uses it. The Euclidean distance replaces missing genotypes by the mean of the SNP and is used by MAPI. The average squared distance is the squared Euclidean distance divided by the number of SNPs.

**PCoA** performs principal coordinates analysis on each of the three distance matrices and reuses the same plotting system as PCAone for colored, labeled, missingness-based, and faceted ordinations. `parameters.pca_plot.pc_max` controls plotted axis combinations, `parameters.pca_plot.color_by` selects metadata columns for colouring/faceting, and `parameters.pca_plot.colors` supplies categorical colours. On Euclidean distances PCoA is the same as a PCA, so it is also the PCA for polyploids.


### Genetic diversity, relatedness, and demographic summaries

**Pixy** calculates unbiased estimates of nucleotide diversity (`pi`), Watterson's θ (`watterson_theta`), Tajima's D (`tajima_d`), genetic differentiation (`FST`), and sequence divergence (`dXY`) using both variant and invariant sites extracted from the original ipyrad `.loci` file rather than from the downstream SNP-only VCFs. The all-sites VCF keeps every `INFO/INVARIANT` row. `parameters.vcf_filtering.allsites_polymorphic_filter` is off by default; set it to `true` to apply `mac` and `maf` to polymorphic rows only. It uses the project keep-list after sample filtering plus grouping information from `indpopdata.txt`. `parameters.pixy.stats` chooses which statistics to compute: `pi` is within-population diversity, `watterson_theta` is the segregating-site mutation-rate estimator, `tajima_d` contrasts π and θW, `fst` is relative differentiation, and `dxy` is absolute divergence. `parameters.pixy.window_size` sets genomic window size; smaller windows give finer but noisier resolution, while larger windows smooth estimates. `parameters.pixy.bootstrap_replicates` controls uncertainty estimates. `parameters.pixy.group_by` defines the metadata columns used as pixy populations; include `Site` if you want per-site pi summaries and geographic pi maps. Each grouping column can set `sort_order` (an explicit list of that column's values), `sort_by` (a metadata column used only when `sort_order` is empty), and `colors` for the bar fills. Summary files recompute each genome-wide statistic from summed window components rather than averaging per-window values (`pi` and `dXY` from `count_diffs` / `count_comparisons`; `FST` from `--fst_components`; `watterson_theta` from `raw_watterson_theta` / `no_sites`; `tajima_d` with `--tajima_components`) and bootstrap confidence intervals by resampling windows and recomputing the same ratios. `parameters.pixy.fst_types` chooses the FST estimators. pixy supports `wc` (Weir–Cockerham; the default) and `hudson` (Hudson 1992). List one or both; each estimator is written to its own `pixy_<type>_fst` summary and heatmap. Nei is not available in pixy. `parameters.genome_scan.fst_type` selects the single estimator for the genome-scan FST track (`wc` by default). When `pi`, `watterson_theta`, and `tajima_d` are all enabled, a combined three-panel barplot is also written.

**Genome scan** performs sliding-window analyses of `FST`, `pi`, and `dXY` between two user-defined groups. It uses an invariant-site VCF reconstructed from the original ipyrad data, together with `indpopdata.txt`, to identify samples whose `parameters.genome_scan.population_column` value matches `parameters.genome_scan.pop1` or `parameters.genome_scan.pop2`; these values must exactly match metadata entries. The workflow subsets the invariant-site VCF to those two groups, creates a two-population popmap, and runs `pixy` on the reduced dataset, so samples outside the focal comparison are excluded. `parameters.genome_scan.window_size_fst`, `parameters.genome_scan.window_size_pi`, and `parameters.genome_scan.window_size_dxy` set statistic-specific window sizes; FST often uses smaller windows than pi/dXY in the default config. Note that for de novo RAD data each locus is a short, independent contig with no inter-locus ordering, so these "sliding windows" are effectively per-RAD-locus statistics rather than a true genomic scan; genomic-position interpretation (e.g. clustering of differentiation peaks) only applies when loci are mapped to a reference genome.

**Relatedness** estimates pairwise kinship using multiple estimators. Yang et al. Ajk (`vcftools --relatedness`), Manichaikul kinship (`vcftools --relatedness2`), PLINK `--genome` PI_HAT, and the R `related` package (Queller & Goodnight \(R_{xy}\)) are run **within each level** of `parameters.relatedness_stratum.population_column`. **KING** and **PC-Relate** run on the **full sample**. Network plots are written under `results/<project>/relatedness/plots/` for each method (`relatedness_network`, `relatedness2_network`, `genome_network`, `coancestry_network`, `king_network`, `pcrelate_network`), coloured by `parameters.relatedness.plot.color_by`. Stratified plots pool within-stratum pairs only; KING and PC-Relate plots can include cross-stratum pairs.

**ROH** uses `bcftools roh` to identify runs of homozygosity and summarises them across individuals and groups. It uses `filtered.vcf.gz` together with `indpopdata.txt`. This un-thinned set is used deliberately: ROH detection relies on the density of consecutive genotypes along each RAD locus, so thinning to one SNP per locus would remove the consecutive sites that ROH calling requires. `parameters.roh.group_by` lists metadata columns used to summarise and compare ROH patterns. `parameters.roh.min_length_mb` (default `2`) is the shortest run that counts in F_ROH, plots and tests. Short runs arise by chance between sparse RAD loci: on simulated data with 37 loci per Mb, all runs together overestimated F by 0.08, and runs of at least 2 Mb by 0.002. A run should contain at least 50 loci, so sparser data need a higher value. `roh_summary.txt` gives the median number of loci per run, and `roh_segments.txt` lists all runs with their numbers of SNPs and loci. Long runs show recent inbreeding only. The runs used are classified by length as short (<1 Mb), medium (1-5 Mb) and long (>5 Mb), with generations from G = 100/(2 × cM) at 1 cM/Mb. When `popdata` is configured with coordinates, the workflow also builds a geographic map of mean per-site `F_ROH` using the same map styling as pixy π maps (`parameters.roh.plot.point_size`, `parameters.roh.plot.map_outline`, and shared `parameters.map_background` settings). Note that ROH calling has limited power on de novo RAD data, where each locus is a short, independent contig with no inter-locus ordering; it is most meaningful when loci are mapped to a reference genome so that long runs of consecutive homozygous sites can actually be detected.

**Stairway Plot 2** builds its own folded per-population SFS with easySFS under `results/<project>/stairwayplot2/easysfs/<grouping>/`, then infers past Ne trajectories without a pre-specified demographic model. Steps for the SFS: (1) per-population sample/popmap lists and `--proj` values, (2) `bcftools` subset of biallelic SNPs from the allsites VCF, (3) count of callable sites L, (4) easySFS with `--proj` / `--total-length`. SNPs come from the allsites VCF rather than `biallelic.vcf.gz`. By default that file is not MAC- or MAF-filtered, so rare variants are kept. Set `parameters.vcf_filtering.allsites_polymorphic_filter: true` to keep `INFO/INVARIANT` rows and apply `mac` and `maf` to polymorphic rows only. Populations are defined by `parameters.stairwayplot2.easysfs.group_by` (list or string), with one full analysis tree per grouping column (same idea as pixy). Projection diploids are `project_to_n_diploids` or `min(n, max_project_diploids)`. Each population gets a work directory `results/<project>/stairwayplot2/<grouping>/work/<project>.<population>/`. Scale with `parameters.stairwayplot2.mu` and `year_per_generation`. GONE2/currentNe2 use the same multi-level pattern via `parameters.gone2_currentne2_common.group_by`, writing under `results/<project>/gone2/<grouping>/` and `results/<project>/currentne2/<grouping>/`. Their genotypes are biallelic SNPs from `filtered.vcf.gz`, without one-SNP-per-locus thinning; `parameters.gone2_currentne2_common.mac` (default `1`) is applied only after subsetting to each population, as `MAC > mac` on allele counts recomputed in that population.

**AMOVA** partitions molecular variance across hierarchical levels defined in the metadata. It uses `filtered.vcf.gz` and `indpopdata.txt`. `parameters.amova.strata` should list metadata levels from broad to fine, for example `["Region", "Site"]`; `parameters.amova.nperm` controls permutation tests, with more permutations giving more precise p-values.

### Spatial landscape genetics

**MAPI** (Mapping Averaged Pairwise Information) identifies spatial regions where observed genetic distances are unusually high or low relative to geography. It uses the Euclidean distance matrix and `indpopdata.txt`. `parameters.mapi.n_permutations` controls permutation testing, `parameters.mapi.grid_halfwidth` sets hexagonal grid-cell half-width in metres, and smaller cells give finer but noisier/slower maps. `parameters.mapi.crs_projected` should be suitable for distance calculations in the study area, `parameters.mapi.crs_geographic` describes the input coordinate CRS, and `parameters.mapi.alpha` is the significance cutoff for upper/lower tails. `parameters.mapi.fill_var`, point/tail styling, and tail colours control the final map appearance.

### Phylogenetic and historical inference

**NeighborNet (fastnntr)** infers a split network from the Kosman distance matrix using `fastnntr::run_neighbournet_networkx` (Rust-backed NeighborNet; phangorn is retained for planar coordinates and the reference `plot.networx` figure). Networks are drawn with `tanggle::ggsplitnet()` (the standard phangorn/ggtree split-network renderer), with tip colours from metadata and `geom_tiplab2()` labels; phangorn's reference `plot.networx` figure is also written. `parameters.neighbornet.ordering_method` and `parameters.neighbornet.inference_method` select the fastnntr cycle-ordering and split-weight solvers (defaults: `closest-pair` + `active-set`, matching SplitsTree6-style settings). `parameters.neighbornet.color_by` selects metadata columns used to colour tips; per-column tip colours follow the same `parameters.neighbornet.<column>.colors` pattern as ROH group plots. `parameters.neighbornet.plot.width`, `parameters.neighbornet.plot.height`, and `parameters.neighbornet.plot.dpi` set plot dimensions/resolution. `parameters.neighbornet.plot.linewidth` sets split-network edge width for both the ggsplitnet and phangorn figures (default `0.5`). `parameters.neighbornet.plot.tip_label_size` (ggplot mm; default `2.2`) and `parameters.neighbornet.plot.legend_size` (pt; default `10`) control tip-label and legend text sizes.

**IQ-TREE** performs maximum-likelihood phylogenetic inference from a concatenated alignment built from the ipyrad `.loci` file, restricted to individuals retained in `samples_to_keep.txt` (after sample and relatedness filtering). `parameters.iqtree.model` sets the substitution model; `"MFP"` asks IQ-TREE ModelFinder Plus to choose one. `parameters.iqtree.bootstraps` controls ultrafast bootstrap replicates, where more replicates improve support stability but increase runtime. Rooting uses `parameters.iqtree.outgroup` when provided (single sample or comma-separated sample set), otherwise midpoint rooting is used automatically. `parameters.iqtree.robust-phy` controls the workflow's robust-tree selection, and `parameters.iqtree.support_threshold` is the minimum bootstrap support displayed on plotted trees.

**trimAl + IQ-TREE** adds an alignment-trimming step before phylogenetic inference on that same filtered `.loci` alignment. It uses `trimAl` to remove sites with excessive gaps and then runs IQ-TREE on the trimmed alignment. `parameters.trimal.gt` is the gap threshold: values close to `1` are permissive, while lower values remove columns with more gaps. The downstream tree step uses the same `iqtree` settings.

**njtree** runs [rapidNJ](https://github.com/somme89/rapidNJ) on the same filtered `.loci` alignment (FASTA). It supports nucleotide distance models (`parameters.njtree.distance_model`: `kim` for Kimura 2-parameter, `jc` for Jukes-Cantor) and optional bootstrap replicates (`parameters.njtree.bootstraps`; set to `0` to skip). `parameters.njtree.support_threshold` controls which bootstrap values are shown on the unrooted ggtree plot. Missing and heterozygous positions are treated as missing data, because rapidNJ would count them as differences.

**rapidnj_snp** builds the same kind of tree from `analysis_snps.vcf.gz` instead of the whole loci. Its settings are under `parameters.rapidnj_snp`.

**fineRADstructure** uses `RADpainter` and `fineRADstructure` to infer recent coancestry and hierarchical relationships among individuals from RAD-seq loci. It takes `filtered.vcf.gz` together with `indpopdata.txt`. This set is not thinned and keeps multiallelic sites, so haplotypes are built from all SNPs of a RAD locus. The default `mac: 2` removes singletons. They occur in one chromosome only, so they cannot show which individuals share ancestry. To check their effect on your data, run a second project with `parameters.vcf_filtering.mac: 1`. `parameters.fineradstructure.cluster.mcmc_iterations` controls clustering MCMC length, `parameters.fineradstructure.cluster.burnin` is discarded before summarising the chain, and `parameters.fineradstructure.cluster.thinning` controls how often samples are retained. `parameters.fineradstructure.tree.mcmc_iterations` controls tree-building MCMC. `parameters.fineradstructure.plot.max_indv` and `parameters.fineradstructure.plot.max_pop` cap heatmap size for large datasets. Final coancestry heatmaps are written under `results/<project>/fineradstructure/plots/` (`SimpleCoancestry.pdf`, `PopAveragedCoancestry.pdf`, `PopAveragedCoancestryLabeled.pdf`, plus a `.fineradstructure_plots.rds` object for replotting).

### Population metadata

**Population assignment** is generated automatically from either a user-provided `popmap`, a richer `popdata` table with geographic coordinates and grouping variables, or a `popseparator` that parses population codes from sample names. The main inputs are `parameters.popmap`, `parameters.popdata`, and `parameters.popseparator`, and the main outputs are `results/<project>/indpopdata.txt`, `results/<project>/indpopdata_all.txt`, and `results/<project>/stats_samples/<project>.population_summary.txt`.

**Population maps and summaries** use `indpopdata.txt` and the shared map settings to create descriptive sampling maps. If `popdata` is available, the pipeline can generate `results/<project>/stats_samples/plots/<project>.population_map.pdf` together with tabular summaries of sample counts per population. `parameters.population_map` controls point size/shape/colour and label display (`parameters.population_map.show_points`, `parameters.population_map.show_labels`, `parameters.population_map.label_size`, `parameters.population_map.label_color`, `parameters.population_map.label_fontface`), ggrepel label placement (`parameters.population_map.force`, `parameters.population_map.force_pull`, `parameters.population_map.min.segment.length`, `parameters.population_map.segment.color`, `parameters.population_map.segment.size`), and `parameters.population_map.max.overlaps`, which sets how many overlapping site labels ggrepel keeps: the default `".inf"` shows all labels, while smaller integers suppress crowded labels with more than that many overlaps. Keep `max.overlaps` quoted in YAML — unquoted `.inf` is parsed as floating-point infinity and breaks Snakemake's R script preambles. `parameters.map_boundary` can crop all maps to the same extent, and `parameters.map_background` controls basemap type, CRS, output size, resolution, north arrow, and scale bar.

### Computational resources

Resources per analysis type defined under `parameters.resources`:
- `parameters.resources.<module>.threads` <INTEGER>: Number of CPU cores
- `parameters.resources.<module>.mem_mb` <INTEGER>: Memory allocation in megabytes
- `parameters.resources.<module>.runtime` <INTEGER>: Maximum runtime in minutes