# Tests

`data/` holds a small Doc_WestCarp subset: 8 individuals from 4 populations and 20 loci with 59
variable sites. 54 VCF rows were rebuilt from the alignment with a placeholder depth of 20, so
read depths are not real. Not for biological analysis or publication.

## Quick tests

```bash
pytest .test -v
```

They run on GitHub after every push and take under a minute. They need snakemake, bcftools,
vcftools, vcfpy, pandas, numpy, scipy and pytest, but no other software used by the analyses. They check that

- the workflow can be planned with every analysis on (`config_all.yaml`) and each thinning strategy,
- it continues after the checkpoints, which a plain dry-run does not show,
- MAC, MAF and missing data filters are correct for diploids, tetraploids and mixed ploidy,
- filtering and QC tables agree with vcftools and bcftools (`check_filters.sh`, `config_filters.yaml`),
- old setting names and diploid-only analyses of polyploids stop with a message.

## Full run

This installs all environments (about 15 GB) and really runs every analysis except IQ-TREE on
simulated data with short settings. It took 45 minutes on 4 cores. Run it by hand after larger changes; it is
too big for GitHub. The simulation needs msprime.

```bash
mkdir -p .test/full
python .test/simulate_rad.py .test/full/sim
snakemake --cores 8 --use-conda -k --configfile .test/config_full.yaml
```

## Validation

`validation/` holds the code that compares the results of the analyses with simulated truth; see its README.
