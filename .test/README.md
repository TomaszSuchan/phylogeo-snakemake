Small Doc_WestCarp subset for CI.

- 8 individuals from Doc_BAR, Doc_BBR, Doc_CHL, Doc_SMO (2 each)
- 20 reference-mapped loci from the ipyrad `.loci`
- The VCF holds the 59 variable sites of those loci. 54 rows were rebuilt from the alignment
  with a placeholder depth of 20, so read depths are not real.

`config.yaml` has every analysis off, `config_all.yaml` every analysis on (dry-runs only), and
`config_filters.yaml` is run for real by `check_filters.sh`, which compares the results with
vcftools and bcftools. CI runs all three.

Not for biological analysis or publication.
