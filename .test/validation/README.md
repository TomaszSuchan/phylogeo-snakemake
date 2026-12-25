# Validation

The code behind the numbers in the manuscript: simulated data with a known history are analysed with
the workflow, and the results are compared with the truth. This is not part of the automatic tests,
because it installs all programs and takes a few hours.

| Script | Question | Time |
|---|---|---|
| `../simulate_rad.py` | simulates RAD data in ipyrad format: 48 individuals, 6 sites, 2 regions; diploid, tetraploid or mixed | 1 min |
| `ipyrad_calls.py` | rewrites polyploid genotypes as ipyrad writes them, without dosage | 1 s |
| `config.yaml` | settings of the workflow for all datasets | |
| `check_structure.py` | compares every analysis with the simulated history | 1 min |
| `check_neighbornet.R` | the same for the NeighborNet network | 10 s |
| `simulate_inbreeding.py`, `check_roh.py` | is F_ROH correct for known inbreeding, with errors and fewer loci? | 1 min |
| `check_ne.py` | how many individuals do GONE2 and currentNe2 need? | 10 min |
| `check_rare_variants.py` | what does a MAC or MAF filter do to diversity? | 10 s |
| `check_haplotypes.py` | what does ipyrad's limit of two haplotypes remove in polyploids? | 30 s |
| `simulate_gene_flow.py`, `gene_flow.yaml`, `check_gene_flow.py` | does `fstats` find gene flow, and only where there was some? | 1 h |
| `check_programs.py` | shows two silent errors of other programs that the workflow avoids | 10 s |

`check_structure.py` needs only result tables. To save time, plots can be left out by naming the tables as targets.

`results.txt` has the output of all scripts, the numbers used in the manuscript. Everything uses fixed random seeds, so the simulated data are the same every time. Programs with
several threads can differ in the last digits.

## Commands

From a folder outside the repository; `REPO` is the path of the repository. The simulations need
msprime and numpy, the checks numpy and pandas.

```bash
cp -r $REPO/workflow $REPO/config $REPO/data .
sed -i 's/BURNIN *100000/BURNIN 2000/; s/NUMREPS *200000/NUMREPS 2000/' data/mainparams

# 1. Simulate
V=$REPO/.test/validation
python $REPO/.test/simulate_rad.py data/diploid 1500        # 1,500 loci on each of 3 chromosomes
python $REPO/.test/simulate_rad.py data/tetraploid 150 4
python $REPO/.test/simulate_rad.py data/mixed 150 2,4
for name in tetraploid mixed; do
    python $V/ipyrad_calls.py data/$name.vcf > data/${name}_ipyrad.vcf
    cp data/$name.loci data/${name}_ipyrad.loci
done

# 2. Analyse
snakemake --cores 8 --use-conda -k --configfile $V/config.yaml

# 3. Compare with the truth
python $V/check_structure.py results/*
Rscript $V/check_neighbornet.R results/{diploid,tetraploid,mixed,tetraploid_ipyrad,mixed_ipyrad}  # needs igraph
python $V/check_programs.py results/diploid

# 4. Separate experiments
python $V/simulate_inbreeding.py inbreeding && python $V/check_roh.py inbreeding
python $V/check_ne.py ne .snakemake/currentne2/currentne2 .snakemake/gone2/gone2
python $V/check_rare_variants.py
python $V/check_haplotypes.py

# 5. Gene flow
for i in 0 1 2 3 4; do
    python $V/simulate_gene_flow.py data/none$i none $i
    python $V/simulate_gene_flow.py data/ancestral$i ancestral $i
done
python $V/simulate_gene_flow.py data/pulse0 pulse
python $V/simulate_gene_flow.py data/hybrid0 hybrid
cp data/none0.popmap.txt data/gene_flow.popmap.txt; cp data/none0.popdata.txt data/gene_flow.popdata.txt
snakemake --cores 8 --use-conda -k --configfile $V/gene_flow.yaml
python $V/check_gene_flow.py results/{none,pulse,hybrid,ancestral}?
```
