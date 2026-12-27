"""
Write a Methods section (methods.md) for one project.

Everything comes from the run itself: the enabled analyses and their settings, the STRUCTURE
parameter files, the statistics of the filtered datasets and the versions in workflow/envs.
Results such as the best K are not included.

How the text is kept consistent:
  setting("snmf.alpha")     value of parameters.snmf.alpha; a missing setting stops the script
  on("unlinked", "sNMF")    name of a dataset in the text; also puts the analysis into Table 1
  cite("pixy")              citation; also puts the paper into the reference list
  version("pixy")           version from workflow/envs/*.yaml ("- name=1.2" or
                            "# methods_version: name=1.2"); empty when the version is not fixed
"""

import re
import textwrap
from pathlib import Path

analyses = snakemake.params.analyses
parameters = snakemake.params.parameters
project = snakemake.params.project


# ── settings, versions and numbers ───────────────────────────────────────────

def setting(path):
    value = parameters
    for key in path.split("."):
        if not isinstance(value, dict) or key not in value:
            raise KeyError(f"Missing setting: projects.{project}.parameters.{path}")
        value = value[key]
    return value


def read_versions(folder):
    versions = {}
    for path in sorted(Path(folder).glob("*.yaml")):
        for line in path.read_text().splitlines():
            match = re.match(r"\s*(?:-|# methods_version:)\s*([\w.-]+)=([^=><~\s*]+)", line)
            if match:
                versions.setdefault(match[1].lower(), match[2].replace("_", "."))
    return versions


VERSIONS = read_versions(snakemake.params.envs_dir)


def version(name):
    return f" v{VERSIONS[name.lower()]}" if name.lower() in VERSIONS else ""


def num(value):
    """1234 -> 1,234; 1e-05 -> 1 × 10⁻⁵; 0.050 -> 0.05"""
    value = float(value)
    if value and abs(value) < 0.001:
        base, power = f"{value:e}".split("e")
        exponent = str(int(power)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
        base = f"{float(base):g}"
        return f"10{exponent}" if base == "1" else f"{base} × 10{exponent}"
    return f"{value:,.0f}" if value == int(value) else f"{value:g}"


def names(items):
    items = [str(item) for item in items]
    return items[0] if len(items) == 1 else f"{', '.join(items[:-1])} and {items[-1]}"


def integers(values):
    """[1, 2, 3] -> 1–3; [1, 3, 5] -> 1, 3 and 5"""
    values = sorted({int(value) for value in values})
    if len(values) > 2 and values[-1] - values[0] == len(values) - 1:
        return f"{values[0]}–{values[-1]}"
    return names(values)


def columns(path):
    """Metadata columns of a group_by setting, as text."""
    value = setting(path)
    value = [value] if isinstance(value, str) else value
    return names(f"'{column}'" for column in value)


def plural(count, noun):
    return f"{num(count)} {noun}" + ("" if int(count) == 1 else "s")


# ── statistics of the datasets ───────────────────────────────────────────────

def read_vcf_stats(path):
    text = Path(path).read_text()
    return {
        key: int(re.search(rf"^{label}: *(\d+)", text, re.M)[1])
        for key, label in (("snps", "Number of variants"), ("loci", "Number of RAD fragments"),
                           ("individuals", "Number of samples"))
    }


def read_missingness(path):
    """Mean missingness of the individuals in a vcftools .imiss file."""
    header, *rows = [line.split("\t") for line in Path(path).read_text().splitlines()]
    values = [float(row[header.index("F_MISS")]) for row in rows]
    return f"{100 * sum(values) / len(values):.1f}%"


def read_depth(path):
    text = Path(path).read_text()
    match = re.search(r"Per-individual mean depth\nMean: ([\d.]+)\nMedian: \S+\nSD: \S+\nMinimum: ([\d.]+)\nMaximum: ([\d.]+)", text)
    return [f"{float(value):.1f}" for value in match.groups()] if match else None


def read_parameter_file(path):
    return dict(re.findall(r"^\s*#define\s+(\w+)\s+(\S+)", Path(path).read_text(), re.M))


STATS = {
    "all": read_vcf_stats(snakemake.input.vcf_stats_filtered),
    "biallelic": read_vcf_stats(snakemake.input.vcf_stats_biallelic),
    "unlinked": read_vcf_stats(snakemake.input.vcf_stats),
}
MISSINGNESS = {
    "all": read_missingness(snakemake.input.imiss_filtered),
    "biallelic": read_missingness(snakemake.input.imiss_biallelic),
    "unlinked": read_missingness(snakemake.input.imiss_thinned),
}
thinning = setting("thinning_strategy")
DATASETS = {
    "all": "all-SNP dataset",
    "biallelic": "biallelic dataset",
    "unlinked": {"thinning": "unlinked dataset", "ld_pruning": "LD-pruned dataset",
                 "none": "biallelic dataset"}[thinning],
    "sites": "all-sites dataset",
    "alignment": "sequence alignment",
}
used_by = {name: [] for name in DATASETS}


def on(dataset, *labels):
    used_by[dataset] += [label for label in labels if label not in used_by[dataset]]
    return f"the {DATASETS[dataset]}"


# ── references ───────────────────────────────────────────────────────────────

REFERENCES = {
    "admixtools": ("Maier et al. 2023", "Maier, R., Flegontov, P., Flegontova, O., Işıldak, U., Changmai, P. & Reich, D. (2023). On the limits of fitting complex models of population history to f-statistics. *eLife*, 12, e85492. https://doi.org/10.7554/eLife.85492"),
    "admixture": ("Alexander et al. 2009", "Alexander, D.H., Novembre, J. & Lange, K. (2009). Fast model-based estimation of ancestry in unrelated individuals. *Genome Research*, 19, 1655–1664. https://doi.org/10.1101/gr.094052.109"),
    "alstructure": ("Cabreros & Storey 2019", "Cabreros, I. & Storey, J.D. (2019). A likelihood-free estimator of population structure bridging admixture models and principal components analysis. *Genetics*, 212, 1009–1029. https://doi.org/10.1534/genetics.119.302159"),
    "amova": ("Excoffier et al. 1992", "Excoffier, L., Smouse, P.E. & Quattro, J.M. (1992). Analysis of molecular variance inferred from metric distances among DNA haplotypes. *Genetics*, 131, 479–491. https://doi.org/10.1093/genetics/131.2.479"),
    "bcftools": ("Danecek et al. 2021", "Danecek, P. et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience*, 10, giab008. https://doi.org/10.1093/gigascience/giab008"),
    "bcftools_roh": ("Narasimhan et al. 2016", "Narasimhan, V. et al. (2016). BCFtools/RoH: a hidden Markov model approach for detecting autozygosity from next-generation sequencing data. *Bioinformatics*, 32, 1749–1751. https://doi.org/10.1093/bioinformatics/btw044"),
    "benjamini": ("Benjamini & Hochberg 1995", "Benjamini, Y. & Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B*, 57, 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x"),
    "clue": ("Hornik 2005", "Hornik, K. (2005). A CLUE for CLUster Ensembles. *Journal of Statistical Software*, 14(12), 1–25. https://doi.org/10.18637/jss.v014.i12"),
    "construct": ("Bradburd et al. 2018", "Bradburd, G.S., Coop, G.M. & Ralph, P.L. (2018). Inferring continuous and discrete population genetic structure across space. *Genetics*, 210, 33–52. https://doi.org/10.1534/genetics.118.301333"),
    "dapc": ("Jombart et al. 2010", "Jombart, T., Devillard, S. & Balloux, F. (2010). Discriminant analysis of principal components: a new method for the analysis of genetically structured populations. *BMC Genetics*, 11, 94. https://doi.org/10.1186/1471-2156-11-94"),
    "dsuite": ("Malinsky et al. 2021", "Malinsky, M., Matschiner, M. & Svardal, H. (2021). Dsuite – fast D-statistics and related admixture evidence from VCF files. *Molecular Ecology Resources*, 21, 584–595. https://doi.org/10.1111/1755-0998.13265"),
    "easysfs": ("Overcast, easySFS", "Overcast, I. easySFS: a tool for the effective selection of population size projection for construction of the site frequency spectrum. https://github.com/isaacovercast/easySFS"),
    "eems": ("Petkova et al. 2016", "Petkova, D., Novembre, J. & Stephens, M. (2016). Visualizing spatial population structure with estimated effective migration surfaces. *Nature Genetics*, 48, 94–100. https://doi.org/10.1038/ng.3464"),
    "emu": ("Meisner et al. 2021", "Meisner, J., Liu, S., Huang, M. & Albrechtsen, A. (2021). Large-scale inference of population structure in presence of missingness using PCA. *Bioinformatics*, 37, 1868–1875. https://doi.org/10.1093/bioinformatics/btab027"),
    "estimate_d": ("Leek 2011", "Leek, J.T. (2011). Asymptotic conditional singular value decomposition for high-dimensional genomic data. *Biometrics*, 67, 344–352. https://doi.org/10.1111/j.1541-0420.2010.01455.x"),
    "evaladmix": ("Garcia-Erill & Albrechtsen 2020", "Garcia-Erill, G. & Albrechtsen, A. (2020). Evaluation of model fit of inferred admixture proportions. *Molecular Ecology Resources*, 20, 936–949. https://doi.org/10.1111/1755-0998.13171"),
    "evaladmix_corrected": ("van Waaij et al. 2023", "van Waaij, J., Li, S., Garcia-Erill, G., Albrechtsen, A. & Wiuf, C. (2023). Evaluation of population structure inferred by principal component analysis or the admixture model. *Genetics*, 225, iyad157. https://doi.org/10.1093/genetics/iyad157"),
    "evanno": ("Evanno et al. 2005", "Evanno, G., Regnaut, S. & Goudet, J. (2005). Detecting the number of clusters of individuals using the software STRUCTURE: a simulation study. *Molecular Ecology*, 14, 2611–2620. https://doi.org/10.1111/j.1365-294X.2005.02553.x"),
    "fastnnt": ("Newell & McMaster 2025", "Newell, R.J.P. & McMaster, E.S. (2025). Fast-NNT: Fast NeighbourNet Split Trees For Unrooted Phylogenetic Analysis (v0.2.5). Zenodo. https://doi.org/10.5281/zenodo.16907379"),
    "fstatistics": ("Patterson et al. 2012", "Patterson, N. et al. (2012). Ancient admixture in human history. *Genetics*, 192, 1065–1093. https://doi.org/10.1534/genetics.112.145037"),
    "faststructure": ("Raj et al. 2014", "Raj, A., Stephens, M. & Pritchard, J.K. (2014). fastSTRUCTURE: variational inference of population structure in large SNP data sets. *Genetics*, 197, 573–589. https://doi.org/10.1534/genetics.114.164350"),
    "fineradstructure": ("Malinsky et al. 2018", "Malinsky, M. et al. (2018). RADpainter and fineRADstructure: population inference from RADseq data. *Molecular Biology and Evolution*, 35, 1284–1290. https://doi.org/10.1093/molbev/msy023"),
    "finestructure": ("Lawson et al. 2012", "Lawson, D.J., Hellenthal, G., Myers, S. & Falush, D. (2012). Inference of population structure using dense haplotype data. *PLOS Genetics*, 8, e1002453. https://doi.org/10.1371/journal.pgen.1002453"),
    "gone2": ("Santiago et al. 2025", "Santiago, E., Köpke, C. & Caballero, A. (2025). Accounting for population structure and data quality in demographic inference with linkage disequilibrium methods. *Nature Communications*, 16, 6054. https://doi.org/10.1038/s41467-025-61378-w"),
    "hierfstat": ("Goudet 2005", "Goudet, J. (2005). hierfstat, a package for R to compute and test hierarchical F-statistics. *Molecular Ecology Notes*, 5, 184–186. https://doi.org/10.1111/j.1471-8286.2004.00828.x"),
    "iqtree": ("Wong et al. 2026", "Wong, T.K.F. et al. (2026). IQ-TREE 3: phylogenomic inference software using complex evolutionary models. *Molecular Biology and Evolution*, msag117. https://doi.org/10.1093/molbev/msag117"),
    "king": ("Manichaikul et al. 2010", "Manichaikul, A. et al. (2010). Robust relationship inference in genome-wide association studies. *Bioinformatics*, 26, 2867–2873. https://doi.org/10.1093/bioinformatics/btq559"),
    "kosman": ("Kosman & Leonard 2005", "Kosman, E. & Leonard, K.J. (2005). Similarity coefficients for molecular markers in studies of genetic relationships between individuals for haploid, diploid, and polyploid species. *Molecular Ecology*, 14, 415–424. https://doi.org/10.1111/j.1365-294X.2005.02416.x"),
    "lavanchy": ("Lavanchy & Goudet 2023", "Lavanchy, E. & Goudet, J. (2023). Effect of reduced genomic representation on using runs of homozygosity for inbreeding characterization. *Molecular Ecology Resources*, 23, 787–802. https://doi.org/10.1111/1755-0998.13755"),
    "lea": ("Frichot & François 2015", "Frichot, E. & François, O. (2015). LEA: an R package for landscape and ecological association studies. *Methods in Ecology and Evolution*, 6, 925–929. https://doi.org/10.1111/2041-210X.12382"),
    "mapi": ("Piry et al. 2016", "Piry, S. et al. (2016). Mapping Averaged Pairwise Information (MAPI): a new exploratory tool to uncover spatial structure. *Methods in Ecology and Evolution*, 7, 1463–1475. https://doi.org/10.1111/2041-210X.12616"),
    "mapmixture": ("Jenkins 2024", "Jenkins, T.L. (2024). mapmixture: an R package and web app for spatial visualisation of admixture and population structure. *Molecular Ecology Resources*, 24, e13943. https://doi.org/10.1111/1755-0998.13943"),
    "modelfinder": ("Kalyaanamoorthy et al. 2017", "Kalyaanamoorthy, S. et al. (2017). ModelFinder: fast model selection for accurate phylogenetic estimates. *Nature Methods*, 14, 587–589. https://doi.org/10.1038/nmeth.4285"),
    "nei_chesser": ("Nei & Chesser 1983", "Nei, M. & Chesser, R.K. (1983). Estimation of fixation indices and gene diversities. *Annals of Human Genetics*, 47, 253–259. https://doi.org/10.1111/j.1469-1809.1983.tb00993.x"),
    "neighbornet": ("Bryant & Moulton 2004", "Bryant, D. & Moulton, V. (2004). Neighbor-Net: an agglomerative method for the construction of phylogenetic networks. *Molecular Biology and Evolution*, 21, 255–265. https://doi.org/10.1093/molbev/msh018"),
    "optm": ("Fitak 2021", "Fitak, R.R. (2021). OptM: estimating the optimal number of migration edges on population trees using Treemix. *Biology Methods and Protocols*, 6, bpab017. https://doi.org/10.1093/biomethods/bpab017"),
    "orientagraph": ("Molloy et al. 2021", "Molloy, E.K., Durvasula, A. & Sankararaman, S. (2021). Advancing admixture graph estimation via maximum likelihood network orientation. *Bioinformatics*, 37, i142–i150. https://doi.org/10.1093/bioinformatics/btab267"),
    "pcaone": ("Li et al. 2023", "Li, Z., Meisner, J. & Albrechtsen, A. (2023). Fast and accurate out-of-core PCA framework for large scale biobank data. *Genome Research*, 33, 1599–1608. https://doi.org/10.1101/gr.277525.122"),
    "pcrelate": ("Conomos et al. 2016", "Conomos, M.P., Reiner, A.P., Weir, B.S. & Thornton, T.A. (2016). Model-free estimation of recent genetic relatedness. *American Journal of Human Genetics*, 98, 127–148. https://doi.org/10.1016/j.ajhg.2015.11.022"),
    "phangorn": ("Schliep 2011", "Schliep, K.P. (2011). phangorn: phylogenetic analysis in R. *Bioinformatics*, 27, 592–593. https://doi.org/10.1093/bioinformatics/btq706"),
    "pixy": ("Korunes & Samuk 2021", "Korunes, K.L. & Samuk, K. (2021). pixy: unbiased estimation of nucleotide diversity and divergence in the presence of missing data. *Molecular Ecology Resources*, 21, 1359–1368. https://doi.org/10.1111/1755-0998.13326"),
    "pixy_theta": ("Bailey et al. 2025", "Bailey, N., Stevison, L. & Samuk, K. (2025). Correcting for bias in estimates of θw and Tajima's D from missing data in next-generation sequencing. *Molecular Ecology Resources*, e14104. https://doi.org/10.1111/1755-0998.14104"),
    "plink": ("Chang et al. 2015", "Chang, C.C. et al. (2015). Second-generation PLINK: rising to the challenge of larger and richer datasets. *GigaScience*, 4, 7. https://doi.org/10.1186/s13742-015-0047-8"),
    "pophelper": ("Francis 2017", "Francis, R.M. (2017). pophelper: an R package and web app to analyse and visualize population structure. *Molecular Ecology Resources*, 17, 27–32. https://doi.org/10.1111/1755-0998.12509"),
    "poppr": ("Kamvar et al. 2014", "Kamvar, Z.N., Tabima, J.F. & Grünwald, N.J. (2014). Poppr: an R package for genetic analysis of populations with clonal, partially clonal, and/or sexual reproduction. *PeerJ*, 2, e281. https://doi.org/10.7717/peerj.281"),
    "queller": ("Queller & Goodnight 1989", "Queller, D.C. & Goodnight, K.F. (1989). Estimating relatedness using genetic markers. *Evolution*, 43, 258–275. https://doi.org/10.1111/j.1558-5646.1989.tb04226.x"),
    "rapidnj": ("Simonsen et al. 2008", "Simonsen, M., Mailund, T. & Pedersen, C.N.S. (2008). Rapid neighbour-joining. In *Algorithms in Bioinformatics* (WABI 2008), pp. 113–122. Springer. https://doi.org/10.1007/978-3-540-87361-7_10"),
    "related": ("Pew et al. 2015", "Pew, J., Muir, P.H., Wang, J. & Frasier, T.R. (2015). related: an R package for analysing pairwise relatedness from codominant molecular markers. *Molecular Ecology Resources*, 15, 557–561. https://doi.org/10.1111/1755-0998.12323"),
    "snmf": ("Frichot et al. 2014", "Frichot, E., Mathieu, F., Trouillon, T., Bouchard, G. & François, O. (2014). Fast and efficient estimation of individual ancestry coefficients. *Genetics*, 196, 973–983. https://doi.org/10.1534/genetics.113.160572"),
    "spca": ("Jombart et al. 2008", "Jombart, T., Devillard, S., Dufour, A.-B. & Pontier, D. (2008). Revealing cryptic spatial patterns in genetic variability by a new multivariate method. *Heredity*, 101, 92–103. https://doi.org/10.1038/hdy.2008.34"),
    "stairwayplot": ("Liu & Fu 2020", "Liu, X. & Fu, Y.-X. (2020). Stairway Plot 2: demographic history inference with folded SNP frequency spectra. *Genome Biology*, 21, 280. https://doi.org/10.1186/s13059-020-02196-9"),
    "structure": ("Pritchard et al. 2000", "Pritchard, J.K., Stephens, M. & Donnelly, P. (2000). Inference of population structure using multilocus genotype data. *Genetics*, 155, 945–959. https://doi.org/10.1093/genetics/155.2.945"),
    "tess3": ("Caye et al. 2016", "Caye, K., Deist, T.M., Martins, H., Michel, O. & François, O. (2016). TESS3: fast inference of spatial population structure and genome scans for selection. *Molecular Ecology Resources*, 16, 540–548. https://doi.org/10.1111/1755-0998.12471"),
    "treemix": ("Pickrell & Pritchard 2012", "Pickrell, J.K. & Pritchard, J.K. (2012). Inference of population splits and mixtures from genome-wide allele frequency data. *PLOS Genetics*, 8, e1002967. https://doi.org/10.1371/journal.pgen.1002967"),
    "trimal": ("Capella-Gutiérrez et al. 2009", "Capella-Gutiérrez, S., Silla-Martínez, J.M. & Gabaldón, T. (2009). trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses. *Bioinformatics*, 25, 1972–1973. https://doi.org/10.1093/bioinformatics/btp348"),
    "ufboot": ("Hoang et al. 2018", "Hoang, D.T., Chernomor, O., von Haeseler, A., Minh, B.Q. & Vinh, L.S. (2018). UFBoot2: improving the ultrafast bootstrap approximation. *Molecular Biology and Evolution*, 35, 518–522. https://doi.org/10.1093/molbev/msx281"),
    "vcftools": ("Danecek et al. 2011", "Danecek, P. et al. (2011). The variant call format and VCFtools. *Bioinformatics*, 27, 2156–2158. https://doi.org/10.1093/bioinformatics/btr330"),
    "weir_cockerham": ("Weir & Cockerham 1984", "Weir, B.S. & Cockerham, C.C. (1984). Estimating F-statistics for the analysis of population structure. *Evolution*, 38, 1358–1370. https://doi.org/10.1111/j.1558-5646.1984.tb05657.x"),
    "weir_goudet": ("Weir & Goudet 2017", "Weir, B.S. & Goudet, J. (2017). A unified characterization of population structure and relatedness. *Genetics*, 206, 2085–2103. https://doi.org/10.1534/genetics.116.198424"),
    "winpca": ("Blumer et al. 2025", "Blumer, L.M., Good, J.M. & Durbin, R. (2025). WinPCA: a package for windowed principal component analysis. *Bioinformatics*, btaf529. https://doi.org/10.1093/bioinformatics/btaf529"),
    "yang": ("Yang et al. 2010", "Yang, J. et al. (2010). Common SNPs explain a large proportion of the heritability for human height. *Nature Genetics*, 42, 565–569. https://doi.org/10.1038/ng.608"),
}
cited = set()


def cite(*keys):
    cited.update(keys)
    return "; ".join(REFERENCES[key][0] for key in keys)


sections = []       # (title, paragraphs)
individuals = STATS["unlinked"]["individuals"]
ploidy = int(setting("ploidy"))
k_values = [int(k) for k in setting("k_values")]
K = f"K\u00a0=\u00a0{integers(k_values)}"     # no line break inside
unlinked_text = "" if thinning == "none" else f" ({num(STATS['unlinked']['snps'])} SNPs)"


# ── data filtering ───────────────────────────────────────────────────────────

mac, maf = int(setting("vcf_filtering.mac")), float(setting("vcf_filtering.maf"))
f_missing = float(setting("vcf_filtering.f_missing"))
max_ind_missing = float(setting("vcf_filtering.max_ind_missing"))
frequency = [f"at least {mac + 1} copies of alleles other than the most common one (MAC > {mac})"] if mac else []
frequency += [f"a minor allele frequency of at least {num(maf)}"] if maf else []

removed = [line.split("\t") for line in Path(snakemake.input.samples_removed).read_text().splitlines()[1:]]
removed_missing = [name for name, reason in removed if "missingness" in reason]
removed_related = [name for name, reason in removed if "missingness" not in reason]


def removed_text(samples):
    if not samples:
        return "No individual was removed."
    return f"This removed {plural(len(samples), 'individual')} ({', '.join(samples)})."


text = [f"SNPs called by ipyrad were filtered with bcftools{version('bcftools')} ({cite('bcftools')})."]
if setting("relatedness_filtering.enabled"):
    threshold = float(setting("relatedness_filtering.king_threshold"))
    king_mac = int(setting("relatedness_filtering.mac"))
    # Expected kinship of relatives; the limits are half-way on the log scale (Manichaikul et al. 2010)
    degree = {0.354: "duplicates and clones", 0.177: "first-degree or closer relatives",
              0.0884: "second-degree or closer relatives", 0.0442: "third-degree or closer relatives"}
    meaning = degree.get(threshold)
    text.append(
        f"Close relatives were removed first, because they can form clusters of their own and bias "
        f"allele frequencies. Kinship was estimated with the KING-robust estimator ({cite('king')}) in "
        f"PLINK 2{version('plink2')} ({cite('plink')}) from biallelic SNPs with MAC > {king_mac}, and "
        f"individuals were removed until no pair had a kinship above {num(threshold)}"
        f"{f', the value for {meaning}' if meaning else ''}. {removed_text(removed_related)}"
    )
if max_ind_missing < 1:
    text.append(f"Individuals with more than {num(100 * max_ind_missing)}% missing genotypes were "
                f"removed. {removed_text(removed_missing)}")
if f_missing < 1:
    text.append(f"SNPs with more than {num(100 * f_missing)}% missing genotypes were removed.")
if frequency:
    text.append(
        f"SNPs were kept if they had {' and '.join(frequency)}. Rarer variants carry little information about population "
        f"structure and are more often genotyping errors."
    )
filtering = " ".join(text)

datasets = [f"All SNPs that passed these filters, including those with more than two alleles, form the "
            f"**all-SNP dataset**. The SNPs with exactly two alleles form the **biallelic dataset**."]
if thinning == "thinning":
    method = {
        "max_coverage": "the SNP genotyped in most individuals",
        "random": "a random SNP",
        "weighted": "a random SNP, with a probability proportional to the number of genotyped individuals",
    }[setting("vcf_thinning.method")]
    if setting("vcf_thinning.method") == "max_coverage" and setting("vcf_thinning.ties") == "random":
        method += " (ties broken at random)"
    datasets.append(
        f"SNPs of the same RAD locus are physically linked, whereas many methods assume independent "
        f"markers. The **unlinked dataset** therefore keeps one biallelic SNP per locus, {method}."
    )
elif thinning == "ld_pruning":
    datasets.append(
        f"Many methods assume independent markers. The **LD-pruned dataset** therefore keeps the "
        f"biallelic SNPs left after pruning with PLINK{version('plink')} ({cite('plink')}), which removed "
        f"one SNP of every pair with r² > {num(setting('ld_pruning.r2'))} within "
        f"{num(setting('ld_pruning.window_size'))} kb."
    )
else:
    datasets.append("The SNPs were not thinned, so the biallelic dataset was also used by methods that "
                    "assume independent markers.")
needs_sites = any(analyses.get(name) for name in ("pixy", "genome_scan", "stairwayplot2"))
needs_alignment = any(analyses.get(name) for name in ("iqtree", "iqtree_trimal", "iqtree_robust", "njtree"))
sites_filtered = bool(setting("vcf_filtering.allsites_polymorphic_filter")) and bool(frequency)
if needs_sites:
    filters = [f"sites with more than {num(100 * f_missing)}% missing genotypes were removed"] if f_missing < 1 else []
    filters.append("the allele count and frequency filters were applied to the variable sites" if sites_filtered
                   else "no allele count or frequency filter was applied, because removing rare variants biases "
                        "diversity and the site frequency spectrum")
    datasets.append(
        f"The **all-sites dataset** contains the variable and the invariant positions of all loci, "
        f"reconstructed from the ipyrad .loci file, because estimates per site need both; {' and '.join(filters)}."
    )
if needs_alignment:
    datasets.append("The **sequence alignment** contains the complete sequences of all loci from the .loci "
                    "file, concatenated, with N for loci missing in an individual.")
datasets.append(
    f"The datasets contain {plural(individuals, 'individual')}. Table 1 lists the analyses that used each of them."
)
depth = read_depth(snakemake.input.depth_summary_filtered)
if depth:
    datasets.append(f"The mean sequencing depth of the genotypes in the all-SNP dataset was {depth[0]}× "
                    f"({depth[1]}–{depth[2]}× per individual).")
filtering_paragraphs = [filtering, " ".join(datasets)]      # Table 1 is added at the end


# ── population structure ─────────────────────────────────────────────────────

section = []
if analyses.get("structure"):
    values = read_parameter_file(snakemake.input.mainparams) | read_parameter_file(snakemake.input.extraparams)
    model = "admixture" if values["NOADMIX"] == "0" else "no-admixture"
    correlated = "correlated" if values["FREQSCORR"] == "1" else "independent"
    copies = "" if ploidy == 2 else f" The ploidy was set to {ploidy}."
    section.append(
        f"Bayesian clustering was run with STRUCTURE{version('structure')} ({cite('structure')}) on "
        f"{on('unlinked', 'STRUCTURE')}{unlinked_text}, with the {model} model and {correlated} allele "
        f"frequencies, for {K}.{copies} Each K had {plural(setting('structure.replicates'), 'independent run')} of "
        f"{num(values['NUMREPS'])} MCMC iterations after a burn-in of {num(values['BURNIN'])}. The runs were aligned with "
        f"pophelper{version('r-pophelper')} ({cite('pophelper')}), and the values of K were compared with "
        f"the ΔK statistic ({cite('evanno')})."
    )
if analyses.get("faststructure"):
    section.append(
        f"The same admixture model was fitted with the variational method of "
        f"fastStructure{version('faststructure')} ({cite('faststructure')}) on "
        f"{on('unlinked', 'fastStructure')} for {K}, with the {setting('faststructure.prior')} prior and a "
        f"convergence tolerance of {num(setting('faststructure.tol'))}. The range of suitable K was taken "
        f"from its chooseK.py script."
    )
if analyses.get("admixture"):
    section.append(
        f"Maximum-likelihood ancestry proportions were estimated with ADMIXTURE{version('admixture')} "
        f"({cite('admixture')}) on {on('unlinked', 'ADMIXTURE')} for {K}. The values of K were compared by "
        f"five-fold cross-validation."
    )
if analyses.get("snmf"):
    section.append(
        f"Ancestry coefficients were estimated with sNMF ({cite('snmf')}) from the R package "
        f"LEA{version('bioconductor-lea')} ({cite('lea')}) on {on('unlinked', 'sNMF')} for {K} and a ploidy of "
        f"{ploidy}. sNMF does not assume Hardy-Weinberg equilibrium. For each K, "
        f"{plural(setting('snmf.repetitions'), 'run')} were made (alpha = {num(setting('snmf.alpha'))}, tolerance "
        f"{num(setting('snmf.tolerance'))}, at most {num(setting('snmf.iterations'))} iterations) and the run with "
        f"the lowest cross-entropy was used. Cross-entropy, calculated from {num(100 * float(setting('snmf.percentage')))}% "
        f"masked genotypes, was also used to compare the values of K."
    )
if analyses.get("alstructure"):
    section.append(
        f"ALStructure{version('alstructure')} ({cite('alstructure')}), which estimates ancestry without a "
        f"likelihood or random starts, was run on {on('unlinked', 'ALStructure')} for {K}. Missing genotypes were "
        f"replaced by the mean of the SNP. The number of clusters was estimated from the rank of the ancestry "
        f"subspace ({cite('estimate_d')})."
    )
if analyses.get("tess3"):
    masked = float(setting("tess3.mask") or 0) > 0 and setting("tess3.crossvalid")
    score = "cross-entropy" if setting("tess3.crossentropy") else "root mean square error"
    score = f"{score} of masked genotypes" if masked else f"{score} of the fitted genotypes"
    section.append(
        f"Spatially smoothed ancestry coefficients were estimated with tess3r{version('tess3r')} "
        f"({cite('tess3')}) on {on('unlinked', 'tess3r')} and the coordinates of the individuals, for {K} and a "
        f"ploidy of {ploidy} (method {setting('tess3.method')}, "
        f"{plural(setting('tess3.replicates'), 'run')} per K, at most {num(setting('tess3.max_iteration'))} "
        f"iterations, tolerance {num(setting('tess3.tolerance'))}). The values of K were compared by the {score}."
    )
if analyses.get("construct"):
    section.append(
        f"To separate discrete structure from isolation by distance, conStruct{version('construct')} "
        f"({cite('construct')}) was run with the spatial model on {on('unlinked', 'conStruct')} for {K}, with "
        f"{plural(setting('construct.n_chains'), 'chain')} of {num(setting('construct.n_iterations'))} MCMC "
        f"iterations per K. The chain with the highest posterior probability was used. The values of K were compared "
        f"by the posterior probability and the contribution of each layer to the covariance."
    )
if analyses.get("dapc"):
    n_pca = setting("dapc.n_pca")
    if str(n_pca).isdigit():
        n_pca = min(int(n_pca), max(1, individuals // 3))       # as in dapc_analysis.R
    section.append(
        f"Discriminant analysis of principal components (DAPC; {cite('dapc')}) was run with "
        f"adegenet{version('r-adegenet')} on {on('unlinked', 'DAPC')}. For "
        f"K\u00a0=\u00a0{integers([k for k in k_values if k > 1] or k_values)}, the groups were found by K-means clustering of the "
        f"principal components, and the discriminant analysis used {n_pca} components, at most one third of the "
        f"number of individuals to avoid overfitting. The values of K were compared by the Bayesian information "
        f"criterion."
    )
if analyses.get("evaladmix"):
    labels = {"structure": "STRUCTURE", "faststructure": "fastStructure", "admixture": "ADMIXTURE"}
    checked = [label for name, label in labels.items() if analyses.get(name)]
    checked = [f"for the results of {names(checked)}"] if checked else []
    if analyses.get("pcaone"):
        checked.append("for the PCA with K − 1 components for K populations")
    section.append(
        f"The fit was checked with evalAdmix ({cite('evaladmix')}; corrected estimator, "
        f"{cite('evaladmix_corrected')}) on {on('unlinked', 'evalAdmix')}, {names(checked)}. It gives the "
        f"correlation of residuals between individuals: zero when the model fits, and positive within "
        f"populations that need more clusters."
    )
if analyses.get("treemix"):
    bootstrap = setting("treemix.bootstrap")
    edges = setting("treemix.migration_edges")
    root = setting("treemix.root")
    options = [option for option, enabled in (
        ("maximum likelihood network orientation", setting("treemix.mlno")),
        ("an exhaustive search for migration edges", setting("treemix.allmigs")),
        ("global rearrangements", setting("treemix.global")),
    ) if enabled not in (None, False, "", 0)]
    boot_text = ""
    if isinstance(bootstrap, dict) and bootstrap["enabled"]:
        boot_text = (f" Support was estimated from {plural(bootstrap['replicates'], 'bootstrap replicate')} "
                     f"for m = {integers(bootstrap['migration_edges'])}.")
    section.append(
        f"Population splits and migration were inferred with OrientAGraph{version('orientagraph')} "
        f"({cite('orientagraph')}), which extends TreeMix ({cite('treemix')}), from allele counts on "
        f"{on('unlinked', 'OrientAGraph/TreeMix')}, with populations given by the metadata column "
        f"'{setting('treemix.population_column')}'. Graphs with m = {integers([edges] if isinstance(edges, int) else edges)} "
        f"migration edges were fitted{f' with {names(options)}' if options else ''}, in blocks of "
        f"{num(setting('treemix.k'))} SNPs, and were {f'rooted with {root}' if root else 'not rooted with an outgroup'}. "
        f"The number of edges was chosen with OptM{version('r-optm')} ({cite('optm')}; {setting('treemix.optm.method')} "
        f"method, {plural(setting('treemix.optm.replicates'), 'run')} per m).{boot_text}"
    )
if analyses.get("fstats"):
    outgroup = setting("fstats.outgroup")
    tree = "a tree given by us" if setting("fstats.tree") else "a neighbour-joining tree of f2 distances"
    text = (
        f"Gene flow between populations was tested with f-statistics ({cite('fstatistics')}) from "
        f"{on('biallelic', 'f3 and f4 statistics', *(['D and f-branch statistics'] if outgroup else []))} "
        f"({num(STATS['biallelic']['snps'])} SNPs), for populations given by '{setting('fstats.population_column')}' with at "
        f"least {plural(setting('fstats.min_individuals'), 'individual')}. Linked SNPs were kept, because the standard errors "
        f"came from a jackknife over {num(setting('fstats.n_blocks'))} blocks of consecutive SNPs. ADMIXTOOLS "
        f"2{version('admixtools')} ({cite('admixtools')}) calculated f3 for every population with all pairs of other "
        f"populations as sources, where a negative value shows a mixture, and f4 for all sets of four populations. For each "
        f"set, the pairing with the f4 closest to zero was tested; if it differs from zero, no tree without gene flow fits."
    )
    if outgroup:
        text += (
            f" With {outgroup} as the outgroup, Dsuite{version('dsuite')} ({cite('dsuite')}) calculated D and the f4-ratio for "
            f"all trios of populations, arranged by {tree}, and the f-branch statistic, which assigns the excess sharing of "
            f"alleles to branches of the tree."
        )
    section.append(text + (
        f" P values were corrected for the number of tests by the false discovery rate ({cite('benjamini')}; "
        f"α = {num(setting('fstats.alpha'))})."
    ))
ancestry = ("structure", "faststructure", "admixture", "snmf", "alstructure", "tess3", "construct", "dapc")
if any(analyses.get(name) for name in ancestry):
    section.append(
        f"Clusters were matched between values of K and between methods by linear-sum assignment with the R package "
        f"clue{version('r-clue')} ({cite('clue')}), so that a cluster keeps its colour in all figures. Ancestry "
        f"proportions were plotted with mapmixture{version('mapmixture')} ({cite('mapmixture')})."
    )
sections.append(("Population structure", section))


# ── ordination ───────────────────────────────────────────────────────────────

section = []
if analyses.get("pcaone"):
    solver = {0: "the implicitly restarted Arnoldi method", 1: "single-pass randomised SVD",
              2: "window-based randomised SVD", 3: "full SVD"}[int(setting("PCAone.SVD_method"))]
    section.append(
        f"Principal component analysis (PCA) was run with PCAone{version('pcaone')} ({cite('pcaone')}) on "
        f"{on('unlinked', 'PCAone')}{unlinked_text}, with {solver}, because linked SNPs would weight some loci more "
        f"than others. The first {setting('PCAone.PCnum')} components were kept."
    )
if analyses.get("pcaone_emu") or analyses.get("emupca"):
    programs = []
    if analyses.get("pcaone_emu"):
        programs.append(f"PCAone{version('pcaone')} ({cite('pcaone')}; {setting('PCAone.PCnum')} components)")
    if analyses.get("emupca"):
        programs.append(f"EMU{version('emu-pca')} ({plural(setting('EMU.eig'), 'component')} in the iterative step, "
                        f"{setting('EMU.eig_out')} in the output)")
    labels = [label for name, label in (("pcaone_emu", "PCAone (EMU mode)"), ("emupca", "EMU")) if analyses.get(name)]
    section.append(
        f"Missing genotypes can distort a PCA. The analysis was therefore also run with the EMU method "
        f"({cite('emu')}), which estimates missing genotypes iteratively, in {names(programs)}, on "
        f"{on('unlinked', *labels)}."
    )
if analyses.get("pcaone_miss"):
    limits = names(f"{num(100 * float(value))}%" for value in setting("PCAone.miss"))
    on("unlinked", "PCAone (missingness series)")
    section.append(f"To see the effect of missing data, PCAone was also run on SNPs with at most {limits} missing genotypes.")
if analyses.get("winpca"):
    unit = "SNPs" if setting("winpca.snp_windows") else "bp"
    section.append(
        f"PCA along the chromosomes was run with WinPCA{version('winpca')} ({cite('winpca')}) on "
        f"{on('biallelic', 'WinPCA')} ({num(STATS['biallelic']['snps'])} SNPs), because windows need all SNPs. "
        f"Windows of {num(setting('winpca.window_size'))} {unit} moved in steps of {num(setting('winpca.increment'))} "
        f"{unit}, SNPs had a minor allele frequency of at least {num(setting('winpca.min_maf'))}, and sequences with "
        f"fewer than {num(setting('winpca.min_snps'))} SNPs or shorter than two windows were not analysed."
    )
if analyses.get("spca"):
    section.append(
        f"Spatial principal component analysis (sPCA; {cite('spca')}) was run with adegenet{version('r-adegenet')} on "
        f"{on('unlinked', 'sPCA')} and the coordinates of the individuals. It finds axes that combine genetic variance "
        f"and spatial autocorrelation; {setting('spca.nfposi')} global and {setting('spca.nfnega')} local axes were "
        f"kept. Global and local structure were tested with {num(setting('spca.nperm'))} permutations."
    )
sections.append(("Principal component analysis", section))


# ── distances ────────────────────────────────────────────────────────────────

section = []
if any(analyses.get(name) for name in ("gen_dist", "pcoa", "neighbornet", "mapi")):
    labels = [label for name, label in (("pcoa", "PCoA"), ("neighbornet", "NeighborNet"), ("mapi", "MAPI"))
              if analyses.get(name)]
    coding = "0, 1 or 2" if ploidy == 2 else "twice the frequency of the alternate allele within the individual"
    section.append(
        f"Genetic distances between individuals were calculated from {on('biallelic', 'genetic distances', *labels)} "
        f"({num(STATS['biallelic']['snps'])} SNPs). Linked SNPs were kept, because a mean distance does not assume "
        f"independent SNPs and is more precise with more SNPs. With genotypes g coded as {coding}, the distances between individuals i and j were: "
        f"(1) the Kosman-Leonard distance ({cite('kosman')}), the mean of |gᵢ − gⱼ|/2 over the SNPs genotyped in both, "
        f"which for biallelic SNPs equals the p-distance between genotypes; (2) the Euclidean distance, with missing "
        f"genotypes replaced by the mean of the SNP; and (3) the mean squared difference used by EEMS ({cite('eems')})."
    )
if analyses.get("pcoa"):
    section.append("Principal coordinates analysis (PCoA) of the Euclidean distances was run with the R function cmdscale.")
if analyses.get("neighbornet"):
    section.append(
        f"A NeighborNet network ({cite('neighbornet')}), which can show conflicting signal that a tree cannot, was built "
        f"from the Kosman-Leonard distances with fastnntr{version('fastnntr')} ({cite('fastnnt')}; "
        f"{setting('neighbornet.ordering_method')} ordering, {setting('neighbornet.inference_method')} split weights) and "
        f"plotted with phangorn{version('r-phangorn')} ({cite('phangorn')})."
    )
if analyses.get("mapi"):
    halfwidth = setting("mapi.grid_halfwidth")
    grid = "a half-width chosen from the coordinates" if halfwidth is None else f"a half-width of {num(halfwidth)} m"
    section.append(
        f"Spatial variation of the Euclidean distances was mapped with MAPI{version('r-mapi')} ({cite('mapi')}). Each "
        f"distance is assigned to the hexagonal cells within an ellipse between the two individuals and averaged per cell. "
        f"The cells had {grid} in the projection {setting('mapi.crs_projected')}. Cells with higher or lower values than "
        f"expected were found with {num(setting('mapi.n_permutations'))} permutations (α = {num(setting('mapi.alpha'))})."
    )
sections.append(("Genetic distances", section))


# ── diversity and differentiation ────────────────────────────────────────────

FST = {"wc": ("Weir-Cockerham", "weir_cockerham"), "hudson": ("Hudson", None)}


def fst_name(estimator):
    label, reference = FST[estimator]
    return f"{label} F~ST~" + (f" ({cite(reference)})" if reference else "")


section = []
if analyses.get("pixy"):
    stats = setting("pixy.stats")
    stats = [name.lower() for name in (re.split(r"[,\s]+", stats) if isinstance(stats, str) else stats)]
    types = setting("pixy.fst_types")
    types = [name.lower() for name in (re.split(r"[,\s]+", types) if isinstance(types, str) else types)]
    label = {"pi": "nucleotide diversity (π)", "dxy": "absolute divergence (d~XY~)", "watterson_theta": "Watterson's θ",
             "tajima_d": "Tajima's D", "fst": names(fst_name(name) for name in types) if "fst" in stats else ""}
    theta = f"; {cite('pixy_theta')} for θ and D" if {"watterson_theta", "tajima_d"} & set(stats) else ""
    sites = "it uses sites with at most two alleles"
    if setting("pixy.include_multiallelic_snps"):
        sites = "sites with more than two alleles were included"
        if "fst" in stats and "wc" in types:
            sites += f", for {fst_name('wc')} only where the analysed individuals had two alleles"
    section.append(
        f"{names(label[name] for name in stats)} were estimated with pixy{version('pixy')} ({cite('pixy')}{theta}) on "
        f"{on('sites', 'pixy')}, for populations given by {columns('pixy.group_by')}. pixy counts the genotyped "
        f"variable and invariant sites, so that missing data do not bias the estimates; {sites}. "
        f"Statistics were calculated in windows of {num(setting('pixy.window_size'))} bp, and genome-wide values "
        f"were calculated from the sums of the window components, not as means of windows. Their 95% confidence intervals "
        f"come from {num(setting('pixy.bootstrap_replicates'))} bootstrap samples of windows."
    )
    section[-1] = section[-1][0].upper() + section[-1][1:]
    if len(stats) == 1:
        section[-1] = section[-1].replace(" were estimated with", " was estimated with", 1)
if analyses.get("popgenstats"):
    section.append(
        f"Heterozygosity and F-statistics from SNPs were calculated with hierfstat{version('hierfstat')} "
        f"({cite('hierfstat')}) for populations given by {columns('popgenstats.group_by')} with at least "
        f"{setting('popgenstats.min_individuals')} individuals. Population-specific F~ST~ and F~IS~ ({cite('weir_goudet')}) "
        f"with observed heterozygosity and gene diversity ({cite('nei_chesser')}) used "
        f"{on('biallelic', 'population-specific F-statistics')}, because the method needs two alleles. Overall and "
        f"pairwise F~ST~ ({cite('weir_cockerham')}), F~IS~, rarefied allelic richness and private alleles "
        f"(poppr{version('r-poppr')}; {cite('poppr')}) used {on('all', 'pairwise F-statistics, allelic richness, private alleles')}, "
        f"which keeps all alleles. Confidence intervals of pairwise F~ST~ come from "
        f"{num(setting('popgenstats.nboot'))} bootstrap samples of SNPs."
    )
if analyses.get("genome_scan"):
    fst_type = str(setting("genome_scan.fst_type")).lower()
    multiallelic = "used" if setting("pixy.include_multiallelic_snps") else "left out"
    if multiallelic == "used" and fst_type == "wc":
        multiallelic = f"used, for {fst_name('wc')} only where the individuals of both populations had two alleles"
    section.append(
        f"Differentiation between {setting('genome_scan.pop1')} and {setting('genome_scan.pop2')} along the genome was "
        f"calculated with pixy{version('pixy')} ({cite('pixy')}) on {on('sites', 'genome scan (pixy)')} in non-overlapping "
        f"windows: {fst_name(fst_type)} in windows of {num(setting('genome_scan.window_size_fst'))} bp, π in windows of "
        f"{num(setting('genome_scan.window_size_pi'))} bp and d~XY~ in windows of "
        f"{num(setting('genome_scan.window_size_dxy'))} bp. Sites with more than two alleles were "
        f"{multiallelic}."
    )
if analyses.get("amova"):
    strata = setting("amova.strata")
    levels = " and ".join([strata[0]] + [f"{lower} within {upper}" for upper, lower in zip(strata, strata[1:])])
    section.append(
        f"The hierarchical distribution of genetic variance was estimated by analysis of molecular variance (AMOVA; "
        f"{cite('amova')}) with poppr{version('r-poppr')} ({cite('poppr')}) on {on('all', 'AMOVA')} "
        f"({num(STATS['all']['snps'])} SNPs), with the levels {levels}. It used Euclidean distances between the allele "
        f"frequencies of the individuals, with missing genotypes replaced by the mean. The components were tested with "
        f"{num(setting('amova.nperm'))} permutations."
    )
sections.append(("Genetic diversity and differentiation", section))


# ── trees and coancestry ─────────────────────────────────────────────────────

section = []
iqtree = [name for name in ("iqtree", "iqtree_trimal", "iqtree_robust") if analyses.get(name)]
if iqtree:
    model = setting("iqtree.model")
    model = f"the substitution model chosen by ModelFinder ({cite('modelfinder')})" if model == "MFP" else f"the {model} model"
    outgroup = setting("iqtree.outgroup")
    variants = []
    if "iqtree_trimal" in iqtree:
        variants.append(f"after removing columns with data in fewer than {num(100 * float(setting('trimal.gt')))}% of the "
                        f"individuals with trimAl{version('trimal')} ({cite('trimal')})")
    if "iqtree_robust" in iqtree:
        variants.append(f"in the robust mode, which uses the {num(100 * float(setting('iqtree.robust-phy')))}% of sites with "
                        f"the highest likelihood")
    if "iqtree" not in iqtree:
        variant_text = f" The tree was inferred {' and '.join(variants)}."
    else:
        variant_text = f" Trees were also inferred {' and '.join(variants)}." if variants else ""
    section.append(
        f"A maximum-likelihood tree was inferred with IQ-TREE{version('iqtree')} ({cite('iqtree')}) from "
        f"{on('alignment', 'IQ-TREE')}, under {model}. The complete sequences were used because branch lengths and "
        f"substitution models need the invariant sites.{variant_text} Branch support comes from "
        f"{num(setting('iqtree.bootstraps'))} ultrafast bootstrap replicates ({cite('ufboot')}); values below "
        f"{setting('iqtree.support_threshold')}% are not shown. The tree was rooted "
        f"{f'with {outgroup}' if outgroup else 'at the midpoint'}."
    )


def nj_settings(name):
    model = {"kim": "Kimura two-parameter", "jc": "Jukes-Cantor"}[setting(f"{name}.distance_model")]
    replicates = int(setting(f"{name}.bootstraps"))
    support = (f"Support comes from {num(replicates)} bootstrap replicates; values below "
               f"{setting(f'{name}.support_threshold')}% are not shown." if replicates else "Support was not estimated.")
    return model, support


if analyses.get("njtree"):
    model, support = nj_settings("njtree")
    section.append(
        f"A neighbour-joining tree was built with RapidNJ{version('rapidnj')} ({cite('rapidnj')}) from {model} distances "
        f"on {on('alignment', 'neighbour-joining tree')}. Heterozygous positions were set to missing, because RapidNJ "
        f"counts them as differences. {support}"
    )
if analyses.get("rapidnj_snp"):
    model, support = nj_settings("rapidnj_snp")
    section.append(
        f"A neighbour-joining tree of SNPs was built with RapidNJ{version('rapidnj')} ({cite('rapidnj')}) from {model} "
        f"distances on {on('unlinked', 'neighbour-joining tree of SNPs')}, with heterozygous genotypes set to missing. {support}"
    )
if analyses.get("fineradstructure"):
    section.append(
        f"Recent shared ancestry was estimated with fineRADstructure{version('fineradstructure')} "
        f"({cite('fineradstructure')}) on {on('all', 'fineRADstructure')} ({num(STATS['all']['snps'])} SNPs), because it "
        f"compares the haplotypes formed by all SNPs of a locus. RADpainter calculated the coancestry matrix, and "
        f"fineSTRUCTURE ({cite('finestructure')}) grouped the individuals with "
        f"{num(setting('fineradstructure.cluster.mcmc_iterations'))} MCMC iterations after a burn-in of "
        f"{num(setting('fineradstructure.cluster.burnin'))}, sampled every "
        f"{num(setting('fineradstructure.cluster.thinning'))}; the tree of the groups was built with "
        f"{num(setting('fineradstructure.tree.mcmc_iterations'))} iterations."
    )
sections.append(("Trees and coancestry", section))


# ── relatedness and inbreeding ───────────────────────────────────────────────

section = []
if analyses.get("relatedness"):
    moment = {"quellergt": f"Queller-Goodnight ({cite('queller')})" if setting("related.estimators.quellergt") else "",
              "wang": "Wang", "lynchli": "Lynch-Li", "lynchrd": "Lynch-Ritland", "ritland": "Ritland",
              "trioml": "triadic likelihood", "dyadml": "dyadic likelihood"}
    estimators = [moment[name] for name, enabled in setting("related.estimators").items() if enabled]
    within = [f"the A~jk~ statistic ({cite('yang')}) and the KING kinship in vcftools{version('vcftools')} "
              f"({cite('vcftools')})", f"PI_HAT in PLINK{version('plink')}"]
    if estimators:
        within.append(f"the {names(estimators)} {'estimator' if len(estimators) == 1 else 'estimators'} in the R package "
                      f"related{version('related')} ({cite('related')})")
    section.append(
        f"Relatedness between individuals was estimated from {on('unlinked', 'relatedness estimators')}{unlinked_text}. "
        f"Two estimators that allow for population structure were used for all individuals together: KING-robust "
        f"({cite('king')}) in PLINK 2{version('plink2')} ({cite('plink')}) and PC-Relate ({cite('pcrelate')}) in "
        f"GENESIS{version('bioconductor-genesis')} with {plural(setting('pcrelate.n_pcs'), 'ancestry component')}. "
        f"Estimators that assume one population were used within each population given by "
        f"'{setting('relatedness_stratum.population_column')}': {'; '.join(within)}."
    )
if analyses.get("roh"):
    minimum = float(setting("roh.min_length_mb"))
    density = Path(snakemake.input.snp_density).read_text().splitlines()
    density = dict(zip(density[0].split("\t"), density[1].split("\t")))
    short = float(density["mean_snps_per_window"]) if density["windows_comparable"] == "yes" else None
    density_text = (
        f" The density was {num(round(short))} SNPs per Mb; model-based detection ranked individuals correctly above 2 "
        f"SNPs per Mb in simulations ({cite('lavanchy')})." if short is not None else
        " The median sequence is shorter than 1 Mb, so long ROH cannot be detected."
    )
    section.append(
        f"Runs of homozygosity (ROH) were detected with the hidden Markov model of bcftools roh "
        f"({cite('bcftools_roh')}) on {on('all', 'runs of homozygosity')} ({num(STATS['all']['snps'])} SNPs), because the "
        f"method needs dense markers.{density_text} "
        + (f"Only ROH of at least {num(minimum)} Mb were used, because shorter ones arise by chance between RAD loci. "
           if minimum else "ROH of all lengths were used. ")
        + f"The inbreeding coefficient F~ROH~ is the proportion of the genome in ROH; it was compared between groups "
        f"given by {columns('roh.group_by')}. The age of ROH was approximated as 100/(2 × length in cM) generations, "
        f"with 1 cM per Mb."
    )
sections.append(("Relatedness and inbreeding", section))


# ── demographic history ──────────────────────────────────────────────────────

section = []
ld_programs = [label for name, label in (("gone2", "GONE2"), ("currentne2", "currentNe2")) if analyses.get(name)]
if ld_programs:
    minimum = float(setting("gone2_currentne2_common.min_chromosome_cM"))
    rate = num(setting("gone2_currentne2_common.recombination_rate_cM_per_Mb"))
    population_mac = setting("gone2_currentne2_common.mac")
    section.append(
        f"Recent effective population size (N~e~) was estimated from linkage disequilibrium with {names(ld_programs)} "
        f"({cite('gone2')}). The analysis used the biallelic SNPs of {on('all', *ld_programs)}, because it needs linked "
        f"SNPs, separately for populations given by {columns('gone2_currentne2_common.group_by')} with at least "
        f"{setting('gone2_currentne2_common.min_individuals')} individuals and "
        f"{num(setting('gone2_currentne2_common.min_snps'))} SNPs. Within each population, SNPs had MAC > {population_mac}, "
        f"because rare variants bias linkage disequilibrium. The recombination rate was {rate} cM per Mb"
        + (f", and chromosomes of up to {num(minimum)} cM were excluded." if minimum else ".")
        + (f" GONE2 was run with unphased genotypes and {plural(setting('gone2.n_seeds'), 'random seed')}; the mean and "
           f"standard deviation of the runs are reported." if analyses.get("gone2") else "")
        + (" currentNe2 gave the contemporary N~e~ with its confidence interval." if analyses.get("currentne2") else "")
        + (" It allowed for two equal subpopulations." if analyses.get("currentne2") and parameters["currentne2"].get("metapopulation") else "")
        + (f" The number of full siblings per individual was set to {parameters['currentne2']['k']}."
           if analyses.get("currentne2") and parameters["currentne2"].get("k") is not None else "")
    )
if analyses.get("stairwayplot2"):
    singletons = " Singletons were excluded." if setting("stairwayplot2.exclude_singletons") else ""
    section.append(
        f"Older changes of N~e~ were inferred with Stairway Plot{version('stairwayplot2')} ({cite('stairwayplot')}) from the "
        f"folded site frequency spectrum, for populations given by {columns('stairwayplot2.easysfs.group_by')} with at least "
        f"{setting('stairwayplot2.easysfs.min_individuals')} individuals. The spectra were calculated with easySFS "
        f"({cite('easysfs')}) from the biallelic SNPs of {on('sites', 'Stairway Plot 2')}, projected to a smaller number of "
        f"gene copies to allow for missing data. The number of invariant sites came from the same dataset. "
        f"The analysis used {num(setting('stairwayplot2.ninput'))} subsamples of the spectrum, a mutation rate of "
        f"{num(setting('stairwayplot2.mu'))} per site per generation and a generation time of "
        f"{plural(setting('stairwayplot2.year_per_generation'), 'year')}.{singletons} The median and the 75% and 95% "
        f"intervals are reported."
    )
sections.append(("Demographic history", section))


# ── Table 1 and output ───────────────────────────────────────────────────────

snp_filter = names(
    ([f"at most {num(100 * f_missing)}% missing genotypes"] if f_missing < 1 else [])
    + ([f"MAC > {mac}"] if mac else []) + ([f"MAF ≥ {num(maf)}"] if maf else [])
    or ["no filter"]
)
site_filter = ([f"at most {num(100 * f_missing)}% missing genotypes"] if f_missing < 1 else [])
site_filter.append(snp_filter + " (variable sites)" if sites_filtered else "no allele count or frequency filter")
contents = {
    "all": f"SNPs with any number of alleles; {snp_filter}",
    "biallelic": "all-SNP dataset, only SNPs with two alleles",
    "unlinked": {"thinning": "biallelic dataset, one SNP per RAD locus", "ld_pruning": "biallelic dataset, LD-pruned",
                 "none": ""}[thinning],
    "sites": f"variable and invariant sites; {', '.join(site_filter)}",
    "alignment": "complete sequences of all loci",
}
if thinning == "none":
    used_by["biallelic"] += used_by.pop("unlinked")
table = ["| Dataset | Content | SNPs | RAD loci | Missing genotypes | Analyses |", "|---|---|---|---|---|---|"]
for name, analyses_of_dataset in used_by.items():
    if name in STATS or analyses_of_dataset:
        numbers = ([num(STATS[name]["snps"]), num(STATS[name]["loci"]), MISSINGNESS[name]] if name in STATS else ["–"] * 3)
        title = DATASETS[name][0].upper() + DATASETS[name][1:]
        table.append(f"| {title} | {contents[name]} | {' | '.join(numbers)} | {', '.join(analyses_of_dataset) or '–'} |")

sections.insert(0, ("Data filtering and datasets", [
    *filtering_paragraphs, "**Table 1.** Datasets and the analyses that used them.", "\n".join(table),
]))

lines = [f"# Methods: {project}", ""]
for title, paragraphs in sections:
    if not paragraphs:
        continue
    lines += [f"## {title}", ""]
    for paragraph in paragraphs:
        if not paragraph.startswith("|"):
            paragraph = textwrap.fill(paragraph, width=92, break_long_words=False, break_on_hyphens=False)
        lines += [paragraph, ""]
lines += ["## References", ""]
lines += [f"- {entry}" for entry in sorted((REFERENCES[key][1] for key in cited), key=str.casefold)]
text = "\n".join(lines) + "\n"
text = re.sub(r"~(\w+)~", r"<sub>\1</sub>", text)
Path(snakemake.output.methods).write_text(text)
