"""
Generate a manuscript-ready methods.md for one project.

Sources used (all filled in automatically):
  - snakemake.params.analyses   – which tools are enabled
  - snakemake.params.parameters – every config parameter
  - data/mainparams             – STRUCTURE BURNIN / NUMREPS
  - vcf_stats.txt               – variant count, RAD-loci count, sample count
  - depth_summary.txt (filtered and biallelic) – sequencing depth summaries
  - workflow/envs/*.yaml        – software versions (pinned conda deps and
                                  # methods_version: comments for GitHub/CRAN pkgs)

The text is intentionally explicit and explains what each method does, so
that it can be pasted into a manuscript Methods section and trimmed down as
needed. Best-K values are NOT written to the methods (they are results).

Config path notation (shared with README.md): cite settings as dot paths into
config.yaml, e.g. parameters.tess3.ploidy or projects.MyProject.samples.
Use config_path() when a config key needs to be named in generated prose.
"""

import glob
import os
import re
import textwrap


# ── helpers ──────────────────────────────────────────────────────────────────

def config_path(*parts, project=None):
    """Return a README-style dot path into config.yaml."""
    key = ".".join(str(part) for part in parts)
    if project is not None:
        return f"projects.{project}.{key}"
    return f"parameters.{key}"


def _config_key_path(project, *parts):
    """Dot path for merged-parameters error messages."""
    key = ".".join(str(part) for part in parts)
    if project is not None:
        return f"projects.{project}.parameters.{key}"
    return f"parameters.{key}"


def _req(d, key, *, project=None, prefix=()):
    """Require *key* in dict *d* (a subsection of parameters)."""
    if not isinstance(d, dict) or key not in d:
        parts = prefix + (key,)
        raise KeyError(f"Missing required config key: {_config_key_path(project, *parts)}")
    return d[key]


def _req_path(p, *keys, project=None):
    """Require nested keys from the root merged parameters dict."""
    cur = p
    for i, k in enumerate(keys):
        if not isinstance(cur, dict) or k not in cur:
            raise KeyError(
                f"Missing required config key: {_config_key_path(project, *keys[: i + 1])}"
            )
        cur = cur[k]
    return cur


def _group_by_columns(cfg, key, *, project, prefix):
    """Require a group_by-style key; empty list allowed if present."""
    gb = _req(cfg, key, project=project, prefix=prefix)
    if isinstance(gb, list):
        return [str(x) for x in gb if x not in (None, "", "null", "NULL")]
    if isinstance(gb, str) and gb not in ("", "null", "NULL"):
        return [gb]
    if gb in (None, "", "null", "NULL"):
        return []
    raise ValueError(
        f"Invalid config value for {_config_key_path(project, *prefix, key)}: {gb!r}"
    )


def _treemix_block_size(tm, *, project):
    if "k" in tm:
        return tm["k"]
    if "block_size" in tm:
        return tm["block_size"]
    raise KeyError(
        f"Missing required config key: {_config_key_path(project, 'treemix', 'k')} "
        "(or treemix.block_size)"
    )


def parse_mainparams(path):
    """Return {KEY: value} from a STRUCTURE mainparams file."""
    out = {}
    try:
        with open(path) as fh:
            for line in fh:
                m = re.match(r'\s*#define\s+(\w+)\s+(\S+)', line)
                if m:
                    out[m.group(1)] = m.group(2)
    except FileNotFoundError:
        pass
    return out


def parse_vcf_stats(path):
    """Return dict with 'variants', 'rad_fragments', 'samples' from vcf_stats.txt."""
    result = {}
    try:
        with open(path) as fh:
            for line in fh:
                for key, label in [("variants",      "Number of variants:"),
                                   ("rad_fragments",  "Number of RAD fragments:"),
                                   ("samples",        "Number of samples:")]:
                    if line.startswith(label):
                        result[key] = line.split(":", 1)[1].strip()
    except FileNotFoundError:
        pass
    return result


def parse_depth_summary(path):
    """Return selected values from depth_summary.txt."""
    result = {}
    section = None
    key_map = {
        "Number of individuals": "individuals",
        "Number of sites": "sites",
        "Called genotypes with depth": "called_genotypes",
        "Overall mean depth across called genotypes": "overall_mean_depth",
    }
    try:
        with open(path) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line == "Per-individual mean depth":
                    section = "individual"
                    continue
                if line == "Per-site mean depth":
                    section = "site"
                    continue
                if ":" not in line:
                    continue
                label, value = [part.strip() for part in line.split(":", 1)]
                if label in key_map:
                    result[key_map[label]] = value
                elif section and label in {"Mean", "Median", "SD", "Minimum", "Maximum"}:
                    result[f"{section}_{label.lower()}_depth"] = value
    except FileNotFoundError:
        pass
    return result


def parse_samples_removed(path):
    """Rows of (sample, reason) from the combined exclusion table."""
    rows = []
    try:
        with open(path) as fh:
            header = fh.readline()
            if not header:
                return rows
            for line in fh:
                if not line.strip():
                    continue
                sample, reason = line.rstrip("\n").split("\t", 1)
                rows.append((sample, reason))
    except FileNotFoundError:
        return rows
    return rows


def samples_removed_sentence(rows, project, empty_msg=None):
    """One methods sentence naming each exclusion and its cause."""
    table = f"stats_samples/{project}.samples_removed.txt"
    if not rows:
        return empty_msg or "No individual was excluded."
    listed = "; ".join(f"{sample}, {reason}" for sample, reason in rows)
    if len(rows) == 1:
        opening = "One individual was excluded"
    else:
        opening = f"The following {len(rows)} individuals were excluded"
    return (
        f"{opening}: {listed}. "
        f"These exclusions (together with any other sample removals) are listed "
        f"in {table}."
    )


def _split_removed_rows(rows):
    """Split combined removals into relatedness vs individual-missingness rows."""
    rel, imiss = [], []
    for sample, reason in rows:
        if "missingness" in reason.lower():
            imiss.append((sample, reason))
        else:
            rel.append((sample, reason))
    return rel, imiss



def parse_imiss(path):
    """Mean per-individual missingness (F_MISS) from a vcftools .imiss file."""
    try:
        with open(path) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            if "F_MISS" not in header:
                return None
            idx = header.index("F_MISS")
            vals = []
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) > idx:
                    try:
                        vals.append(float(parts[idx]))
                    except ValueError:
                        pass
        return sum(vals) / len(vals) if vals else None
    except (FileNotFoundError, OSError):
        return None


def parse_snp_density(path):
    """Genome-wide and inside-ROH rows from roh_snp_density's summary table."""
    rows = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            row = dict(zip(header, parts))
            scope = row.get("scope")
            if scope in ("genome", "inside_roh"):
                rows[scope] = row
    if "genome" not in rows:
        raise ValueError(f"No genome row in SNP density summary: {path}")
    return rows


def _fmt_density(value):
    """Format a density for methods prose, or None when the value is missing."""
    if value is None or value == "NA" or value == "":
        return None
    text = f"{float(value):.2f}".rstrip("0").rstrip(".")
    return text


def snp_density_sentence(summary):
    """One methods sentence describing 1 Mb window density and density inside ROHs."""
    genome = summary["genome"]
    inside = summary.get("inside_roh", {})
    mean = _fmt_density(genome["mean_snps_per_window"])
    median = _fmt_density(genome["median_snps_per_window"])
    empty_pct = _fmt_density(float(genome["frac_windows_empty"]) * 100)
    comparable = genome.get("windows_comparable", "yes") == "yes"
    inside_density = _fmt_density(inside.get("snps_per_mb_of_span"))
    if inside_density is None:
        inside_clause = (
            "No ROH segments were called, so no within-segment SNP density was calculated."
        )
    else:
        inside_clause = (
            f"Within called ROH segments the density was {inside_density} SNPs/Mb, "
            f"counting only sequence that falls inside those segments."
        )
    sentence = (
        f"SNP density on this all-SNP dataset was {mean} SNPs per 1 Mb window "
        f"(median {median}; {empty_pct}% of windows contained no SNP). "
        f"Windows are non-overlapping and run from the start of each contig through its end, "
        f"so windows with no SNP are included. {inside_clause} "
    )
    if comparable:
        sentence += (
            "Lavanchy and Goudet (2023) compared this window density with about 2 SNPs/Mb "
            "for ranking individual inbreeding coefficients and about 11 SNPs/Mb for length "
            "distributions from a model-based caller."
        )
    else:
        sentence += (
            "The median contig is shorter than 1 Mb, so each window is a short locus and "
            "these per-Mb figures fall outside the genome-wide density comparison of "
            "Lavanchy and Goudet (2023)."
        )
    return sentence


def parse_versions(envs_dir):
    """
    Scan all *.yaml files in envs_dir and return {package_name_lower: version}.
    Handles dependency lines like:
        - bcftools=1.22
        - plink=1.90b6.12
        - r-pophelper=2.3.1
        - python>=3.9          (skipped – no pinned version)
    Also reads metadata comments for GitHub/CRAN packages not on conda:
        # methods_version: tess3r=1.1.0
    """
    versions = {}
    for yf in sorted(glob.glob(os.path.join(envs_dir, "*.yaml"))):
        try:
            with open(yf) as fh:
                in_deps = False
                for line in fh:
                    stripped = line.strip()
                    m_meta = re.match(
                        r'^#\s*methods_version:\s*([\w\-\.]+)=([^\s#]+)', stripped
                    )
                    if m_meta:
                        name = m_meta.group(1).lower()
                        ver  = m_meta.group(2)
                        if name not in versions:
                            versions[name] = ver
                        continue
                    if stripped == "dependencies:":
                        in_deps = True
                        continue
                    if in_deps:
                        if stripped.startswith("-"):
                            dep = stripped.lstrip("- ").strip()
                            # Only accept pinned exact versions (=), not ranges (>=, <=, ~=)
                            m = re.match(r'^([\w\-\.]+)=([^=><~\s\*]+)', dep)
                            if m:
                                name = m.group(1).lower()
                                ver  = m.group(2)
                                # Don't overwrite a version already found in an earlier file
                                if name not in versions:
                                    versions[name] = ver
        except Exception:
            pass
    return versions


def v(versions, key, fallback="[VERSION]"):
    """Look up a software version, return fallback string if not found."""
    return versions.get(key.lower(), fallback)


def vn(versions, key, fallback="[VERSION]"):
    """Return a normalised version string with v prefix, e.g. 'v2.1.0'."""
    raw = versions.get(key.lower())
    if not raw:
        return fallback
    return "v" + raw.replace("_", ".")


def k_str(k_list):
    """Return a comma-joined string of sorted K values, e.g. '1, 2, 3, 4, 5'."""
    return ", ".join(str(k) for k in sorted(int(k) for k in k_list))


# ── gather inputs ─────────────────────────────────────────────────────────────

analyses = snakemake.params.analyses        # {tool: bool}
p        = snakemake.params.parameters      # project parameters dict
project  = snakemake.params.project
envs_dir = snakemake.params.envs_dir

mainparams = parse_mainparams(snakemake.input.mainparams)
vcf_stats  = parse_vcf_stats(snakemake.input.vcf_stats)        # unlinked biallelic (thinned)
versions   = parse_versions(envs_dir)

# Per-dataset summary stats (counts + mean per-individual missingness).
vcf_stats_filtered  = parse_vcf_stats(snakemake.input.vcf_stats_filtered)
vcf_stats_biallelic = parse_vcf_stats(snakemake.input.vcf_stats_biallelic)
imiss_thinned   = parse_imiss(snakemake.input.imiss_thinned)
imiss_filtered  = parse_imiss(snakemake.input.imiss_filtered)
imiss_biallelic = parse_imiss(snakemake.input.imiss_biallelic)
depth_filtered  = parse_depth_summary(snakemake.input.depth_summary_filtered)
depth_biallelic = parse_depth_summary(snakemake.input.depth_summary_biallelic)
samples_removed = parse_samples_removed(snakemake.input.samples_removed)

n_snps     = vcf_stats.get("variants",      "[N_SNPS]")
n_loci     = vcf_stats.get("rad_fragments", "[N_RAD_LOCI]")
n_samples  = vcf_stats.get("samples",       "[N_SAMPLES]")
n_snps_biallelic = vcf_stats_biallelic.get("variants", "[N_SNPS]")

# ── dataset label from thinning strategy ─────────────────────────────────────

thinning_strat = _req_path(p, "thinning_strategy", project=project)
DATASET = {
    "thinning":   ("unlinked biallelic SNP dataset",       "biallelic_snps_thinned.vcf.gz"),
    "ld_pruning": ("LD-pruned biallelic SNP dataset",      "biallelic_snps_ld_pruned.vcf.gz"),
    "none":       ("all-biallelic SNP dataset",            "biallelic_snps_all.vcf.gz"),
}
if thinning_strat not in DATASET:
    raise ValueError(
        f"Invalid thinning_strategy {thinning_strat!r} for project {project!r}; "
        f"expected one of {sorted(DATASET)}"
    )
dataset_label, dataset_file = DATASET[thinning_strat]

# ── section builders ─────────────────────────────────────────────────────────

sections = []


# 1. Data filtering ────────────────────────────────────────────────────────────

vcf_filt  = _req_path(p, "vcf_filtering", project=project)
f_missing = _req(vcf_filt, "f_missing", project=project, prefix=("vcf_filtering",))
maf       = _req(vcf_filt, "maf", project=project, prefix=("vcf_filtering",))
mac       = int(_req(vcf_filt, "mac", project=project, prefix=("vcf_filtering",)))
max_ind_missing = float(
    _req(vcf_filt, "max_ind_missing", project=project, prefix=("vcf_filtering",))
)
rel_filt  = _req_path(p, "relatedness_filtering", project=project)
rel_on    = bool(_req(rel_filt, "enabled", project=project, prefix=("relatedness_filtering",)))
king_thr  = _req(rel_filt, "king_threshold", project=project, prefix=("relatedness_filtering",))
mac_thr   = _req(rel_filt, "mac_threshold", project=project, prefix=("relatedness_filtering",))
vcf_thin  = _req_path(p, "vcf_thinning", project=project)
thin_meth = _req(vcf_thin, "method", project=project, prefix=("vcf_thinning",))
ld        = _req_path(p, "ld_pruning", project=project)
ld_r2     = _req(ld, "r2", project=project, prefix=("ld_pruning",))
ld_win    = _req(ld, "window_size", project=project, prefix=("ld_pruning",))

rel_removed, imiss_removed = _split_removed_rows(samples_removed)

filt_parts = []

if rel_on:
    filt_parts.append(
        f"Many model-based clustering and ancestry methods assume that sampled "
        f"individuals are unrelated, because the presence of close relatives can "
        f"create spurious genetic clusters and bias allele-frequency estimates. "
        f"To identify and remove such individuals, pairwise kinship was therefore "
        f"estimated prior to SNP filtering using the KING-robust estimator "
        f"(Manichaikul et al. 2010) as implemented in PLINK 2 {vn(versions,'plink2')} "
        f"(Chang et al. 2015), computed from biallelic "
        f"variants with a minor allele count (MAC) of at least {mac_thr}. "
        f"The KING-robust coefficient estimates kinship directly from genotype "
        f"counts and is robust to population structure. Starting from the most "
        f"connected individuals, samples were greedily excluded until no remaining "
        f"pair had a kinship coefficient exceeding {king_thr}, the conventional "
        f"threshold corresponding to approximately second-degree relatives "
        f"(e.g. half-siblings, avuncular or grandparent-grandchild pairs). "
        f"{samples_removed_sentence(rel_removed, project, empty_msg='No individual was excluded by relatedness filtering.')}"
    )

if max_ind_missing < 1.0:
    filt_parts.append(
        f"Individuals with genotype missingness exceeding {max_ind_missing:g} "
        f"were then removed so that poorly genotyped samples would not inflate "
        f"site-level missingness or distort allele-frequency estimates. "
        f"{samples_removed_sentence(imiss_removed, project, empty_msg='No individual exceeded this missingness threshold.')}"
    )

miss_clause = (f"Sites with more than {100*f_missing:.0f}% missing genotype calls "
               f"across individuals were excluded to limit the influence of "
               f"poorly sequenced loci."
               if f_missing < 1.0 else
               "No per-site missingness filter was applied.")

# Filtering steps that define the all-SNP dataset, listed only when enabled.
_all_snp_steps = (["sample"]
                  + (["relatedness"] if rel_on else [])
                  + (["individual-missingness"] if max_ind_missing < 1.0 else [])
                  + (["site-missingness"] if f_missing < 1.0 else []))
all_snp_filters = (" and ".join([", ".join(_all_snp_steps[:-1]), _all_snp_steps[-1]])
                   if len(_all_snp_steps) > 1 else _all_snp_steps[0])
mac_clause = f"a minor allele count greater than {mac} (MAC > {mac})"
if maf > 0:
    maf_clause = (
        f", and a minimum minor allele frequency (MAF) of {maf:g} "
        f"(filters stacked with MAC)"
    )
else:
    maf_clause = (
        ", with no minimum minor allele frequency (MAF) threshold applied"
    )
filt_parts.append(
    f"SNP genotypes called by ipyrad were then filtered with bcftools "
    f"{vn(versions,'bcftools')} (Danecek et al. 2021). {miss_clause} The variant "
    f"set at this stage — every site passing {all_snp_filters} filtering, "
    f"including singletons and multiallelic SNPs — is referred to throughout as "
    f"the **all-SNP dataset**. "
    f"From it, variant sites were restricted to biallelic single-nucleotide "
    f"polymorphisms (i.e. sites with exactly two alleles, as required by most "
    f"downstream population-genetic software) with {mac_clause}{maf_clause}, "
    f"giving the **biallelic SNP dataset**. "
    f"Removing alleles at or below MAC = {mac} discards the rarest variants, "
    f"which carry little information for population-level inference and are "
    f"disproportionately likely to represent sequencing or genotyping error. "
    f"Filter settings and site/sample counts are summarised in "
    f"stats_vcf/{project}.filter_ledger.tsv."
)

if thinning_strat == "thinning":
    thin_desc = {
        "max_coverage": "the SNP genotyped in the greatest number of individuals "
                        "(maximum sample coverage), with ties broken at random",
        "random":       "a single SNP at random",
        "weighted":     "a single SNP at random, with each SNP weighted by the "
                        "number of individuals in which it was genotyped",
    }.get(thin_meth, thin_meth)
    vcf_thin_ties = _req(vcf_thin, "ties", project=project, prefix=("vcf_thinning",))
    vcf_thin_seed = _req(vcf_thin, "seed", project=project, prefix=("vcf_thinning",))
    if thin_meth != "max_coverage" or vcf_thin_ties == "random":
        thin_desc += f" (random seed {vcf_thin_seed})"
    filt_parts.append(
        f"SNPs located within the same RAD locus are separated by at most the "
        f"length of a sequencing read and share the same underlying genealogy, so "
        f"they are strongly physically linked and are not statistically "
        f"independent. Because methods such as STRUCTURE, ADMIXTURE and PCA assume "
        f"that markers are effectively unlinked, the biallelic SNP dataset was "
        f"thinned to a single SNP per RAD locus by retaining, within each locus, "
        f"{thin_desc}. "
        f"This produced the **unlinked biallelic SNP dataset**, which was used for "
        f"all analyses that assume linkage equilibrium."
    )
elif thinning_strat == "ld_pruning":
    filt_parts.append(
        f"Because linked SNPs violate the assumption of marker independence made "
        f"by clustering and ordination methods, the biallelic SNP dataset was "
        f"pruned for linkage disequilibrium (LD) using PLINK {vn(versions,'plink')} "
        f"(Chang et al. 2015). LD pruning was performed in physical windows of "
        f"{ld_win} kb, advanced one variant at a time and restricted to variants "
        f"on the same chromosome, recursively removing one "
        f"SNP from each pair whose squared correlation (r2) exceeded {ld_r2} until "
        f"no such pair remained within any window. This produced the "
        f"**LD-pruned biallelic SNP dataset** ({n_snps} SNPs, {n_samples} "
        f"individuals), used for analyses that assume approximate linkage "
        f"equilibrium."
    )
else:
    filt_parts.append(
        f"No thinning or LD pruning was applied; all {n_snps} biallelic SNPs were "
        f"retained as the **all-biallelic SNP dataset** ({n_samples} individuals)."
    )

if (analyses.get("pixy", False) or analyses.get("genome_scan", False)
        or analyses.get("stairwayplot2", False)):
    all_sites_users = []
    if analyses.get("pixy", False) or analyses.get("genome_scan", False):
        all_sites_users.append("pixy (Korunes & Samuk 2021)")
    if analyses.get("stairwayplot2", False):
        all_sites_users.append("site-frequency-spectrum construction")
    allsites_freq = bool(
        _req(vcf_filt, "allsites_polymorphic_filter", project=project, prefix=("vcf_filtering",))
    )
    if allsites_freq:
        bits = [f"MAC > {mac}"]
        if maf > 0:
            bits.append(f"MAF >= {maf:g}")
        allsites_freq_clause = (
            f"Polymorphic rows were then restricted to biallelic SNPs with "
            f"{' and '.join(bits)} (filters stacked when both apply). Invariant rows "
            f"(INFO/INVARIANT, ALT '.') were kept, so frequency filters were "
            f"not applied to monomorphic sites."
        )
    else:
        allsites_freq_clause = (
            "This dataset was not subjected to MAF or MAC filtering, so "
            "invariant and rare sites were retained."
        )
    if f_missing < 1.0:
        allsites_freq_clause = (
            f"The same per-site missingness threshold (F_MISSING > {f_missing:g}) "
            f"was applied to the all-sites VCF before downstream use. "
            + allsites_freq_clause
        )
    filt_parts.append(
        f"Estimators of nucleotide diversity, absolute divergence and the site "
        f"frequency spectrum require information on invariant (monomorphic) as "
        f"well as variable sites, because excluding invariant sites inflates "
        f"per-site estimates. A separate **all-sites dataset**, containing both "
        f"variable and invariant positions, was therefore reconstructed directly "
        f"from the ipyrad .loci output using a custom Python script. "
        f"{allsites_freq_clause} This dataset was used for "
        f"{' and '.join(all_sites_users)}."
    )

# Dataset summary: SNP/site counts and mean per-individual missingness per dataset.
def _fmt_int(value):
    try:
        return f"{int(value):,}"
    except (ValueError, TypeError):
        return str(value)


def _fmt_pct(value):
    return f"{100 * value:.1f}%" if value is not None else "an unrecorded fraction"


def _biallelic_filter_label(maf_value):
    """Short label for biallelic datasets, always stating the MAF filter."""
    if maf_value > 0:
        return f"biallelic SNPs with MAC > 1 and MAF ≥ {maf_value:g}"
    return "biallelic SNPs with MAC > 1 and no MAF filter"


def _fmt_depth(value, fallback):
    """Format a depth value to one decimal place for methods text."""
    if value is None:
        return fallback
    try:
        return f"{float(value):.1f}"
    except (TypeError, ValueError):
        return str(value)


def _fmt_depth_triplet(depth):
    """Headline mean depth plus medians of the per-individual and per-site distributions.

    The unweighted means of those distributions equal (or nearly equal) the
    overall mean across called genotypes, so medians are reported instead to
    show the typical individual/site under right-skewed coverage.
    """
    overall = _fmt_depth(depth.get("overall_mean_depth"), "[MEAN_DEPTH]")
    ind_med = _fmt_depth(depth.get("individual_median_depth"), "[IND_MEDIAN_DEPTH]")
    site_med = _fmt_depth(depth.get("site_median_depth"), "[SITE_MEDIAN_DEPTH]")
    return (
        f"mean depth across called genotypes was {overall}; "
        f"median depth per individual was {ind_med} and median depth per SNP "
        f"was {site_med}"
    )


ds_clauses = [
    f"the **all-SNP dataset** (all variant sites passing {all_snp_filters} "
    f"filtering; {_fmt_int(vcf_stats_filtered.get('variants', '[NA]'))} SNPs; "
    f"mean per-individual missingness {_fmt_pct(imiss_filtered)})",
    f"the **biallelic SNP dataset** ({_biallelic_filter_label(maf)}; "
    f"{_fmt_int(vcf_stats_biallelic.get('variants', '[NA]'))} SNPs; "
    f"{_fmt_pct(imiss_biallelic)})",
    f"the **{dataset_label}** used for most analyses "
    f"({_biallelic_filter_label(maf)}; {_fmt_int(n_snps)} SNPs across "
    f"{_fmt_int(n_loci)} RAD loci; {_fmt_pct(imiss_thinned)})",
]

filt_parts.append(
    f"In summary, across the {n_samples} retained individuals the workflow produced "
    f"the following genotype datasets, all spanning {_fmt_int(n_loci)} RAD loci: "
    + "; ".join(ds_clauses) + "."
)

filt_parts.append(
    f"Mean sequencing depth per individual and per SNP was calculated from the "
    f"genotype depths (DP) extracted with bcftools {vn(versions,'bcftools')}. In the all-SNP "
    f"dataset, {_fmt_depth_triplet(depth_filtered)}. In the biallelic SNP "
    f"dataset, {_fmt_depth_triplet(depth_biallelic)}."
)

sections.append(("Data filtering and dataset construction",
                 "\n\n".join(filt_parts)))


# 2. Population structure ──────────────────────────────────────────────────────

k_vals  = _req_path(p, "k_values", project=project)
k_tested = k_str(k_vals)   # e.g. "1, 2, 3, 4, 5, 6, 7, 8, 9"
_MAPMIXTURE_ANCESTRY_ANALYSES = (
    "structure", "faststructure", "admixture", "snmf",
    "alstructure", "tess3", "construct", "dapc",
)
uses_mapmixture_ancestry = any(
    analyses.get(a) for a in _MAPMIXTURE_ANCESTRY_ANALYSES
)
struct_parts = []

if analyses.get("structure", False):
    burnin  = mainparams.get("BURNIN",  "100000")
    numreps = mainparams.get("NUMREPS", "200000")
    reps    = _req_path(p, "structure", "replicates", project=project)
    struct_parts.append(
        f"Bayesian model-based clustering was performed with STRUCTURE "
        f"{vn(versions,'structure')} (Pritchard et al. 2000) on the {dataset_label} "
        f"({n_snps} SNPs, {n_samples} individuals). STRUCTURE assigns individuals "
        f"probabilistically to a predefined number of genetic clusters (K) by "
        f"seeking cluster allele frequencies and individual membership proportions "
        f"that jointly bring each cluster as close as possible to Hardy-Weinberg "
        f"and linkage equilibrium. Analyses used the admixture model, which allows "
        f"each individual to derive ancestry from more than one cluster "
        f"(NOADMIX = 0), with correlated allele frequencies among clusters "
        f"(FREQSCORR = 1) and the admixture parameter alpha inferred from the data "
        f"(INFERALPHA = 1). For each value of K = {k_tested}, "
        f"{reps} independent replicate runs were performed, each comprising a "
        f"burn-in of {int(burnin):,} Markov chain Monte Carlo (MCMC) iterations "
        f"discarded to allow convergence, followed by {int(numreps):,} iterations "
        f"from which parameters were estimated. Replicate runs at each K were "
        f"aligned to correct for label switching using the FullSearch algorithm in "
        f"the pophelper R package {vn(versions,'r-pophelper')} (Francis 2017). "
        f"The number of clusters best supported by the data was assessed with the "
        f"delta-K method of Evanno et al. (2005), which identifies the K at which "
        f"the second-order rate of change in the log-likelihood is greatest."
    )

if analyses.get("faststructure", False):
    fs = _req_path(p, "faststructure", project=project)
    tol   = _req(fs, "tol", project=project, prefix=("faststructure",))
    prior = _req(fs, "prior", project=project, prefix=("faststructure",))
    struct_parts.append(
        f"Ancestry proportions were estimated with fastStructure "
        f"{vn(versions,'faststructure')} (Raj et al. 2014) on the {dataset_label} "
        f"({n_snps} SNPs, {n_samples} individuals). fastStructure fits the same "
        f"admixture model as STRUCTURE but replaces MCMC sampling with a much "
        f"faster variational Bayesian approximation, making it practical for large "
        f"SNP datasets. The '{prior}' prior on allele frequencies was used, with "
        f"runs iterated to a convergence tolerance of {tol}. The model was fit for "
        f"each value of K = {k_tested}, and the range of K supporting the "
        f"data was determined with the chooseK.py utility distributed with "
        f"fastStructure, which reports the K maximising the marginal likelihood of "
        f"the data and the smallest K that captures the structure in the sample."
    )

if analyses.get("admixture", False):
    struct_parts.append(
        f"Ancestry proportions were estimated by maximum likelihood with ADMIXTURE "
        f"{vn(versions,'admixture')} "
        f"(Alexander et al. 2009) on the {dataset_label} ({n_snps} SNPs, "
        f"{n_samples} individuals). ADMIXTURE uses the same admixture likelihood as "
        f"STRUCTURE but maximises it numerically rather than sampling from the "
        f"posterior, yielding point estimates of ancestry very rapidly. The model "
        f"was fit for each value of K = {k_tested}. For every K, ADMIXTURE's "
        f"built-in five-fold cross-validation procedure was used: the genotype "
        f"matrix is divided into five parts, each in turn masked and predicted from "
        f"the remainder, and the K minimising the resulting cross-validation error "
        f"is taken as the best-supported number of clusters."
    )

if analyses.get("tess3", False):
    tp = _req_path(p, "tess3", project=project)
    reps = _req(tp, "replicates", project=project, prefix=("tess3",))
    max_iter = _req(tp, "max_iteration", project=project, prefix=("tess3",))
    tol = _req(tp, "tolerance", project=project, prefix=("tess3",))
    ploidy = _req(tp, "ploidy", project=project, prefix=("tess3",))
    method = _req(tp, "method", project=project, prefix=("tess3",))
    mask = _req(tp, "mask", project=project, prefix=("tess3",))
    crossvalid = bool(_req(tp, "crossvalid", project=project, prefix=("tess3",)))
    crossentropy = bool(_req(tp, "crossentropy", project=project, prefix=("tess3",)))
    score_desc = "training RMSE across replicate runs"
    if crossvalid and mask and float(mask) > 0:
        score_desc = (
            "masked cross-validation RMSE"
            if not crossentropy
            else "masked cross-validation cross-entropy"
        )
    elif crossentropy:
        score_desc = "cross-entropy across replicate runs"
    struct_parts.append(
        f"Spatial ancestry coefficients were estimated with tess3r "
        f"{vn(versions,'tess3r')} (Caye et al. 2016) on the {dataset_label} ({n_snps} SNPs, "
        f"{n_samples} individuals), using sample coordinates from the population "
        f"metadata. Genotypes were converted from VCF GT fields to alternate-allele "
        f"dosage matrices before analysis. tess3r fits a geographically "
        f"constrained non-negative matrix factorisation in which ancestry coefficients "
        f"are regularised toward smooth spatial variation. This makes it useful for "
        f"rapidly visualising spatial ancestry gradients and for comparing spatially "
        f"smoothed ancestry solutions with non-spatial clustering results, while "
        f"recognising that the method smooths Q values rather than explicitly "
        f"modelling relatedness decay under isolation by distance. The model was fit "
        f"for each value of K = {k_tested}, with ploidy = {ploidy}, method "
        f"\"{method}\", {reps} replicate start(s), a maximum of "
        f"{int(max_iter):,} iterations, and a convergence tolerance of {tol}. "
        f"The number of ancestral populations was evaluated from {score_desc} "
        f"across K (tess3r choose-K plot). For each K, tess3r interpolated "
        f"surfaces and ggtess3Q ggplot maps were also produced; cross-entropy "
        f"summaries were inspected."
    )

if analyses.get("snmf", False):
    sp = _req_path(p, "snmf", project=project)
    reps      = _req(sp, "repetitions", project=project, prefix=("snmf",))
    alpha     = _req(sp, "alpha", project=project, prefix=("snmf",))
    ploidy    = _req(sp, "ploidy", project=project, prefix=("snmf",))
    tol       = _req(sp, "tolerance", project=project, prefix=("snmf",))
    iters     = _req(sp, "iterations", project=project, prefix=("snmf",))
    pct       = _req(sp, "percentage", project=project, prefix=("snmf",))
    struct_parts.append(
        f"As a fast complement to the model-based clustering above, ancestry "
        f"proportions were also estimated with sparse non-negative matrix "
        f"factorisation as implemented in sNMF (Frichot et al. 2014) in the LEA R "
        f"package {vn(versions,'bioconductor-lea')} (Frichot & François 2015), on the {dataset_label} ({n_snps} SNPs, "
        f"{n_samples} individuals). Genotypes were converted from VCF GT fields to "
        f"alternate-allele dosages (0–{ploidy}, missing genotypes retained and "
        f"handled natively by sNMF). sNMF estimates individual ancestry coefficients "
        f"and ancestral allele frequencies by regularised least squares rather than "
        f"by fitting an explicit Hardy-Weinberg/linkage-equilibrium likelihood, which "
        f"makes it computationally efficient and comparatively robust to departures "
        f"from these assumptions, including the continuous allele-frequency gradients "
        f"produced by isolation by distance that can lead likelihood-based methods to "
        f"over-split clinal variation. The model was fit for each value of "
        f"K = {k_tested} with ploidy = {ploidy}, a regularisation parameter "
        f"alpha = {alpha}, a convergence tolerance of {tol}, and up to "
        f"{int(iters):,} iterations. For each K, {reps} independent runs were "
        f"performed and the run with the lowest cross-entropy was retained. The "
        f"number of ancestral populations was assessed from the cross-entropy "
        f"criterion, computed on a masked fraction ({pct}) of held-out genotypes "
        f"and minimised across K (Alexander & Lange 2011; Frichot et al. 2014)."
    )

if analyses.get("alstructure", False):
    ap = _req_path(p, "alstructure", project=project)
    a_ploidy = _req(ap, "ploidy", project=project, prefix=("alstructure",))
    a_svd    = _req(ap, "svd_method", project=project, prefix=("alstructure",))
    a_order  = _req(ap, "order_method", project=project, prefix=("alstructure",))
    struct_parts.append(
        f"Ancestry proportions were additionally estimated with ALStructure "
        f"{vn(versions,'alstructure')} (Cabreros & Storey 2019), a likelihood-free estimator of the same PSD "
        f"admixture model, on the {dataset_label} ({n_snps} SNPs, {n_samples} "
        f"individuals). Genotypes were converted from VCF GT fields to "
        f"alternate-allele dosages (0–{a_ploidy}); missing genotypes were "
        f"imputed by per-locus means within ALStructure (the package default, "
        f"required for the spectral estimation algorithm). ALStructure estimates "
        f"the latent admixture subspace "
        f"from the spectrum of a bias-corrected genotype covariance matrix and then "
        f"recovers ancestral allele frequencies and individual ancestry coefficients "
        f"by alternating least squares; being a deterministic spectral procedure "
        f"rather than MCMC or block-relaxation EM, it avoids random restarts and "
        f"local-optima/convergence issues and is comparatively robust to unbalanced "
        f"sampling. The number of ancestral populations was estimated natively from "
        f"the rank of the latent subspace with estimate_d (Leek 2011), and the "
        f"latent-subspace eigenvalue scree across K = {k_tested} was inspected to "
        f"corroborate it. The model was fit for each K = {k_tested} using the "
        f"\"{a_svd}\" SVD method and \"{a_order}\" cluster ordering."
    )

if analyses.get("evaladmix", False):
    eval_methods = []
    if analyses.get("admixture", False):
        eval_methods.append("ADMIXTURE")
    if analyses.get("faststructure", False):
        eval_methods.append("fastStructure")
    if analyses.get("structure", False):
        eval_methods.append("STRUCTURE")
    if eval_methods:
        methods_str = ", ".join(eval_methods)
        struct_parts.append(
            f"The adequacy of the inferred ancestry models was assessed with "
            f"evalAdmix (Garcia-Erill & Albrechtsen 2020), using the bias-corrected "
            f"estimator of van Waaij et al. (2023), for {methods_str}. evalAdmix "
            f"compares the residual correlation structure of genotypes not "
            f"explained by the fitted ancestry proportions against that expected "
            f"under the model, helping to identify misspecified K values or "
            f"populations with correlated ancestry not captured by the model."
        )
    if analyses.get("pcaone", False):
        struct_parts.append(
            f"The same residual-correlation test (van Waaij et al. 2023) was applied "
            f"to the PCA, using the first K - 1 principal components in place of the "
            f"ancestry proportions for K populations, to assess how many components "
            f"are needed to describe the population structure."
        )

if analyses.get("dapc", False):
    dp    = _req_path(p, "dapc", project=project)
    n_pca = _req(dp, "n_pca", project=project, prefix=("dapc",))
    n_da  = _req(dp, "n_da", project=project, prefix=("dapc",))
    # DAPC fits use k_values filtered to >= 2. The BIC curve also includes K = 1.
    dapc_ks   = [int(k) for k in k_vals if int(k) >= 2]
    k_tested_da = k_str(dapc_ks)
    struct_parts.append(
        f"Discriminant Analysis of Principal Components (DAPC; Jombart et al. 2010), "
        f"implemented in the adegenet R package {vn(versions,'r-adegenet')}, was performed on the {dataset_label} "
        f"({n_snps} SNPs, {n_samples} individuals). DAPC is a multivariate approach "
        f"that makes no assumptions about Hardy-Weinberg or linkage equilibrium: it "
        f"first transforms the genotypes with a principal component analysis to remove "
        f"correlations among alleles, then applies a discriminant analysis that "
        f"maximises among-group variation while minimising within-group variation. "
        f"The analysis was run separately for each value of K = {k_tested_da}, "
        f"each time retaining {n_pca} principal components and {n_da} discriminant "
        f"functions. The Bayesian Information Criterion (BIC) was computed for K = 1, "
        f"where every individual belongs to a single group, and for each K above, "
        f"and these values were compared to identify the best-supported number of "
        f"clusters; "
        f"the number of retained PCA components was kept well below the number of "
        f"individuals to avoid over-fitting."
    )

if analyses.get("spca", False):
    sp = _req_path(p, "spca", project=project)
    nfposi = _req(sp, "nfposi", project=project, prefix=("spca",))
    nfnega = _req(sp, "nfnega", project=project, prefix=("spca",))
    sp_nperm = _req(sp, "nperm", project=project, prefix=("spca",))
    struct_parts.append(
        f"Spatial principal component analysis (sPCA; Jombart et al. 2008), "
        f"implemented in the adegenet R package {vn(versions,'r-adegenet')}, was performed on the {dataset_label} "
        f"({n_snps} SNPs, {n_samples} individuals) using sample coordinates from "
        f"the population metadata. sPCA constructs Moran's eigenvector maps from "
        f"geographic positions and finds axes that explain genetic variation while "
        f"separating global structure (positive spatial autocorrelation, broad clines) "
        f"from local structure (negative autocorrelation, fine-scale patches). "
        f"The analysis retained {nfposi} global and {nfnega} local axes. "
        f"Global and local spatial structure was assessed with Monte Carlo tests "
        f"(global.rtest and local.rtest; {sp_nperm} permutations)."
    )

if analyses.get("construct", False):
    cp       = _req_path(p, "construct", project=project)
    n_iter   = _req(cp, "n_iterations", project=project, prefix=("construct",))
    n_chains = _req(cp, "n_chains", project=project, prefix=("construct",))
    struct_parts.append(
        f"To distinguish discrete population structure from structure arising "
        f"simply through isolation by distance, spatially explicit clustering was "
        f"performed with conStruct (Bradburd et al. 2018) on the {dataset_label} "
        f"({n_snps} SNPs, {n_samples} individuals). This analysis was included "
        f"because standard ancestry-clustering methods can partition continuous "
        f"isolation-by-distance gradients into apparently discrete clusters, often "
        f"assigning individuals near opposite ends of a sampled range to different "
        f"ancestry components and central individuals to apparent admixture. "
        f"Unlike methods that only impose spatial smoothness on ancestry coefficients, "
        f"conStruct models the decay of relatedness with geographic distance within "
        f"each layer and asks how much discrete structure remains after this "
        f"continuous spatial covariance has been accounted for. Models with "
        f"K = {k_tested} spatial layers were fit, each using {n_chains} MCMC "
        f"chain(s) of {n_iter:,} iterations. Spatial and non-spatial model fits, "
        f"cross-validation scores, and the contribution of each layer to the "
        f"explained covariance were compared to identify layer counts that improved "
        f"prediction without over-interpreting clinal variation as discrete "
        f"population structure."
    )

if analyses.get("treemix", False):
    tm = _req_path(p, "treemix", project=project)
    pop_col = _req(tm, "population_column", project=project, prefix=("treemix",))
    migration_edges = _req(tm, "migration_edges", project=project, prefix=("treemix",))
    if isinstance(migration_edges, int):
        migration_edges = [migration_edges]
    migration_str = ", ".join(str(int(m)) for m in migration_edges)
    optm_cfg = _req_path(p, "treemix", "optm", project=project)
    optm_method = _req(optm_cfg, "method", project=project, prefix=("treemix", "optm"))
    optm_reps = _req(optm_cfg, "replicates", project=project, prefix=("treemix", "optm"))
    root_value = _req(tm, "root", project=project, prefix=("treemix",))
    root_clause = (
        f"The starting tree was rooted with '{root_value}' before graph search. "
        if root_value not in [None, "", "null", "NULL"]
        else "No explicit root was configured, so graph searches were run without the recommended outgroup root. "
    )
    mlno_value = _req(tm, "mlno", project=project, prefix=("treemix",))
    allmigs_value = _req(tm, "allmigs", project=project, prefix=("treemix",))
    bootstrap_raw = _req(tm, "bootstrap", project=project, prefix=("treemix",))
    if isinstance(bootstrap_raw, bool):
        if bootstrap_raw:
            raise KeyError(
                f"treemix.bootstrap is true but missing dict keys "
                f"({_config_key_path(project, 'treemix', 'bootstrap')}.migration_edges, "
                f".replicates); use a mapping with enabled/migration_edges/replicates"
            )
        bootstrap_enabled = False
        bootstrap_edges = []
        bootstrap_reps = 0
    else:
        bootstrap_enabled = bool(
            _req(bootstrap_raw, "enabled", project=project, prefix=("treemix", "bootstrap"))
        )
        bootstrap_edges = _req(
            bootstrap_raw, "migration_edges", project=project, prefix=("treemix", "bootstrap")
        )
        if isinstance(bootstrap_edges, int):
            bootstrap_edges = [bootstrap_edges]
        bootstrap_reps = int(
            _req(bootstrap_raw, "replicates", project=project, prefix=("treemix", "bootstrap"))
        )
    bootstrap_edges_str = ", ".join(str(edge) for edge in bootstrap_edges) if bootstrap_edges else "none"
    tm_block_size = _treemix_block_size(tm, project=project)

    def _orientagraph_flag_text(flag, value):
        if value in [None, False, "", "null", "NULL"] or str(value).lower() in {"0", "false", "off", "none"}:
            return f"{flag} was not used"
        return flag

    struct_parts.append(
        f"Historical relationships among populations were inferred with "
        f"OrientAGraph {vn(versions,'orientagraph')} (Molloy et al. 2021), "
        f"which augments the TreeMix framework (Pickrell & Pritchard 2012), from "
        f"the {dataset_label} ({n_snps} SNPs, {n_samples} individuals). Individuals "
        f"were grouped into populations using the '{pop_col}' column of "
        f"indpopdata, and reference and alternate alleles were counted within "
        f"populations at each SNP to produce TreeMix-compatible input. "
        f"Graphs were fit with migration-edge counts m = {migration_str}, using "
        f"a block size of {tm_block_size} SNPs to account for linkage "
        f"when estimating the covariance matrix. {root_clause}"
        f"Maximum likelihood network orientation (MLNO) was configured as "
        f"`{_orientagraph_flag_text('-mlno', mlno_value)}`, and exhaustive "
        f"migration-edge search was configured as "
        f"`{_orientagraph_flag_text('-allmigs', allmigs_value)}`. For each migration-edge count, "
        f"bootstrap resampling was "
        f"{f'enabled for selected migration-edge counts m = {bootstrap_edges_str} with {bootstrap_reps} independent replicate(s) per m' if bootstrap_enabled else 'not enabled for the default maximum-likelihood graph fit'}. "
        f"The inferred graph and observed-minus-model covariance residuals were "
        f"plotted. Migration-edge support was summarized with OptM "
        f"{vn(versions,'r-optm')} using the {optm_method} method across "
        f"{optm_reps} independent run(s) per migration-edge count. OptM estimates "
        f"the most useful value of m from the second-order rate of change in "
        f"log-likelihood (delta-m), which prioritizes migration edges that improve "
        f"model fit rather than proving the true number of historical migration "
        f"events. Final log likelihoods were also compared across migration-edge "
        f"counts."
    )

if uses_mapmixture_ancestry:
    struct_parts.append(
        f"Before visualisation, genetic clusters were aligned to correct for label "
        f"switching by optimal linear-sum assignment (the Hungarian algorithm, as "
        f"implemented in the clue R package {vn(versions,'r-clue')}; Hornik 2005) of the "
        f"cluster columns of the ancestry matrices. Within each method, clusters "
        f"were matched progressively between successive values of K, so that a "
        f"cluster persisting across K retains its position while a newly split "
        f"cluster is assigned a new one; clusters were then anchored across methods "
        f"to a common reference method (ADMIXTURE where available) at each K. This "
        f"gives each genetic cluster a consistent colour across K values, across "
        f"methods, and across plots. Ancestry coefficients were then visualised as "
        f"barplots and pie-chart maps using the mapmixture R package "
        f"{vn(versions,'mapmixture')} (Jenkins 2024)."
    )

if struct_parts:
    sections.append(("Population structure and ancestry",
                     "\n\n".join(struct_parts)))


# 3. PCA / ordination ─────────────────────────────────────────────────────────

pca_parts = []

if analyses.get("pcaone", False):
    pp    = _req_path(p, "PCAone", project=project)
    n_pc  = _req(pp, "PCnum", project=project, prefix=("PCAone",))
    svd_m = _req(pp, "SVD_method", project=project, prefix=("PCAone",))
    SVD_NAMES = {0: "implicitly restarted Arnoldi (IRAM)",
                 1: "single-pass randomised SVD",
                 2: "window-based randomised SVD",
                 3: "full singular value decomposition"}
    svd_desc = SVD_NAMES.get(int(svd_m), f"method {svd_m}")
    pca_parts.append(
        f"Principal component analysis (PCA) was used as a model-free summary of "
        f"genetic variation, projecting individuals onto orthogonal axes that "
        f"successively capture the largest fractions of allele-frequency variance "
        f"and typically separating individuals by ancestry along the leading axes. "
        f"PCA was performed with PCAone {vn(versions,'pcaone')} "
        f"(Li, Meisner & Albrechtsen 2023) on the {dataset_label} ({n_snps} SNPs, "
        f"{n_samples} individuals), extracting the {n_pc} leading principal "
        f"components via {svd_desc}."
    )

if analyses.get("pcaone_emu", False):
    pp   = _req_path(p, "PCAone", project=project)
    n_pc = _req(pp, "PCnum", project=project, prefix=("PCAone",))
    compare_clause = (
        " The results were compared with the standard PCA above."
        if analyses.get("pcaone", False)
        else ""
    )
    pca_parts.append(
        f"Because missing genotypes can distort principal components, PCA was also "
        f"run in EMU mode (Meisner et al. 2021) within PCAone "
        f"{vn(versions,'pcaone')}, which uses an expectation-maximisation algorithm "
        f"to model missing data while estimating the {n_pc} leading principal "
        f"components.{compare_clause}"
    )

if analyses.get("winpca", False):
    wp = _req_path(p, "winpca", project=project)
    window = _req(wp, "window_size", project=project, prefix=("winpca",))
    increment = _req(wp, "increment", project=project, prefix=("winpca",))
    snp_win = bool(_req(wp, "snp_windows", project=project, prefix=("winpca",)))
    wp_min_snps = _req(wp, "min_snps", project=project, prefix=("winpca",))
    wp_min_maf = _req(wp, "min_maf", project=project, prefix=("winpca",))
    wp_polarize = _req(wp, "polarize", project=project, prefix=("winpca",))
    win_mode = (
        f"SNP-count windows (--x) of {window} SNPs stepped by {increment} SNPs"
        if snp_win
        else f"base-pair windows of {window:,} bp stepped by {increment:,} bp"
    )
    pca_parts.append(
        f"To summarise how principal components vary along chromosomes, windowed PCA "
        f"was performed with WinPCA {vn(versions,'winpca')} on the unthinned "
        f"{dataset_label} ({n_snps} SNPs, {n_samples} individuals). Contigs with "
        f"at least {wp_min_snps} SNPs and sufficient span for "
        f"multiple windows were analysed using {win_mode}, with MAF ≥ "
        f"{wp_min_maf} and polarisation "
        f"\"{wp_polarize}\". Interactive HTML plots of windowed "
        f"PC1, PC2, and heterozygosity along each selected contig were produced; "
        f"when at least two contigs passed selection, genome-wide HTML summaries "
        f"combining chromosomes were also generated."
    )

if analyses.get("emupca", False):
    emu_p  = _req_path(p, "EMU", project=project)
    eig    = _req(emu_p, "eig", project=project, prefix=("EMU",))
    eig_out = _req(emu_p, "eig_out", project=project, prefix=("EMU",))
    pca_parts.append(
        f"Principal component analysis accommodating missing genotypes was also "
        f"performed with EMU (Meisner et al. 2021) on the {dataset_label} "
        f"({n_snps} SNPs, {n_samples} individuals), extracting principal "
        f"components {eig} through {eig_out}."
    )

if analyses.get("pcoa", False):
    pca_parts.append(
        f"Principal coordinates analysis (PCoA), the distance-based analogue of "
        f"PCA, was performed on the pairwise genetic distance matrices described "
        f"below using the cmdscale function in R {vn(versions,'r-base')}, embedding individuals in a "
        f"low-dimensional space that preserves their pairwise genetic distances as "
        f"faithfully as possible."
    )

if pca_parts:
    sections.append(("Principal component analysis",
                     "\n\n".join(pca_parts)))


# 4. Genetic diversity ────────────────────────────────────────────────────────

div_parts = []

if analyses.get("pixy", False):
    pp     = _req_path(p, "pixy", project=project)
    stats  = _req(pp, "stats", project=project, prefix=("pixy",))
    win    = _req(pp, "window_size", project=project, prefix=("pixy",))
    nboot  = _req(pp, "bootstrap_replicates", project=project, prefix=("pixy",))
    STAT_LABELS = {"pi":  "nucleotide diversity (pi, the average number of "
                          "pairwise differences per site within populations)",
                   "fst": "Fst (the proportion of total genetic variance due to "
                          "differences between populations)",
                   "dxy": "Dxy (absolute nucleotide divergence between populations)",
                   "watterson_theta": "Watterson's theta (a segregating-site "
                                      "estimator of the population mutation rate)",
                   "tajima_d": "Tajima's D (the standardised contrast between pi "
                               "and Watterson's theta)"}
    labels = [STAT_LABELS.get(s, s) for s in stats]
    if len(labels) == 1:
        stats_str = labels[0]
    elif len(labels) == 2:
        stats_str = f"{labels[0]} and {labels[1]}"
    else:
        stats_str = ", ".join(labels[:-1]) + f", and {labels[-1]}"
    verb = "was" if len(stats) == 1 else "were"
    uses_theta_or_d = any(s in ("watterson_theta", "tajima_d") for s in stats)
    bailey_cite = (
        " Watterson's theta and Tajima's D used the missing-data-aware estimators "
        "of Bailey, Stevison & Samuk (2025)."
        if uses_theta_or_d else ""
    )
    agg_bits = []
    pi_dxy = [name for name, key in (("pi", "pi"), ("Dxy", "dxy")) if key in stats]
    if pi_dxy:
        joined_pi = " and ".join(pi_dxy)
        agg_bits.append(
            f"for {joined_pi} the ratio of summed pairwise differences to summed "
            f"pairwise comparisons"
        )
    if "fst" in stats:
        _fst_labels = {"wc": "Weir and Cockerham", "hudson": "Hudson"}
        raw_ft = _req(pp, "fst_types", project=project, prefix=("pixy",))
        if isinstance(raw_ft, str):
            fst_types = [t.strip().lower() for t in raw_ft.replace(",", " ").split() if t.strip()]
        else:
            fst_types = [str(t).strip().lower() for t in raw_ft if str(t).strip()]
        if not fst_types:
            raise ValueError(
                f"Empty pixy.fst_types for project {project!r} but fst is in pixy.stats"
            )
        named = [_fst_labels.get(t, t) for t in fst_types]
        if len(named) == 1:
            fst_label = named[0]
        elif len(named) == 2:
            fst_label = f"{named[0]} and {named[1]}"
        else:
            fst_label = ", ".join(named[:-1]) + f", and {named[-1]}"
        agg_bits.append(
            f"for Fst ({fst_label}) the ratio of summed estimator components "
            f"from pixy --fst_components"
        )
    if "watterson_theta" in stats:
        agg_bits.append(
            "for Watterson's theta the ratio of summed raw theta to summed sites"
        )
    if "tajima_d" in stats:
        agg_bits.append(
            "for Tajima's D by summing raw pi and raw Watterson components and "
            "recomputing the denominator once from the pooled mean number of "
            "observed alleles and the summed mutation count in "
            "--tajima_components (tajima_d_components; Bailey et al. 2025)"
        )
    if len(agg_bits) == 1:
        agg_list = agg_bits[0]
    elif len(agg_bits) == 2:
        agg_list = f"{agg_bits[0]} and {agg_bits[1]}"
    else:
        agg_list = "; ".join(agg_bits[:-1]) + f"; and {agg_bits[-1]}"
    agg_text = (
        f"Genome-wide summaries were obtained by summing raw window components "
        f"and recomputing each statistic, rather than averaging per-window "
        f"values: {agg_list}. "
        f"Uncertainty was quantified by bootstrap resampling of windows with "
        f"replacement ({nboot:,} replicates) and recomputing each aggregated "
        f"statistic; 95% confidence intervals were the 2.5th and 97.5th "
        f"percentiles of that bootstrap distribution. These intervals "
        f"therefore reflect sampling variation across genomic windows rather "
        f"than uncertainty arising from the finite number of individuals."
    )
    div_parts.append(
        f"Within- and between-population genetic diversity was quantified with "
        f"pixy {vn(versions,'pixy')} (Korunes & Samuk 2021), which estimates "
        f"{stats_str}.{bailey_cite} pixy computes these statistics directly from "
        f"the all-sites dataset, counting both variable and invariant positions "
        f"so that missing data do not bias per-site estimates. Statistics {verb} "
        f"calculated in non-overlapping windows of {win:,} bp. {agg_text}"
    )

if analyses.get("popgenstats", False):
    hp = _req_path(p, "popgenstats", project=project)
    hf_pops = _group_by_columns(hp, "group_by", project=project, prefix=("popgenstats",))
    if not hf_pops:
        raise ValueError(
            f"popgenstats.group_by is empty for project {project!r}; "
            "methods text cannot name grouping columns"
        )
    hf_pop = (
        ", ".join(f"'{c}'" for c in hf_pops[:-1])
        + (f" and '{hf_pops[-1]}'" if len(hf_pops) > 1 else f"'{hf_pops[0]}'")
    )
    hf_min_ind = int(_req(hp, "min_individuals", project=project, prefix=("popgenstats",)))
    hf_nboot = int(_req(hp, "nboot", project=project, prefix=("popgenstats",)))
    hf_group_clause = (
        f"each of the {hf_pop} columns"
        if len(hf_pops) > 1
        else f"the {hf_pop} column"
    )
    n_snps_all = _fmt_int(vcf_stats_filtered.get("variants", "[NA]"))
    hf_body = (
        f"population-genetic summary statistics were computed with the hierfstat "
        f"R package {vn(versions,'hierfstat')} (Goudet 2005) and the poppr R package "
        f"{vn(versions,'r-poppr')} (Kamvar et al. 2014), for populations defined by "
        f"{hf_group_clause} of the individual metadata (retaining populations with "
        f"at least {hf_min_ind} individuals). Population-specific Fst and Fis were "
        f"estimated with the dosage-based method of Weir & Goudet (2017) from the "
        f"biallelic SNP dataset ({n_snps_biallelic} SNPs, {n_samples} individuals) — "
        f"the un-thinned set, so that all biallelic SNPs with MAC > 1 contributed — "
        f"together with observed heterozygosity (Ho) and Nei & Chesser (1983) gene "
        f"diversity (Hs). Separately, Weir & Cockerham (1984) estimators of Ho, gene "
        f"diversity (He/Hs), Fis and overall Fst were obtained with hierfstat "
        f"basic.stats from the all-SNP dataset ({n_snps_all} variant sites, "
        f"{n_samples} individuals), along with pairwise Fst (pairwise.WCfst) and "
        f"{hf_nboot}-replicate bootstrap 95% confidence intervals (boot.ppfst), "
        f"rarefied allelic richness (allelic.richness), and private-allele counts "
        f"(poppr private_alleles)."
    )
    if analyses.get("pixy", False):
        div_parts.append(
            "As a SNP-based complement to the sequence-diversity estimates above, "
            + hf_body
        )
    else:
        div_parts.append(hf_body[0].upper() + hf_body[1:])


if analyses.get("genome_scan", False):
    gs     = _req_path(p, "genome_scan", project=project)
    pop1   = _req(gs, "pop1", project=project, prefix=("genome_scan",))
    pop2   = _req(gs, "pop2", project=project, prefix=("genome_scan",))
    w_fst  = _req(gs, "window_size_fst", project=project, prefix=("genome_scan",))
    w_pi   = _req(gs, "window_size_pi", project=project, prefix=("genome_scan",))
    w_dxy  = _req(gs, "window_size_dxy", project=project, prefix=("genome_scan",))
    gs_fst_type = str(_req(gs, "fst_type", project=project, prefix=("genome_scan",))).strip().lower()
    if not gs_fst_type:
        raise ValueError(f"Empty genome_scan.fst_type for project {project!r}")
    gs_fst_name = {"wc": "Weir and Cockerham", "hudson": "Hudson"}.get(
        gs_fst_type, gs_fst_type
    )
    div_parts.append(
        f"Genome-wide scans of differentiation between {pop1} and {pop2} were "
        f"performed with pixy {vn(versions,'pixy')} on the all-sites dataset, "
        f"retaining only individuals assigned to the two focal groups. Sliding-window "
        f"estimates of {gs_fst_name} F_ST (window size {w_fst:,} bp), nucleotide diversity "
        f"pi (window size {w_pi:,} bp), and absolute divergence Dxy "
        f"(window size {w_dxy:,} bp) were plotted along the genome to "
        f"localise regions of elevated differentiation or diversity."
    )

if analyses.get("amova", False):
    ap     = _req_path(p, "amova", project=project)
    strata = _req(ap, "strata", project=project, prefix=("amova",))
    nperm  = _req(ap, "nperm", project=project, prefix=("amova",))
    strata_str = " and ".join(strata) if strata else "[hierarchical groupings]"
    div_parts.append(
        f"The hierarchical partitioning of genetic variance was tested with an "
        f"analysis of molecular variance (AMOVA; Excoffier et al. 1992), which "
        f"decomposes the total genetic variance into components attributable to "
        f"different levels of a sampling hierarchy. AMOVA was carried out in R with "
        f"the poppr package (Kamvar et al. 2014) on the {dataset_label}, "
        f"partitioning variance among {strata_str}. The statistical significance of "
        f"each variance component was assessed with {nperm} random permutations of "
        f"individuals among groups."
    )

if div_parts:
    sections.append(("Genetic diversity and differentiation",
                     "\n\n".join(div_parts)))


# 5. Genetic distances and networks ───────────────────────────────────────────

dist_parts = []

# Dosage distances (Kosman, Euclidean, average squared) are targets of gen_dist
# and are also built whenever PCoA is enabled, even if gen_dist itself is off.
# The p-distance is a gen_dist (and NeighborNet) target only.
_dosage_clause = (
    f"Because distance-based methods do not assume that markers are unlinked, "
    f"three dosage-based distances were calculated from the biallelic SNP dataset "
    f"({n_snps_biallelic} SNPs, {n_samples} individuals), read from PLINK binary "
    f"files via the bed-reader library: "
    f"(i) the Kosman-Leonard distance (Kosman & Leonard 2005), a distance "
    f"designed for diploid codominant markers that scores heterozygotes as "
    f"intermediate between the two homozygotes and averages per-locus "
    f"dissimilarities over loci scored in both individuals; "
    f"(ii) the Euclidean distance between per-SNP allele-dosage vectors "
    f"(coded 0, 1, 2 for the number of copies of the alternate allele), with "
    f"missing genotypes replaced by the per-SNP mean; and "
    f"(iii) the average squared genotype difference (the bed2diffs formulation "
    f"of EEMS; Petkova et al. 2016), in which similarity is the genotype Gram "
    f"matrix divided by the number of sites and the pairwise difference is "
    f"s_ii + s_jj - 2 s_ij."
)
_pdist_clause = (
    f"In addition, a pairwise p-distance was computed from the "
    f"all-SNP dataset ({_fmt_int(vcf_stats_filtered.get('variants', '[NA]'))} "
    f"variant sites, {n_samples} individuals) — the same dataset used by "
    f"fineRADstructure, i.e. before the biallelic, MAC/MAF and thinning "
    f"filters — as the pairwise mean of |g_i - g_j| / 2 over biallelic variant "
    f"sites scored in both individuals (multiallelic sites excluded)."
)
if analyses.get("gen_dist", False):
    dist_parts.append(
        f"To summarise overall genetic similarity among individuals independently "
        f"of any population model, four complementary pairwise genetic distance "
        f"matrices were computed with custom Python scripts. {_dosage_clause} "
        f"{_pdist_clause}"
    )
elif analyses.get("pcoa", False):
    dist_parts.append(
        f"To summarise overall genetic similarity among individuals independently "
        f"of any population model, and as input to the principal coordinates "
        f"analysis above, pairwise genetic distance matrices were computed with "
        f"custom Python scripts. {_dosage_clause}"
    )

if analyses.get("neighbornet", False):
    nn = _req_path(p, "neighbornet", project=project)
    nn_color  = _req(nn, "color_by", project=project, prefix=("neighbornet",))
    nn_order  = _req(nn, "ordering_method", project=project, prefix=("neighbornet",))
    nn_infer  = _req(nn, "inference_method", project=project, prefix=("neighbornet",))
    color_str = ", ".join(nn_color) if isinstance(nn_color, list) else nn_color
    # If the genetic-distance section above already defined the p-distance, refer
    # back to it; otherwise describe its computation here so this paragraph is
    # self-contained.
    if analyses.get("gen_dist", False):
        pdist_clause = "the p-distance matrix described above"
    else:
        pdist_clause = (
            f"a pairwise p-distance matrix, computed with a custom Python script "
            f"from the all-SNP dataset "
            f"({_fmt_int(vcf_stats_filtered.get('variants', '[NA]'))} variant sites, "
            f"{n_samples} individuals) — the same dataset used by fineRADstructure, "
            f"i.e. before the biallelic, MAC/MAF and thinning filters — as the pairwise mean of "
            f"|g_i - g_j| / 2 over biallelic variant sites scored in both individuals "
            f"(multiallelic sites excluded)"
        )
    dist_parts.append(
        f"To visualise relationships among individuals while allowing for "
        f"conflicting or reticulate signal (which a strictly bifurcating tree "
        f"cannot represent), a NeighborNet split network (Bryant & Moulton 2004) "
        f"was constructed with the fastnntr R package (Newell & McMaster 2025; "
        f"Fast-NNT v0.2.5), using {nn_order} ordering and {nn_infer} split-weight "
        f"inference, with tips coloured by {color_str}. The network was built from "
        f"{pdist_clause}, and drawn from phangorn's planar split-graph coordinates "
        f"(tanggle::ggsplitnet), alongside phangorn's reference plot.networx rendering."
    )

if dist_parts:
    dist_title = (
        "Genetic distances and networks"
        if analyses.get("neighbornet", False)
        else "Genetic distances"
    )
    sections.append((dist_title, "\n\n".join(dist_parts)))


# 6. Phylogenetics ────────────────────────────────────────────────────────────

phy_parts = []

for iq_key, label in [("iqtree",        ""),
                      ("iqtree_trimal", " with trimAl alignment trimming"),
                      ("iqtree_robust", " (robust-phylogeny mode)")]:
    if not analyses.get(iq_key, False):
        continue
    ip       = _req_path(p, "iqtree", project=project)
    model    = _req(ip, "model", project=project, prefix=("iqtree",))
    boots    = _req(ip, "bootstraps", project=project, prefix=("iqtree",))
    outgroup = _req(ip, "outgroup", project=project, prefix=("iqtree",))
    supp_thr = _req(ip, "support_threshold", project=project, prefix=("iqtree",))

    model_clause = (
        "the best-fit nucleotide substitution model selected automatically by "
        "ModelFinder (Kalyaanamoorthy et al. 2017) according to the Bayesian "
        "Information Criterion"
        if model == "MFP" else f"the {model} substitution model"
    )
    root_clause = (f"rooted with {outgroup} as the outgroup"
                   if outgroup else "midpoint-rooted")

    trimal_clause = ""
    if iq_key == "iqtree_trimal":
        trimal_cfg = _req_path(p, "trimal", project=project)
        gt = _req(trimal_cfg, "gt", project=project, prefix=("trimal",))
        trimal_clause = (
            f" Prior to tree inference, poorly aligned and gap-rich columns were "
            f"removed with trimAl {vn(versions,'trimal')} "
            f"(Capella-Gutierrez et al. 2009) using a gap threshold of {gt}, which "
            f"discards alignment columns present in fewer than {100*gt:.0f}% of "
            f"individuals."
        )

    phy_parts.append(
        f"A maximum-likelihood phylogeny{label} was inferred from a concatenated "
        f"RAD-seq sequence alignment built from the ipyrad .loci file after restricting "
        f"to individuals retained in the filtered dataset, using IQ-TREE 2 "
        f"{vn(versions,'iqtree')} (Minh et al. 2020) under {model_clause}.{trimal_clause} "
        f"The tree maximising the likelihood of the alignment under this model was "
        f"retained, and branch support was estimated from {boots:,} ultrafast "
        f"bootstrap replicates (Hoang et al. 2018), a resampling procedure that "
        f"quantifies how consistently each clade is recovered; nodes with less than "
        f"{supp_thr}% support are not shown. The tree was {root_clause} for display."
    )

if analyses.get("njtree", False):
    nj = _req_path(p, "njtree", project=project)
    dist_model = _req(nj, "distance_model", project=project, prefix=("njtree",))
    boots = int(_req(nj, "bootstraps", project=project, prefix=("njtree",)))
    supp_thr = _req(nj, "support_threshold", project=project, prefix=("njtree",))
    dist_name = (
        "Kimura's two-parameter distance"
        if dist_model == "kim"
        else "Jukes-Cantor distance"
    )
    boot_clause = (
        f"Branch support was estimated from {boots:,} bootstrap replicates; "
        f"nodes with less than {supp_thr}% support are not shown."
        if boots > 0
        else "No bootstrap support values were computed."
    )
    phy_parts.append(
        f"A neighbour-joining phylogeny was inferred from the same concatenated "
        f"RAD-seq sequence alignment built from the ipyrad .loci file after "
        f"restricting to individuals retained in the filtered dataset, using "
        f"RapidNJ {vn(versions, 'rapidnj')} (Simonsen et al. 2008). "
        f"Pairwise distances were computed under {dist_name}, and the tree was "
        f"reconstructed with the neighbour-joining algorithm. {boot_clause} "
        f"The tree was displayed unrooted."
    )

if analyses.get("rapidnj_snp", False):
    snp = _req_path(p, "rapidnj_snp", project=project)
    dist_model = _req(snp, "distance_model", project=project, prefix=("rapidnj_snp",))
    boots = int(_req(snp, "bootstraps", project=project, prefix=("rapidnj_snp",)))
    supp_thr = _req(snp, "support_threshold", project=project, prefix=("rapidnj_snp",))
    dist_name = (
        "Kimura's two-parameter distance"
        if dist_model == "kim"
        else "Jukes-Cantor distance"
    )
    boot_clause = (
        f"Branch support was estimated from {boots:,} bootstrap replicates; "
        f"nodes with less than {supp_thr}% support are not shown."
        if boots > 0
        else "No bootstrap support values were computed."
    )
    phy_parts.append(
        f"A second neighbour-joining phylogeny (rapidnj-snp) was inferred from "
        f"variable sites only: biallelic SNPs from the filtered analysis VCF were "
        f"encoded as a sequence alignment (homozygotes as the corresponding base, "
        f"heterozygotes as IUPAC ambiguity codes, missing genotypes as N) and "
        f"analysed with RapidNJ {vn(versions, 'rapidnj')} (Simonsen et al. 2008) "
        f"under {dist_name}. {boot_clause} The tree was displayed unrooted."
    )

if analyses.get("fineradstructure", False):
    fr  = _req_path(p, "fineradstructure", project=project)
    cl  = _req_path(p, "fineradstructure", "cluster", project=project)
    mc  = _req(cl, "mcmc_iterations", project=project, prefix=("fineradstructure", "cluster"))
    bi  = _req(cl, "burnin", project=project, prefix=("fineradstructure", "cluster"))
    th  = _req(cl, "thinning", project=project, prefix=("fineradstructure", "cluster"))
    fr_tree = _req_path(p, "fineradstructure", "tree", project=project)
    mct = _req(fr_tree, "mcmc_iterations", project=project, prefix=("fineradstructure", "tree"))
    # f_missing is the only variant filter that touches the fineRADstructure input
    # (a site-level missingness filter; it removes gappy loci, not rare alleles).
    frs_missing_clause = (
        f", whose only variant filter is the removal of sites with more than "
        f"{100*f_missing:.0f}% missing genotype calls"
        if f_missing < 1.0
        else ""
    )
    phy_parts.append(
        f"Fine-scale population structure was additionally inferred from shared "
        f"co-ancestry with fineRADstructure {vn(versions, 'fineradstructure')} (Malinsky et al. "
        f"2018), a method tailored to RAD-seq data that exploits the haplotype "
        f"(phase) information available within each RAD locus and is sensitive to "
        f"recent shared ancestry. Because this co-ancestry signal is carried "
        f"disproportionately by rare alleles, fineRADstructure was run on the "
        f"all-SNP dataset{frs_missing_clause}, so that all SNPs (including "
        f"singletons and multiallelic sites) were retained without the minor "
        f"allele count, minor allele frequency, or one-SNP-per-locus thinning "
        f"filters applied to the other analyses, since those filters would remove "
        f"the variants most informative for recent co-ancestry. "
        f"RADpainter first summarised, for every pair of "
        f"individuals, the extent to which they share their most closely related "
        f"haplotypes, producing a pairwise co-ancestry matrix ({n_samples} "
        f"individuals). fineSTRUCTURE (Lawson et al. 2012) then clustered "
        f"individuals from this matrix using MCMC ({mc:,} sampling iterations "
        f"following a {bi:,}-iteration burn-in, sampled every {th:,} iterations), "
        f"and a co-ancestry tree relating the inferred clusters was built from "
        f"{mct:,} tree-building iterations."
    )

if phy_parts:
    sections.append(("Phylogenetic and co-ancestry analysis",
                     "\n\n".join(phy_parts)))


# 7. Relatedness and ROH ──────────────────────────────────────────────────────

rel_parts = []

if analyses.get("relatedness", False):
    rel_parts.append(
        f"Pairwise relatedness among the {n_samples} individuals was estimated "
        f"from the {dataset_label} using six complementary estimators, so that "
        f"conclusions did not depend on the assumptions of any single method: "
        f"(i) the Ajk genomic relatedness statistic of Yang et al. (2010), computed "
        f"with vcftools {vn(versions,'vcftools')} (Danecek et al. 2011) "
        f"using --relatedness within each population stratum defined from indpopdata; "
        f"(ii) the kinship coefficient of Manichaikul et al. (2010), computed with "
        f"vcftools --relatedness2 within each stratum; "
        f"(iii) the identity-by-descent proportion (PI_HAT) from PLINK "
        f"{vn(versions,'plink')} --genome within each stratum; "
        f"(iv) the KING-robust kinship coefficient from PLINK 2 "
        f"--make-king-table (Manichaikul et al. 2010) on the full sample; "
        f"(v) the Queller and Goodnight (1989) moment estimator "
        f"\\(R_{{xy}}\\) from the R related package (Wang 2011), calculated "
        f"within each population stratum; and (vi) PC-Relate kinship and IBD "
        f"probabilities from GENESIS (Conomos et al. 2015), run on the full sample "
        f"with PC-AiR ancestry adjustment for population structure. Together these "
        f"identify duplicate samples, close relatives, and broader patterns of "
        f"background relatedness."
    )

if analyses.get("roh", False):
    roh_cfg = _req_path(p, "roh", project=project)
    roh_group = _req(roh_cfg, "group_by", project=project, prefix=("roh",))
    group_str = " and ".join(roh_group) if isinstance(roh_group, list) else roh_group
    rel_parts.append(
        f"Runs of homozygosity (ROH) - long stretches of consecutive homozygous "
        f"genotypes that arise when an individual inherits identical haplotypes "
        f"from both parents and therefore signal recent inbreeding - were detected "
        f"with the roh model of bcftools {vn(versions,'bcftools')} "
        f"(Danecek et al. 2021). Because ROH detection relies on the density of "
        f"consecutive genotypes along each locus, ROH were called from the all-SNP "
        f"dataset, i.e. before the biallelic, minor-allele-count, and "
        f"one-SNP-per-locus thinning filters applied to the other analyses, since "
        f"thinning to one SNP per RAD locus would remove the consecutive sites that "
        f"ROH calling requires. The number and total length "
        f"of ROH were summarised per individual and compared across {group_str} "
        f"groups, and the proportion of the genome falling within ROH (F_ROH) was "
        f"used as a genomic estimate of the individual inbreeding coefficient. "
        f"ROH segments were classified by physical length as long (>5 Mb), "
        f"medium (1-5 Mb), or short (<1 Mb), corresponding approximately to "
        f"<10, 10-50, and >50 generations since common ancestry under "
        f"G = 100/(2 × cM) with cM estimated from megabases assuming a "
        f"uniform recombination rate of 1 cM/Mb. "
        f"{snp_density_sentence(parse_snp_density(snakemake.input.snp_density))}"
    )

if rel_parts:
    sections.append(("Relatedness and inbreeding",
                     "\n\n".join(rel_parts)))


# 7b. Demographic history (GONE2 / currentNe2) ────────────────────────────────

prep_text = None
if analyses.get("gone2", False) or analyses.get("currentne2", False):
    gone2_currentne2_common = _req_path(p, "gone2_currentne2_common", project=project)
    gone2_currentne2_common_pops = _group_by_columns(
        gone2_currentne2_common,
        "group_by",
        project=project,
        prefix=("gone2_currentne2_common",),
    )
    if not gone2_currentne2_common_pops:
        raise ValueError(
            f"gone2_currentne2_common.group_by is empty for project {project!r}"
        )
    gone2_currentne2_common_pop = (
        ", ".join(f"'{c}'" for c in gone2_currentne2_common_pops[:-1])
        + (f" and '{gone2_currentne2_common_pops[-1]}'" if len(gone2_currentne2_common_pops) > 1 else f"'{gone2_currentne2_common_pops[0]}'")
    )
    gone2_prefix = ("gone2_currentne2_common",)
    gone2_currentne2_common_rate = _req(
        gone2_currentne2_common, "recombination_rate_cM_per_Mb", project=project, prefix=gone2_prefix
    )
    gone2_currentne2_common_min_cm = _req(
        gone2_currentne2_common, "min_chromosome_cM", project=project, prefix=gone2_prefix
    )
    gone2_currentne2_common_min_ind = _req(
        gone2_currentne2_common, "min_individuals", project=project, prefix=gone2_prefix
    )
    gone2_currentne2_common_min_snps = _req(
        gone2_currentne2_common, "min_snps", project=project, prefix=gone2_prefix
    )
    gone2_currentne2_common_mac = _req(
        gone2_currentne2_common, "mac_threshold", project=project, prefix=gone2_prefix
    )
    _gone2_col_phrase = (
        f"each of the {gone2_currentne2_common_pop} columns"
        if len(gone2_currentne2_common_pops) > 1
        else f"the {gone2_currentne2_common_pop} column"
    )
    prep_text = (
        f"For LD-based Ne analyses, genotypes were prepared once per population "
        f"defined by {_gone2_col_phrase} of the individual metadata, retaining "
        f"populations with at least {gone2_currentne2_common_min_ind} individuals. For each population, "
        f"genotypes were taken from biallelic SNPs in the filtered VCF, before the "
        f"global minor-allele-count and minor-allele-frequency filters and without "
        f"one-SNP-per-locus thinning, because LD-based estimators require the "
        f"physically linked SNPs that thinning removes. Sites were then re-filtered "
        f"within the population to a minor allele count greater than "
        f"{gone2_currentne2_common_mac}, since rare variants inflate LD estimates "
        f"and hence bias Ne downwards. "
        f"Chromosomes with SNP-span genetic length ≤ {gone2_currentne2_common_min_cm:g} cM under a "
        f"constant recombination rate of {gone2_currentne2_common_rate:g} cM/Mb were excluded; "
        f"retained and excluded chromosomes were recorded in per-population "
        f"chromosome-filter tables. After filtering, populations with fewer than "
        f"{gone2_currentne2_common_min_snps} SNPs were discarded. The same per-population VCFs were "
        f"used as input to both GONE2 and currentNe2 when those analyses were enabled."
    )

if analyses.get("gone2", False):
    g2 = _req_path(p, "gone2", project=project)
    n_seeds = int(_req(g2, "n_seeds", project=project, prefix=("gone2",)))
    gone2_text = (
        f"Recent effective population size (Ne) trajectories were estimated with "
        f"GONE2 (Santiago et al. 2025) from linkage disequilibrium as a function "
        f"of genetic distance, using the shared per-population VCFs described above. "
        f"GONE2 was run with unphased diploid genotype coding (-g 0) and recombination "
        f"rate -r {gone2_currentne2_common_rate:g}. To obtain robust estimates, each "
        f"population analysis was repeated across {n_seeds} independent stochastic "
        f"seeds (-S); reported trajectories are the mean Ne across seeds, with "
        f"uncertainty summarized as ± 1 standard deviation (shaded ribbons), and "
        f"individual seed trajectories shown as faint background lines."
    )
    sections.append((
        "Demographic history",
        f"{prep_text} {gone2_text}" if prep_text else gone2_text,
    ))
    prep_text = None  # avoid repeating prep in currentNe2 section

if analyses.get("currentne2", False):
    c2 = _req_path(p, "currentne2", project=project)
    c2_parts = []
    if prep_text:
        c2_parts.append(prep_text)
    c2_parts.append(
        f"Contemporary effective population size (Ne) was estimated with "
        f"currentNe2 (Santiago et al. 2025) from linkage disequilibrium, using "
        f"the shared per-population VCFs"
        f"{' described above' if not prep_text else ''}. "
        f"currentNe2 was run with recombination rate -r {gone2_currentne2_common_rate:g}, "
        f"yielding a contemporary Ne point estimate with confidence intervals "
        f"for each retained population."
    )
    if bool(_req(c2, "metapopulation", project=project, prefix=("currentne2",))):
        c2_parts.append(
            "The metapopulation option (-x) was enabled to allow for two "
            "equal-sized subpopulations."
        )
    c2_k = _req(c2, "k", project=project, prefix=("currentne2",))
    if c2_k is not None:
        c2_parts.append(f"The full-sibling parameter was set to k={c2_k}.")
    sections.append(("Contemporary effective population size", " ".join(c2_parts)))


# 7c. Stairway Plot 2 (folded SFS) ────────────────────────────────────────────

if analyses.get("stairwayplot2", False):
    sp = _req_path(p, "stairwayplot2", project=project)
    sfs = _req_path(p, "stairwayplot2", "easysfs", project=project)
    sp_pops = _group_by_columns(sfs, "group_by", project=project, prefix=("stairwayplot2", "easysfs"))
    if not sp_pops:
        raise ValueError(
            f"stairwayplot2.easysfs.group_by is empty for project {project!r}"
        )
    sp_pop = (
        ", ".join(f"'{c}'" for c in sp_pops[:-1])
        + (f" and '{sp_pops[-1]}'" if len(sp_pops) > 1 else f"'{sp_pops[0]}'")
    )
    sp_min_ind = int(_req(sfs, "min_individuals", project=project, prefix=("stairwayplot2", "easysfs")))
    sp_ninput = int(_req(sp, "ninput", project=project, prefix=("stairwayplot2",)))
    sp_mu = _req(sp, "mu", project=project, prefix=("stairwayplot2",))
    sp_gen = _req(sp, "year_per_generation", project=project, prefix=("stairwayplot2",))
    sp_excl = bool(_req(sp, "exclude_singletons", project=project, prefix=("stairwayplot2",)))
    excl_txt = (
        " Singletons were excluded from the estimation."
        if sp_excl
        else ""
    )
    sections.append((
        "Demographic history (SFS)",
        f"Longer-term effective population size trajectories were inferred with "
        f"Stairway Plot 2 (Liu & Fu 2020) from the folded site frequency spectrum, "
        f"without specifying a parametric demographic model a priori. Analyses were "
        f"run separately for each population defined by "
        f"{'each of the ' + sp_pop + ' columns' if len(sp_pops) > 1 else 'the ' + sp_pop + ' column'} "
        f"of the individual metadata (populations with fewer than {sp_min_ind} individuals "
        f"excluded). Folded SFSs were constructed with easySFS (Overcast) from the "
        f"all-sites dataset, restricted per population to biallelic SNPs but "
        f"deliberately not subjected to the MAC or MAF filters used for the "
        f"biallelic SNP dataset, because discarding rare variants would truncate "
        f"the low-frequency bins that carry most of the demographic signal. Each "
        f"population was down-projected to account for missing data, and the "
        f"monomorphic bin was set from the number of callable sites (variant plus "
        f"invariant) counted in the same individuals. Stairway Plot 2 was run with "
        f"{sp_ninput} training subsamples, mutation rate μ = {sp_mu} per site per "
        f"generation, and generation time = {sp_gen} years.{excl_txt} Reported "
        f"trajectories are the median Ne with 75% and 95% pseudo-confidence "
        f"intervals across subsamples."
    ))


# 8. Spatial genetics ─────────────────────────────────────────────────────────

if analyses.get("mapi", False):
    mp        = _req_path(p, "mapi", project=project)
    n_perm    = _req(mp, "n_permutations", project=project, prefix=("mapi",))
    halfwidth = _req(mp, "grid_halfwidth", project=project, prefix=("mapi",))
    alpha     = _req(mp, "alpha", project=project, prefix=("mapi",))
    crs_proj  = _req(mp, "crs_projected", project=project, prefix=("mapi",))
    mapi_ver  = vn(versions, "r-mapi")
    if halfwidth is None:
        grid_desc = (
            "a hexagonal grid with cell half-width auto-estimated from sample "
            "coordinates (MAPI_GridAuto)"
        )
    else:
        grid_desc = f"a hexagonal grid of cell half-width {halfwidth:,} m"
    sections.append((
        "Spatial genetic structure",
        f"Geographic patterns in genetic differentiation were mapped with MAPI "
        f"(Mapping Averaged Pairwise Information; Piry et al. 2016) as implemented "
        f"in the R package mapi {mapi_ver}. MAPI overlays a hexagonal grid "
        f"on the study area and, for every pair of individuals, attributes their "
        f"pairwise genetic distance to all grid cells intersected by an ellipse "
        f"joining their locations; averaging these contributions per cell yields a "
        f"continuous surface highlighting areas of unusually high differentiation "
        f"(barriers to gene flow) or unusually low differentiation (corridors). "
        f"The Euclidean genetic distance matrix ({n_samples} individuals) was used "
        f"as input, with sample coordinates projected to {crs_proj} and {grid_desc}. "
        f"The significance of the upper and lower tails of the cell-value "
        f"distribution was assessed by {n_perm:,} permutations of the genetic "
        f"distances among samples (significance level alpha = {alpha})."
    ))


# ── references (only for used tools) ─────────────────────────────────────────

refs = {}

# Always present
refs["bcftools"] = (
    "Danecek, P. et al. (2021). Twelve years of SAMtools and BCFtools. "
    "*GigaScience*, 10, giab008. https://doi.org/10.1093/gigascience/giab008"
)
refs["plink"] = (
    "Chang, C.C. et al. (2015). Second-generation PLINK: rising to the challenge "
    "of larger and richer datasets. *GigaScience*, 4, 7. "
    "https://doi.org/10.1186/s13742-015-0047-8"
)
if analyses.get("relatedness", False):
    refs["vcftools"] = (
        "Danecek, P. et al. (2011). The variant call format and VCFtools. "
        "*Bioinformatics*, 27, 2156–2158. "
        "https://doi.org/10.1093/bioinformatics/btr330"
    )
if rel_on:
    refs["manichaikul"] = (
        "Manichaikul, A. et al. (2010). Robust relationship inference in genome-wide "
        "association studies. *Bioinformatics*, 26, 2867–2873. "
        "https://doi.org/10.1093/bioinformatics/btq559"
    )

if analyses.get("structure", False):
    refs["structure"] = (
        "Pritchard, J.K., Stephens, M. & Donnelly, P. (2000). Inference of "
        "population structure using multilocus genotype data. *Genetics*, 155, "
        "945–959. https://doi.org/10.1093/genetics/155.2.945"
    )
    refs["pophelper"] = (
        "Francis, R.M. (2017). pophelper: an R package and web app to analyse and "
        "visualise population structure. *Molecular Ecology Resources*, 17, 27–32. "
        "https://doi.org/10.1111/1755-0998.12509"
    )
    refs["evanno"] = (
        "Evanno, G., Regnaut, S. & Goudet, J. (2005). Detecting the number of "
        "clusters using STRUCTURE: a simulation study. *Molecular Ecology*, 14, "
        "2611–2620. https://doi.org/10.1111/j.1365-294x.2005.02553.x"
    )

if analyses.get("faststructure", False):
    refs["faststructure"] = (
        "Raj, A., Stephens, M. & Pritchard, J.K. (2014). fastSTRUCTURE: variational "
        "inference of population structure in large SNP datasets. *Genetics*, 197, "
        "573–589. https://doi.org/10.1534/genetics.114.164350"
    )

if analyses.get("admixture", False):
    refs["admixture"] = (
        "Alexander, D.H., Novembre, J. & Lange, K. (2009). Fast model-based "
        "estimation of ancestry in unrelated individuals. *Genome Research*, 19, "
        "1655–1664. https://doi.org/10.1101/gr.094052.109"
    )

if analyses.get("tess3", False):
    refs["tess3"] = (
        "Caye, K., Deist, T.M., Martins, H., Michel, O. & François, O. (2016). "
        "TESS3: fast inference of spatial population structure and genome scans "
        "for selection. *Molecular Ecology Resources*, 16, 540–548. "
        "https://doi.org/10.1111/1755-0998.12471"
    )

if analyses.get("snmf", False):
    refs["snmf"] = (
        "Frichot, E., Mathieu, F., Trouillon, T., Bouchard, G. & François, O. "
        "(2014). Fast and efficient estimation of individual ancestry "
        "coefficients. *Genetics*, 196, 973–983. "
        "https://doi.org/10.1534/genetics.113.160572"
    )
    refs["lea"] = (
        "Frichot, E. & François, O. (2015). LEA: an R package for landscape and "
        "ecological association studies. *Methods in Ecology and Evolution*, 6, "
        "925–929. https://doi.org/10.1111/2041-210x.12382"
    )
    refs["crossentropy"] = (
        "Alexander, D.H. & Lange, K. (2011). Enhancements to the ADMIXTURE "
        "algorithm for individual ancestry estimation. *BMC Bioinformatics*, "
        "12, 246. https://doi.org/10.1186/1471-2105-12-246"
    )

if analyses.get("alstructure", False):
    refs["alstructure"] = (
        "Cabreros, I. & Storey, J.D. (2019). A likelihood-free estimator of "
        "population structure bridging admixture models and principal components "
        "analysis. *Genetics*, 212, 1009–1029. "
        "https://doi.org/10.1534/genetics.119.302159"
    )
    refs["estimate_d"] = (
        "Leek, J.T. (2011). Asymptotic conditional singular value decomposition "
        "for high-dimensional genomic data. *Biometrics*, 67, 344–352. "
        "https://doi.org/10.1111/j.1541-0420.2010.01455.x"
    )

if analyses.get("evaladmix", False):
    refs["evaladmix"] = (
        "Garcia-Erill, G. & Albrechtsen, A. (2020). Evaluation of model fit of inferred "
        "admixture proportions. *Molecular Ecology Resources*, 20, 936–949. "
        "https://doi.org/10.1111/1755-0998.13171"
    )
    refs["evaladmix_corrected"] = (
        "van Waaij, J., Li, S., Garcia-Erill, G., Albrechtsen, A. & Wiuf, C. (2023). "
        "Evaluation of population structure inferred by principal component analysis or "
        "the admixture model. *Genetics*, 225, iyad157. "
        "https://doi.org/10.1093/genetics/iyad157"
    )

if analyses.get("dapc", False):
    refs["dapc"] = (
        "Jombart, T., Devillard, S. & Balloux, F. (2010). Discriminant analysis of "
        "principal components: a new method for the analysis of genetically structured "
        "populations. *BMC Genetics*, 11, 94. "
        "https://doi.org/10.1186/1471-2156-11-94"
    )

if analyses.get("spca", False):
    refs["spca"] = (
        "Jombart, T., Devillard, S., Dufour, A.B. & Pontier, D. (2008). Revealing "
        "cryptic spatial patterns in genetic variability by a new multivariate method. "
        "*Heredity*, 101, 92–103. https://doi.org/10.1038/hdy.2008.34"
    )

if analyses.get("construct", False):
    refs["construct"] = (
        "Bradburd, G.S., Coop, G.M. & Ralph, P.L. (2018). Inferring continuous and "
        "discrete population genetic structure across space. *Genetics*, 210, 33–52. "
        "https://doi.org/10.1534/genetics.118.301333"
    )

if uses_mapmixture_ancestry:
    refs["clue"] = (
        "Hornik, K. (2005). A CLUE for CLUster Ensembles. "
        "*Journal of Statistical Software*, 14(12), 1–25. "
        "https://doi.org/10.18637/jss.v014.i12"
    )
    refs["mapmixture"] = (
        "Jenkins, T.L. (2024). mapmixture: an R package and web app for spatial "
        "visualisation of admixture and population structure. "
        "*Molecular Ecology Resources*, 24, e13943. "
        "https://doi.org/10.1111/1755-0998.13943"
    )

if analyses.get("treemix", False):
    refs["orientagraph"] = (
        "Molloy, E.K., Durvasula, A. & Sankararaman, S. (2021). Advancing "
        "admixture graph estimation via maximum likelihood network orientation. "
        "*Bioinformatics*, 37(Supplement_1), i142–i150. "
        "https://doi.org/10.1093/bioinformatics/btab267"
    )
    refs["treemix"] = (
        "Pickrell, J.K. & Pritchard, J.K. (2012). Inference of population splits "
        "and mixtures from genome-wide allele frequency data. *PLOS Genetics*, "
        "8, e1002967. https://doi.org/10.1371/journal.pgen.1002967"
    )
    refs["optm"] = (
        "Fitak, R.R. (2021). OptM: estimating the optimal number of migration edges "
        "on population trees using Treemix. *Biology Methods and Protocols*, "
        "6(1), bpab017. https://doi.org/10.1093/biomethods/bpab017"
    )

if analyses.get("winpca", False):
    refs["winpca"] = (
        "WinPCA: windowed principal component analysis along chromosomes "
        "(bioconda package winpca 1.3; https://anaconda.org/bioconda/winpca)."
    )

if analyses.get("pcaone", False) or analyses.get("pcaone_emu", False):
    refs["pcaone"] = (
        "Li, Z., Meisner, J. & Albrechtsen, A. (2023). Fast and accurate out-of-core "
        "PCA framework for large biobank data. *Genome Research*, 33, 1599–1608. "
        "https://doi.org/10.1101/gr.277525.122"
    )

if analyses.get("pcaone_emu", False) or analyses.get("emupca", False):
    refs["emu"] = (
        "Meisner, J., Liu, S., Huang, M. & Albrechtsen, A. (2021). Large-scale "
        "inference of population structure in presence of missingness using PCA. "
        "*Bioinformatics*, 37, 1868–1875. "
        "https://doi.org/10.1093/bioinformatics/btab027"
    )

if analyses.get("pixy", False):
    refs["pixy"] = (
        "Korunes, K.L. & Samuk, K. (2021). pixy: Unbiased estimation of nucleotide "
        "diversity and divergence in the presence of missing data. "
        "*Molecular Ecology Resources*, 21, 1359–1368. "
        "https://doi.org/10.1111/1755-0998.13326"
    )
    raw_pixy_stats = _req_path(p, "pixy", "stats", project=project)
    if isinstance(raw_pixy_stats, str):
        pixy_stats = {
            t.lower() for t in raw_pixy_stats.replace(",", " ").split() if t.strip()
        }
    else:
        pixy_stats = {
            str(s).strip().lower() for s in (raw_pixy_stats or []) if str(s).strip()
        }
    if pixy_stats & {"watterson_theta", "tajima_d"}:
        refs["bailey_pixy"] = (
            "Bailey, N., Stevison, L. & Samuk, K. (2025). Correcting for bias in "
            "estimates of θw and Tajima's D from missing data in next-generation "
            "sequencing. *Molecular Ecology Resources*, e14104. "
            "https://doi.org/10.1111/1755-0998.14104"
        )

if analyses.get("popgenstats", False):
    refs["goudet_hierfstat"] = (
        "Goudet, J. (2005). hierfstat, a package for R to compute and test "
        "hierarchical F-statistics. *Molecular Ecology Notes*, 5, 184–186. "
        "https://doi.org/10.1111/j.1471-8286.2004.00828.x"
    )
    refs["weir_goudet"] = (
        "Weir, B.S. & Goudet, J. (2017). A unified characterization of "
        "population structure and relatedness. *Genetics*, 206, 2085–2103. "
        "https://doi.org/10.1534/genetics.116.198309"
    )
    refs["weir_cockerham"] = (
        "Weir, B.S. & Cockerham, C.C. (1984). Estimating F-statistics for the "
        "analysis of population structure. *Evolution*, 38, 1358–1370. "
        "https://doi.org/10.2307/2408641"
    )
    refs["nei_chesser"] = (
        "Nei, M. & Chesser, R.K. (1983). Estimation of fixation indices and "
        "gene diversities. *Annals of Human Genetics*, 47, 253–259. "
        "https://doi.org/10.1111/j.1469-1809.1983.tb00993.x"
    )
    refs["poppr"] = (
        "Kamvar, Z.N., Tabima, J.F. & Grünwald, N.J. (2014). Poppr: an R "
        "package for genetic analysis of populations with clonal, partially clonal, "
        "and/or sexual reproduction. *PeerJ*, 2, e281. "
        "https://doi.org/10.7717/peerj.281"
    )

if analyses.get("amova", False):
    refs["amova"] = (
        "Excoffier, L., Smouse, P.E. & Quattro, J.M. (1992). Analysis of molecular "
        "variance inferred from metric distances among DNA haplotypes. "
        "*Genetics*, 131, 479–491. https://doi.org/10.1093/genetics/131.2.479"
    )
    refs["poppr"] = (
        "Kamvar, Z.N., Tabima, J.F. & Grünwald, N.J. (2014). Poppr: an R "
        "package for genetic analysis of populations with clonal, partially clonal, "
        "and/or sexual reproduction. *PeerJ*, 2, e281. "
        "https://doi.org/10.7717/peerj.281"
    )

if analyses.get("gen_dist", False) or analyses.get("pcoa", False):
    refs["kosman"] = (
        "Kosman, E. & Leonard, K.J. (2005). Similarity coefficients for molecular "
        "markers in studies of genetic relationships between individuals. "
        "*Molecular Ecology*, 14, 415–424. "
        "https://doi.org/10.1111/j.1365-294x.2005.02416.x"
    )
    refs["eems"] = (
        "Petkova, D., Novembre, J. & Stephens, M. (2016). Visualizing spatial "
        "population structure with estimated effective migration surfaces. "
        "*Nature Genetics*, 48, 94–100. https://doi.org/10.1038/ng.3464"
    )

if analyses.get("neighbornet", False):
    refs["neighbornet"] = (
        "Bryant, D. & Moulton, V. (2004). Neighbor-net: An agglomerative method "
        "for the construction of phylogenetic networks. "
        "*Molecular Biology and Evolution*, 21(2), 255–265. "
        "https://doi.org/10.1093/molbev/msh018"
    )
    refs["fastnntr"] = (
        "Newell, R. J. P., & McMaster, E. S. (2025). Fast-NNT: Fast NeighbourNet "
        "Split Trees For Unrooted Phylogenetic Analysis (v0.2.5). Zenodo. "
        "https://doi.org/10.5281/zenodo.16907379"
    )
    refs["phangorn"] = (
        "Schliep, K.P. (2011). phangorn: phylogenetic analysis in R. "
        "*Bioinformatics*, 27, 592–593. https://doi.org/10.1093/bioinformatics/btq706"
    )

if any(analyses.get(k, False) for k in ("iqtree", "iqtree_trimal", "iqtree_robust")):
    refs["iqtree"] = (
        "Minh, B.Q. et al. (2020). IQ-TREE 2: new models and methods for "
        "phylogenetic inference. *Molecular Biology and Evolution*, 37, 1530–1534. "
        "https://doi.org/10.1093/molbev/msaa015"
    )
    refs["modelfinder"] = (
        "Kalyaanamoorthy, S. et al. (2017). ModelFinder: fast model selection for "
        "accurate phylogenetic estimates. *Nature Methods*, 14, 587–589. "
        "https://doi.org/10.1038/nmeth.4285"
    )
    refs["ufboot"] = (
        "Hoang, D.T. et al. (2018). UFBoot2: improving the ultrafast bootstrap "
        "approximation. *Molecular Biology and Evolution*, 35, 518–522. "
        "https://doi.org/10.1093/molbev/msx281"
    )

if analyses.get("iqtree_trimal", False):
    refs["trimal"] = (
        "Capella-Gutiérrez, S., Silla-Martínez, J.M. & Gabaldón, T. (2009). "
        "trimAl: a tool for automated alignment trimming in large-scale phylogenetic "
        "studies. *Bioinformatics*, 25, 1972–1973. "
        "https://doi.org/10.1093/bioinformatics/btp348"
    )

if analyses.get("njtree", False) or analyses.get("rapidnj_snp", False):
    refs["rapidnj"] = (
        "Simonsen, M., Mailund, T. & Pedersen, C.N.S. (2008). Rapid neighbour "
        "joining. In *Algorithms in Bioinformatics* (WABI 2008), LNBI 5251, "
        "113–122. Springer."
    )

if analyses.get("fineradstructure", False):
    refs["fineradstructure"] = (
        "Malinsky, M. et al. (2018). RADpainter and fineRADstructure: population "
        "inference from RADseq data. *Molecular Biology and Evolution*, 35, "
        "1284–1290. https://doi.org/10.1093/molbev/msy023"
    )
    refs["finestructure"] = (
        "Lawson, D.J. et al. (2012). Inference of population structure using dense "
        "haplotype data. *PLOS Genetics*, 8, e1002453. "
        "https://doi.org/10.1371/journal.pgen.1002453"
    )

if analyses.get("gone2", False):
    refs["gone2"] = (
        "Santiago, E., Köpke, C. & Caballero, A. (2025). Accounting for population "
        "structure and data quality in demographic inference with linkage "
        "disequilibrium methods. *Nature Communications*, 16, 6054. "
        "https://doi.org/10.1038/s41467-025-61378-w"
    )

if analyses.get("currentne2", False):
    refs["currentne2"] = (
        "Santiago, E., Köpke, C. & Caballero, A. (2025). Accounting for population "
        "structure and data quality in demographic inference with linkage "
        "disequilibrium methods. *Nature Communications*, 16, 6054. "
        "https://doi.org/10.1038/s41467-025-61378-w"
    )

if analyses.get("stairwayplot2", False):
    refs["stairwayplot2"] = (
        "Liu, X. & Fu, Y.-X. (2020). Stairway Plot 2: demographic history inference "
        "with folded SNP frequency spectra. *Genome Biology*, 21, 280. "
        "https://doi.org/10.1186/s13059-020-02196-9"
    )
    refs["easysfs"] = (
        "Overcast, I. easySFS: a tool for the effective selection of population size "
        "projection for construction of the site frequency spectrum. "
        "https://github.com/isaacovercast/easySFS"
    )
    refs["gutenkunst2009"] = (
        "Gutenkunst, R.N. et al. (2009). Inferring the joint demographic history of "
        "multiple populations from multidimensional SNP data. *PLOS Genetics*, 5, "
        "e1000695. https://doi.org/10.1371/journal.pgen.1000695"
    )

if analyses.get("relatedness", False):
    refs["yang2010"] = (
        "Yang, J. et al. (2010). Common SNPs explain a large proportion of the "
        "heritability for human height. *Nature Genetics*, 42, 565–569. "
        "https://doi.org/10.1038/ng.608"
    )
    refs["queller1989"] = (
        "Queller, D.C. & Goodnight, K.F. (1989). Estimating relatedness using "
        "genetic markers. *Evolution*, 43, 258–275. "
        "https://doi.org/10.2307/2409206"
    )
    refs["wang2011related"] = (
        "Wang, J. (2011). COANCESTRY: a program for simulating, estimating and "
        "analysing relatedness and inbreeding coefficients. *Molecular Ecology "
        "Resources*, 11, 141–145. https://doi.org/10.1111/j.1755-0998.2010.02885.x"
    )
    refs["genesis2015"] = (
        "Conomos, M.P. et al. (2015). Model-free estimation of recent genetic "
        "relatedness. *American Journal of Human Genetics*, 98, 127–148. "
        "https://doi.org/10.1016/j.ajhg.2015.11.022"
    )

if analyses.get("mapi", False):
    refs["mapi"] = (
        "Piry, S. et al. (2016). Mapping Averaged Pairwise Information (MAPI): a new "
        "exploratory tool to uncover spatial structure. *Methods in Ecology and "
        "Evolution*, 7, 1463–1475. https://doi.org/10.1111/2041-210x.12616"
    )


# ── assemble document ─────────────────────────────────────────────────────────

lines = [f"# Methods — {project}", ""]

for title, body in sections:
    lines.append(f"## {title}")
    lines.append("")
    for para in body.split("\n\n"):
        lines.append(textwrap.fill(para, width=92,
                                   break_long_words=False,
                                   break_on_hyphens=False))
        lines.append("")

lines.append("## References")
lines.append("")
for ref in refs.values():
    lines.append(f"- {ref}")
lines.append("")

with open(snakemake.output.methods, "w") as fh:
    fh.write("\n".join(lines))
