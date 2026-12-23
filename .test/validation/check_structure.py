#!/usr/bin/env python3
"""Compare the results of one simulated dataset with what was simulated.

    python check_structure.py results/diploid [more result folders]

The truth, from ../simulate_rad.py: six sites of eight individuals, Ne = 5000 everywhere. Three sites
form the western and three the eastern region. Sites separated 600 generations ago, regions 2500
generations ago, and there was no migration. The mutation rate is 2.5e-7 per site and generation.

Each function below checks one analysis and prints one or two lines. An analysis that was not run is
skipped. Needs numpy and pandas.
"""
import gzip
import re
import sqlite3
import struct
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

NE, MU, T_SITE, T_REGION = 5000, 2.5e-7, 600, 2500

# Expected values from coalescent theory. Two copies from the same population have their common
# ancestor on average 2 Ne generations ago; copies from populations that split T generations ago
# have it T + 2 Ne generations ago. Diversity is twice this time multiplied by the mutation rate.
PI = 4 * NE * MU                                             # 0.0050, also Watterson's theta
DXY_SITES = 2 * MU * (T_SITE + 2 * NE)                       # 0.0053, sites of one region
DXY_REGIONS = 2 * MU * (T_REGION + 2 * NE)                   # 0.00625, sites of different regions
FST_SITES = 1 - PI / DXY_SITES                               # 0.057
FST_REGIONS = 1 - PI / DXY_REGIONS                           # 0.20


def show(analysis, text):
    print(f"  {analysis:<28}{text}")


class Dataset:
    """Sample table and file names of one result folder."""

    def __init__(self, folder):
        self.folder, self.name = Path(folder), Path(folder).name
        table = pd.read_csv(self.folder / "indpopdata.txt", sep="\t")
        self.individuals = list(table.Ind)
        self.site = table.Site.to_numpy()
        self.east = (table.Region == "East").to_numpy()
        self.site_is_east = dict(zip(self.site, self.east))
        self.pairs = np.triu_indices(len(table), 1)

    def files(self, pattern):
        return sorted(self.folder.glob(pattern.replace("NAME", self.name)))

    def matrix(self, path, **options):
        """Square table of individuals in the order of the sample table."""
        table = pd.read_csv(path, index_col=0, **options)
        table.index = table.index.astype(str)
        return table.loc[self.individuals, self.individuals].to_numpy(float).copy()

    def pair_groups(self):
        """For every pair of individuals: same site, same region only, or different regions."""
        i, j = self.pairs
        same_site = self.site[i] == self.site[j]
        same_region = self.east[i] == self.east[j]
        return same_site, same_region & ~same_site, ~same_region


def explained(values, groups):
    """Share of the variance of one axis that lies between groups (1 = perfect separation)."""
    groups, mean = np.asarray(groups), values.mean()
    between = sum((groups == g).sum() * (values[groups == g].mean() - mean) ** 2 for g in set(groups))
    return between / ((values - mean) ** 2).sum()


# ── ancestry: does every individual belong to the cluster of its region? ─────────────────────────

def check_ancestry(d):
    for method in ("structure", "faststructure", "admixture", "snmf", "alstructure", "tess3", "construct", "dapc"):
        results = []
        for k in (2, 3):
            files = d.files(f"{method}/aligned/NAME.{method}.K{k}*.aligned.txt")
            if not files:
                continue
            q = np.loadtxt(files[0])
            # At K = 3 one region is split in two, so use the cluster that differs most between regions
            cluster = q[:, np.argmax(np.abs(q[d.east].mean(0) - q[~d.east].mean(0)))]
            assigned = cluster > 0.5
            correct = max((assigned == d.east).sum(), (assigned != d.east).sum())
            results.append(f"K = {k}: {correct}/{len(q)} individuals in the right region")
        if results:
            show(method, "; ".join(results))


def check_evaladmix(d):
    """Residual correlation within sites: high when K is too low, zero when the model fits."""
    for method in ("structure", "faststructure", "admixture", "pcaone"):
        values = []
        for k in range(1, 10):
            for path in d.files(f"{method}/evaladmix/NAME.{method}.K{k}.corres"):
                table = np.genfromtxt(path, missing_values="NA")
                same_site, same_region, other = d.pair_groups()
                r = table[d.pairs]
                values.append(f"K = {k}: {np.nanmean(r[same_site]):.3f} / {np.nanmean(r[same_region]):.3f} / {np.nanmean(r[other]):.3f}")
        if values:
            show(f"evalAdmix, {method}", "residual correlation within site / region / between regions, " + "; ".join(values))


# ── ordination: which share of the variance of the first axes lies between regions and sites? ─────

def check_ordination(d):
    tables = {}
    for label, pattern in (("PCAone", "pcaone/NAME.PCA.eigvecs"), ("PCAone, EMU mode", "pcaone_EMU/NAME.PCA_EMU.eigvecs")):
        for path in d.files(pattern):                        # no header, order of the VCF
            tables[label] = np.loadtxt(path)
    for path in d.files("emupca/NAME.emupca.eigvecs"):
        tables["EMU"] = pd.read_csv(path, sep=r"\s+").set_index("IID").loc[d.individuals].iloc[:, 1:].to_numpy(float)
    for path in d.files("PCoA/NAME.PCoA_euclidean.eigvecs"):
        tables["PCoA"] = pd.read_csv(path, sep="\t").set_index("IID").loc[d.individuals].filter(like="PC").to_numpy(float)
    for path in d.files("spca/NAME.spca.scores.global.txt"):
        tables["sPCA"] = pd.read_csv(path, sep="\t").set_index("Ind").loc[d.individuals].select_dtypes("number").to_numpy(float)
    for label, axes in tables.items():
        sites = ", ".join(f"{explained(axes[:, i], d.site):.2f}" for i in range(1, min(5, axes.shape[1])))
        show(label, f"variance of axis 1 between regions: {explained(axes[:, 0], d.east):.2f}; of axes 2-5 between sites: {sites}")


def check_winpca(d):
    correct = windows = 0
    for path in d.files("winpca/NAME.chr*.pc_1.tsv.gz"):
        table = pd.read_csv(path, sep="\t")[d.individuals].dropna()
        for _, window in table.iterrows():
            windows += 1
            correct += explained(window.to_numpy(float), d.east) > 0.5
    if windows:
        show("WinPCA", f"regions separated on PC1 in {correct} of {windows} windows")


# ── distances ────────────────────────────────────────────────────────────────────────────────────

def check_distances(d):
    for path in d.files("gen_dist/NAME.kosman_distance.tsv"):
        distance = d.matrix(path, sep="\t")
        means = [distance[d.pairs][group].mean() for group in d.pair_groups()]
        np.fill_diagonal(distance, np.inf)
        nearest = d.site[distance.argmin(1)]
        show("Kosman distance", f"nearest neighbour from the same site: {(nearest == d.site).sum()}/{len(d.site)}; mean within "
             f"site / region / between regions: {means[0]:.3f} / {means[1]:.3f} / {means[2]:.3f}")


def check_mapi(d):
    """Cells between the regions should have the highest values."""
    for path in d.files("mapi/NAME.mapi_results.gpkg"):
        table = pd.read_sql("SELECT * FROM euclidean_results", sqlite3.connect(path))
        x = np.array([first_x(blob) for blob in table.iloc[:, 1]])
        west_edge, east_edge = np.quantile(x, [1 / 3, 2 / 3])
        middle = (x > west_edge) & (x < east_edge)
        value = table.avg_value
        show("MAPI", f"mean cell value between the regions {value[middle].mean():.1f}, elsewhere {value[~middle].mean():.1f}")


def first_x(blob):
    """x of the first corner of a polygon in a GeoPackage (header, envelope, then WKB)."""
    envelope = {0: 0, 1: 32, 2: 48, 3: 48, 4: 64}[(blob[3] >> 1) & 7]
    return struct.unpack_from("<d", blob, 8 + envelope + 1 + 4 + 4 + 4)[0]


# ── trees and coancestry ─────────────────────────────────────────────────────────────────────────

def splits(newick):
    """{tips below a branch: support} for every internal branch of a Newick tree."""
    stack, found = [set()], {}
    for token in re.findall(r"\(|\)[^,();]*|[^,();]+", newick):
        if token == "(":
            stack.append(set())
        elif token[0] == ")":
            tips = stack.pop()
            found[frozenset(tips)] = token[1:].split(":")[0]
            stack[-1] |= tips
        else:
            stack[-1].add(token.split(":")[0].strip("'\" "))
    return found


def check_trees(d):
    everyone = frozenset(d.individuals)
    groups = {site: frozenset(np.array(d.individuals)[d.site == site]) for site in sorted(set(d.site))}
    region = frozenset(np.array(d.individuals)[d.east])
    for label, pattern in (("IQ-TREE", "iqtree/NAME.iqtree.treefile"), ("NJ tree, sequences", "njtree/NAME.njtree.treefile"),
                           ("NJ tree, SNPs", "rapidnj-snp/NAME.rapidnj-snp.treefile")):
        for path in d.files(pattern):
            tree = splits(path.read_text())
            support = lambda group: tree.get(group) or tree.get(everyone - group)
            together = [site for site, group in groups.items() if support(group) is not None]
            show(label, f"sites forming one branch: {len(together)}/{len(groups)} (support "
                 f"{', '.join(support(groups[s]) or '-' for s in together)}); split between the regions: "
                 f"{'yes, support ' + (support(region) or '-') if support(region) is not None else 'no'}")


def check_treemix(d):
    likelihood = {}
    for path in d.files("treemix/NAME.treemix.m*.llik"):
        likelihood[int(re.search(r"m(\d+)\.llik", path.name)[1])] = float(re.findall(r"Exiting ln\(likelihood\) (\S+)", path.read_text())[-1])
    for path in d.files("treemix/NAME.treemix.m0.treeout.gz"):
        tree = splits(gzip.open(path, "rt").readline())
        region = frozenset(site for site, east in d.site_is_east.items() if east)
        found = region in tree or frozenset(d.site_is_east) - region in tree
        gain = "; ".join(f"m = {m} improves ln L by {likelihood[m] - likelihood[0]:.2f}" for m in sorted(likelihood) if m)
        show("OrientAGraph/TreeMix", f"split between the regions: {'yes' if found else 'no'}; no migration was simulated: {gain}")


def check_fineradstructure(d):
    for path in d.files("fineradstructure/NAME_chunks.out"):
        shared = d.matrix(path, sep="\t", skiprows=1)
        means = [((shared + shared.T) / 2)[d.pairs][group].mean() for group in d.pair_groups()]
        inferred = re.findall(r"\(([^()]*)\)", re.findall(r"<Pop>(.*?)</Pop>", Path(str(path).replace("_chunks.out", "_chunks.mcmcTree.xml")).read_text())[0])
        inferred = {frozenset(group.split(",")) for group in inferred}
        truth = {frozenset(np.array(d.individuals)[d.site == site]) for site in set(d.site)}
        show("fineRADstructure", f"groups found: {len(inferred)}, identical to a site: {len(inferred & truth)}/{len(truth)}; coancestry "
             f"within site / region / between regions: {means[0]:.0f} / {means[1]:.0f} / {means[2]:.0f}")


# ── diversity and differentiation ────────────────────────────────────────────────────────────────

def by_region(d, table, column):
    """Mean of a pairwise statistic for sites of the same and of different regions."""
    same = np.array([d.site_is_east[a] == d.site_is_east[b] for a, b in zip(table.pop1, table.pop2)])
    return table[column][same].mean(), table[column][~same].mean()


def check_diversity(d):
    for statistic, expected in (("pi", PI), ("watterson_theta", PI), ("tajima_d", 0)):
        for path in d.files(f"pixy/NAME.Site.pixy_{statistic}-summary.txt"):
            table = pd.read_csv(path, sep="\t")
            values = table.filter(regex="^mean").iloc[:, 0]
            show(f"pixy, {statistic}", f"expected {expected:.4f}; sites {values.min():.4f} to {values.max():.4f}, mean {values.mean():.4f}")
    for statistic, expected in (("dxy", (DXY_SITES, DXY_REGIONS)), ("wc_fst", (FST_SITES, FST_REGIONS))):
        for path in d.files(f"pixy/NAME.Site.pixy_{statistic}-summary.txt"):
            table = pd.read_csv(path, sep="\t")
            within, between = by_region(d, table, table.filter(regex="^mean").columns[0])
            show(f"pixy, {statistic}", f"within regions expected {expected[0]:.4f}, found {within:.4f}; between regions expected {expected[1]:.4f}, found {between:.4f}")
    for path in d.files("popgenstats/NAME.Site.popgenstats_wc_pairwise_fst.tsv"):
        within, between = by_region(d, pd.read_csv(path, sep="\t"), "fst")
        show("hierfstat, pairwise FST", f"within regions expected {FST_SITES:.3f}, found {within:.3f}; between regions expected {FST_REGIONS:.3f}, found {between:.3f}")
    for path in d.files("popgenstats/NAME.Site.popgenstats_stats.tsv"):
        fis = pd.read_csv(path, sep="\t").Fis
        show("hierfstat, FIS", f"expected 0 (random mating); sites {fis.min():.3f} to {fis.max():.3f}")
    for path in d.files("genome_scan/NAME.genome_scan_dxy.txt"):
        dxy = pd.read_csv(path, sep="\t")
        fst = pd.read_csv(str(path).replace("_dxy", "_fst"), sep="\t").dropna()
        show("genome scan", f"dXY expected {DXY_REGIONS:.4f}, found {dxy.count_diffs.sum() / dxy.count_comparisons.sum():.4f}; FST weighted by "
             f"SNPs {np.average(fst.avg_wc_fst, weights=fst.no_snps):.3f}")
    for path in d.files("amova/NAME.amova_results.txt"):
        text = path.read_text()
        block = text[text.index("$componentsofcovariance"):text.index("$statphi")]
        percent = [float(line.split()[-1]) for line in block.splitlines()[2:5]]
        ploidy = {"diploid": 2, "tetraploid": 4}.get(d.name)
        expected = f"expected {' / '.join(f'{p:.1f}' for p in amova_expected(ploidy))}, found " if ploidy else ""
        show("AMOVA", f"% of variance between regions / between sites / within sites: {expected}{' / '.join(f'{p:.1f}' for p in percent)}")


def amova_expected(ploidy):
    """Percentages for distances between the allele frequencies of individuals.

    An individual is a sample of `ploidy` copies. The expected squared distance between two individuals
    is the divergence of their populations minus the diversity inside an individual.
    """
    inside = (1 - 1 / ploidy) * PI
    same_site, same_region, other = PI - inside, DXY_SITES - inside, DXY_REGIONS - inside
    return [100 * (other - same_region) / other, 100 * (same_region - same_site) / other, 100 * same_site / other]


# ── relatedness and inbreeding ───────────────────────────────────────────────────────────────────

def check_filters(folder):
    """Expected: one of the two clones and the two siblings, or their parents."""
    for path in Path(folder).glob("stats_samples/*.samples_removed.txt"):
        removed = pd.read_csv(path, sep="\t")
        related = ~removed.reason.astype(str).str.contains("missingness")
        names = ", ".join(removed["sample"].astype(str)) if len(removed) < 10 else f"{len(removed)} individuals"
        show("filters", f"removed as relatives: {related.sum()} of 48; all removed: {names or 'nobody'}")


def check_relatedness(d):
    """Dolina-B-05 and -06 are clones; Hora_D-02 and -04 are full siblings and children of -01 and -03."""
    known = {"clones": [("Dolina-B-05", "Dolina-B-06")],
             "parents and offspring": [(p, c) for p in ("Hora_D-01", "Hora_D-03") for c in ("Hora_D-02", "Hora_D-04")],
             "siblings": [("Hora_D-02", "Hora_D-04")]}
    known = {label: [frozenset(pair) for pair in pairs] for label, pairs in known.items()}
    if not set.union(*map(set, known["clones"])) <= set(d.individuals):
        return
    tables = (("KING", "relatedness/NAME.king", r"\s+", "IID1", "IID2", "KINSHIP", "0.5, 0.25, 0.25, 0"),
              ("PC-Relate", "relatedness/NAME.pcrelate_kinship.tsv", "\t", "ID1", "ID2", "kin", "0.5, 0.25, 0.25, 0"),
              ("vcftools, KING kinship", "relatedness_by_pop/NAME.relatedness2_summary.tsv", "\t", "INDV1", "INDV2", "RELATEDNESS_PHI", "0.5, 0.25, 0.25, 0"),
              ("vcftools, Ajk", "relatedness_by_pop/NAME.relatedness_summary.tsv", "\t", "INDV1", "INDV2", "RELATEDNESS_AJK", "1, 0.5, 0.5, 0"),
              ("PLINK, PI_HAT", "relatedness_by_pop/NAME.genome_summary.tsv", "\t", "IID1", "IID2", "PI_HAT", "1, 0.5, 0.5, 0"),
              ("related, Queller-Goodnight", "relatedness_by_pop/NAME.related_coancestry_summary.tsv", "\t", "ind1.id", "ind2.id", "quellergt", "1, 0.5, 0.5, 0"))
    for label, pattern, separator, first, second, column, expected in tables:
        for path in d.files(pattern):
            table = pd.read_csv(path, sep=separator)
            pair = [frozenset(p) for p in zip(table[first], table[second])]
            means = [np.mean([v for p, v in zip(pair, table[column]) if p in group]) for group in known.values()]
            related = set.union(*map(set, known.values()))
            site = dict(zip(d.individuals, d.site))
            rest = [v for p, v in zip(pair, table[column]) if len(p) == 2 and p not in related and len({site[i] for i in p}) == 1]
            means.append(np.mean(rest))
            show(label, f"clones, parent-offspring, siblings, other pairs of a site: expected {expected}; found {', '.join(f'{m:.2f}' for m in means)}")


def check_inbreeding(d):
    for path in d.files("roh/NAME.roh_per_ind.txt"):
        f = pd.read_csv(path, sep="\t").F_ROH
        show("ROH", f"nobody is inbred; F_ROH mean {f.mean():.3f}, highest {f.max():.3f}")


# ── demographic history ──────────────────────────────────────────────────────────────────────────

def check_demography(d):
    """Ne was 5000 at all times. Medians over the sites; the times are in generations."""
    results = {}
    for path in d.files("stairwayplot2/Site/NAME.*.ne.tsv"):
        table = pd.read_csv(path, sep="\t")
        for start, end in ((100, 1000), (1000, 10000)):
            values = table.ne_median[table.generation.between(start, end)]
            results.setdefault((start, end), []).append(values.median())
    if results:
        show("Stairway Plot 2", "Ne expected 5000; found " + ", ".join(
            f"{np.nanmin(v):.0f} to {np.nanmax(v):.0f} for generations {a}-{b}" for (a, b), v in results.items()))
    gone = [pd.read_csv(path, sep="\t") for path in d.files("gone2/Site/NAME.*_GONE2_Ne_summary.tsv")]
    if gone:
        values = [table.ne_mean[table.generation.between(1, 50)].mean() for table in gone]
        show("GONE2", f"Ne expected 5000; found {min(values):.0f} to {max(values):.0f} with only 6-8 individuals per site")
    for path in d.files("currentne2/Site/NAME*summary.tsv"):
        ne = pd.read_csv(path, sep="\t")["ne"]
        show("currentNe2", f"Ne expected 5000; found {ne.min():.0f} to {ne.max():.0f} with only 6-8 individuals per site")


# ── effect of ploidy (dataset "mixed" and its ipyrad version) ────────────────────────────────────

def check_ploidy(d):
    """Diploids (odd numbers) and tetraploids (even numbers) grow together in every site."""
    if not d.name.startswith("mixed"):
        return
    tetraploid = np.array([int(name[-2:]) % 2 == 0 for name in d.individuals])
    for method in ("structure", "snmf", "admixture", "faststructure", "alstructure", "tess3", "construct", "dapc"):
        for path in d.files(f"{method}/aligned/NAME.{method}.K3*.aligned.txt"):
            q = np.loadtxt(path)
            r = max(abs(np.corrcoef(q[:, i], tetraploid)[0, 1]) for i in range(q.shape[1]) if q[:, i].std() > 1e-6)
            show(f"{method}, K = 3", f"highest correlation of a cluster with ploidy: {r:.2f}")
    for path in d.files("gen_dist/NAME.kosman_distance.tsv"):
        distance, (i, j) = d.matrix(path, sep="\t")[d.pairs], d.pairs
        same_site = d.site[i] == d.site[j]
        number = tetraploid[i].astype(int) + tetraploid[j]
        show("Kosman distance", "within sites 2x-2x / 2x-4x / 4x-4x: "
             + " / ".join(f"{distance[same_site & (number == n)].mean():.3f}" for n in (0, 1, 2)))
    for path in d.files("PCoA/NAME.PCoA_euclidean.eigvecs"):
        axes = pd.read_csv(path, sep="\t").set_index("IID").loc[d.individuals].filter(like="PC").to_numpy(float)
        show("PCoA", "variance between ploidies on axes 1-4: " + ", ".join(f"{explained(axes[:, i], tetraploid):.2f}" for i in range(4)))


if __name__ == "__main__":
    for folder in sys.argv[1:]:
        print(Path(folder).name)
        check_filters(folder)
        if not Path(folder, "indpopdata.txt").exists():      # the KING projects run only the filters
            continue
        dataset = Dataset(folder)
        for check in (check_relatedness, check_ancestry, check_evaladmix, check_ordination, check_winpca, check_distances,
                      check_mapi, check_trees, check_treemix, check_fineradstructure, check_diversity, check_inbreeding,
                      check_demography, check_ploidy):
            check(dataset)
