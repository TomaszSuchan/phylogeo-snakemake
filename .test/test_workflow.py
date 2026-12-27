"""Tests that need only snakemake, bcftools, vcfpy, pandas and numpy. Run: pytest .test -q"""
import os
import re
import runpy
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

REPO = Path(__file__).resolve().parent.parent
RULES = [REPO / "workflow/Snakefile", *sorted((REPO / "workflow/rules").glob("*.smk"))]


def sh(cmd, cwd=REPO):
    return subprocess.run(cmd, shell=True, cwd=cwd, capture_output=True, text=True)


def config_file(tmp_path, changes=None, analyses=None, base="config_all.yaml"):
    """Copy of a test config with changed parameters and analyses."""
    cfg = yaml.safe_load((REPO / ".test" / base).read_text())
    project = cfg["projects"]["test"]
    if analyses is not None:
        project["analyses"] = {a: True for a in analyses}
    for key, value in (changes or {}).items():
        project["parameters"][key] = value
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return path


@pytest.fixture
def workdir(tmp_path):
    """A copy of the workflow, so tests never write into the repository."""
    for folder in ("workflow", "config", "data", ".test"):
        shutil.copytree(REPO / folder, tmp_path / "run" / folder, ignore=shutil.ignore_patterns("__pycache__"))
    return tmp_path / "run"


# --- Code patterns that a dry-run cannot check -------------------------------------------------


def rule_blocks():
    for path in RULES:
        for block in re.split(r"(?m)^(?=(?:rule|checkpoint) )", path.read_text()):
            name = re.match(r"(?:rule|checkpoint) (\w+)", block)
            if name:
                yield f"{path.name}:{name[1]}", block


def test_checkpoint_results_are_read_once():
    """checkpoints.X.get() returns the job; a second .get() fails once the checkpoint has run."""
    bad = [p.name for p in RULES if re.search(r"checkpoints\.\w+\.get\([^()]*\)\.get\(", p.read_text())]
    assert not bad


def test_raw_shell_commands_do_not_end_in_an_optional_argument():
    """An empty last argument would leave a bare backslash, which is passed to the program."""
    bad = []
    for name, block in rule_blocks():
        shell = re.search(r'shell:\s*r"""(.*?)"""', block, re.S)
        lines = shell[1].rstrip().split("\n") if shell else []
        if len(lines) > 1 and lines[-2].rstrip().endswith("\\"):
            if re.fullmatch(r"\s*(\{params\.\w+\}\s*)+", lines[-1]):
                bad.append(name)
    assert not bad


def test_awk_code_is_portable():
    """asort() and friends exist only in GNU awk."""
    text = "\n".join(p.read_text() for p in [*RULES, *(REPO / "workflow/scripts").glob("*.sh")])
    code = re.sub(r"(?m)^\s*#.*", "", text)
    assert not re.search(r"\b(asorti?|gensub|strftime|PROCINFO|BEGINFILE)\b", code)


def test_unnamed_params_are_unwrapped():
    """params: with one unnamed function gives a script a nested list, not named values."""
    bad = []
    for name, block in rule_blocks():
        script = re.search(r'script:\s*"\.\./(scripts/[^"]+)"', block)
        if script and re.search(r"params:\s*lambda", block):
            code = (REPO / "workflow" / script[1]).read_text()
            if re.search(r"snakemake@params\[\[\"", code):
                bad.append(name)
    assert not bad


def shipped_parameters():
    return yaml.safe_load((REPO / "config/config.yaml").read_text())["parameters"]


def write_methods(folder, analyses, **changes):
    """Run generate_methods.py with small made-up statistics; returns the text."""
    stats = "Number of RAD fragments: 1500\nNumber of variants: 12345\nNumber of samples: 40\n"
    files = {
        "vcf_stats": stats, "vcf_stats_filtered": stats, "vcf_stats_biallelic": stats,
        "imiss_thinned": "INDV\tF_MISS\na\t0.1\nb\t0.2\n",
        "samples_removed": "sample\treason\nx\tduplicate of y (KING kinship 0.5)\nz\tindividual missingness 0.61 > 0.5\n",
        "depth_summary_filtered": "Per-individual mean depth\nMean: 24.3\nMedian: NA\nSD: 1\nMinimum: 23\nMaximum: 25\n",
        "snp_density": "scope\tmean_snps_per_window\twindows_comparable\ngenome\t139.8\tyes\n",
        "mainparams": (REPO / "data/mainparams").read_text(), "extraparams": (REPO / "data/extraparams").read_text(),
    }
    files["imiss_filtered"] = files["imiss_biallelic"] = files["imiss_thinned"]
    for name, text in files.items():
        (folder / name).write_text(text)
    parameters = shipped_parameters() | changes
    snakemake = SimpleNamespace(
        input=SimpleNamespace(**{name: str(folder / name) for name in files}),
        output=SimpleNamespace(methods=str(folder / "methods.md")),
        params=SimpleNamespace(analyses={name: True for name in analyses}, parameters=parameters, project="test",
                               envs_dir=str(REPO / "workflow/envs")),
    )
    runpy.run_path(str(REPO / "workflow/scripts/generate_methods.py"), {"snakemake": snakemake})
    return (folder / "methods.md").read_text()


ALL_ANALYSES = list(yaml.safe_load((REPO / ".test/config_all.yaml").read_text())["projects"]["test"]["analyses"])


def test_methods_text_is_complete(tmp_path):
    """No placeholders, and the reference list has exactly the papers cited in the text."""
    pixy = shipped_parameters()["pixy"] | {"stats": ["pi", "fst", "dxy", "watterson_theta", "tajima_d"],
                                           "include_multiallelic_snps": True}
    filters = shipped_parameters()["vcf_filtering"] | {"f_missing": 0.3, "maf": 0.05, "max_ind_missing": 0.5}
    versions = [
        (ALL_ANALYSES, {}), (ALL_ANALYSES, {"thinning_strategy": "none", "ploidy": 4}), ([], {}),
        (["fstats"], {"fstats": shipped_parameters()["fstats"] | {"outgroup": "Doc_BAR", "tree": "tree.nwk"}}),
        (ALL_ANALYSES, {"thinning_strategy": "ld_pruning", "pixy": pixy, "vcf_filtering": filters, "k_values": [2]}),
        *[([name, "admixture"] if name == "evaladmix" else [name], {}) for name in ALL_ANALYSES],
    ]
    for analyses, changes in versions:
        text = write_methods(tmp_path, analyses, **changes)
        body, references = text.split("## References")
        body = " ".join(body.split())
        assert not re.search(r"\bNA\b|None|True|False|VERSION|\{|\}|\(s\)|~|\.\.|,,| ,|\d+e-\d", body), body
        for line in references.strip().splitlines():
            author, year = re.match(r"- ([^,(]+).*?(?:\((\d{4})\)|$)", line).groups()
            cited = [m for m in re.findall(re.escape(author.split(" ")[0]) + r"[^();]*", body)]
            assert any((year or "") in m for m in cited), line
        for author, year in re.findall(r"([A-Z][\w-]+)(?: et al\.| & [\w-]+)? ((?:19|20)\d\d)\b", body):
            assert re.search(rf"{author}.*\({year}\)", references), (author, year)


def test_methods_settings_are_in_the_shipped_config():
    code = (REPO / "workflow/scripts/generate_methods.py").read_text()
    paths = set(re.findall(r"""setting\(["']([\w.-]+)["']\)""", code))
    bad = []
    for path in paths:
        value = shipped_parameters()
        for key in path.split("."):
            if not isinstance(value, dict) or key not in value:
                bad.append(path)
                break
            value = value[key]
    assert len(paths) > 100 and not bad


def test_scripts_and_environments_exist():
    for name, block in rule_blocks():
        for ref in re.findall(r'"\.\./((?:scripts|envs)/[\w./-]+)"', block):
            assert (REPO / "workflow" / ref).exists(), f"{name}: {ref}"


# --- Configuration -----------------------------------------------------------------------------


@pytest.mark.parametrize("strategy", ["thinning", "ld_pruning", "none"])
def test_dry_run_with_all_analyses(tmp_path, workdir, strategy):
    cfg = config_file(tmp_path, {"thinning_strategy": strategy})
    run = sh(f"snakemake -n -q --configfile {cfg}", workdir)
    assert run.returncode == 0, run.stdout + run.stderr


def test_old_setting_names_stop_the_workflow(tmp_path, workdir):
    cfg = config_file(tmp_path, {"relatedness_filtering": {"mac_threshold": 2}, "snmf": {"ploidy": 4}})
    run = sh(f"snakemake -n -q --configfile {cfg}", workdir)
    message = run.stdout + run.stderr
    assert run.returncode != 0
    assert "relatedness_filtering.mac_threshold -> relatedness_filtering.mac" in message
    assert "snmf.ploidy -> ploidy" in message


def test_polyploids_stop_diploid_analyses(tmp_path, workdir):
    changes = {"ploidy": 4, "relatedness_filtering": {"enabled": False}}
    bad = sh(f"snakemake -n -q --configfile {config_file(tmp_path, changes, ['admixture', 'snmf'])}", workdir)
    assert bad.returncode != 0 and "analyses.admixture" in bad.stdout + bad.stderr
    good = sh(f"snakemake -n -q --configfile {config_file(tmp_path, changes, ['snmf', 'treemix', 'structure', 'pcoa', 'amova'])}", workdir)
    assert good.returncode == 0, good.stdout + good.stderr


def test_pixy_multiallelic_switch(tmp_path, workdir):
    """All pixy commands get the option when it is on, and none by default."""
    for switch in (False, True):
        cfg = config_file(tmp_path, {"pixy": {"include_multiallelic_snps": switch, "stats": ["pi", "fst", "dxy"]}},
                          ["pixy", "genome_scan"])
        run = sh(f"snakemake -n -p --configfile {cfg}", workdir)
        assert run.returncode == 0, run.stdout + run.stderr
        commands = (run.stdout + run.stderr).count("--chunk_size 5000000")
        assert commands >= 6
        assert (run.stdout + run.stderr).count("--include_multiallelic_snps") == (commands if switch else 0)


def test_fstats_runs_dsuite_only_with_an_outgroup(tmp_path, workdir):
    for outgroup, expected in (("", False), ("Doc_BAR", True)):
        cfg = config_file(tmp_path, {"fstats": {"outgroup": outgroup}}, ["fstats"])
        run = sh(f"snakemake -n -q rules --configfile {cfg}", workdir)
        assert run.returncode == 0, run.stdout + run.stderr
        assert ("fstats_dsuite" in run.stdout + run.stderr) == expected


def test_fstats_populations(tmp_path):
    """Codes for the programs; small populations are ignored; an unknown outgroup stops with a message."""
    samples = tmp_path / "indpopdata.txt"
    samples.write_text("Ind\tSite\na\tZápad (W)\nb\tZápad (W)\nc\tEast\nd\tEast\ne\tSmall\nf\tOut 1\ng\tNorth\nh\tNorth\n")
    script = str(REPO / "workflow/scripts/fstats_populations.py")
    out = {name: str(tmp_path / name) for name in ("populations", "samples")}

    def run(outgroup):
        code = (f"import runpy, builtins\nfrom types import SimpleNamespace as N\n"
                f"builtins.snakemake = N(input=N(indpopdata={str(samples)!r}), output=N(**{out!r}), log=[{str(tmp_path / 'log')!r}],"
                f" params=N(column='Site', outgroup={outgroup!r}, min_individuals=2))\nrunpy.run_path({script!r})")
        return subprocess.run(["python", "-c", code], capture_output=True, text=True).returncode

    assert run("Out 1") == 0
    codes = dict(line.split("\t") for line in Path(out["samples"]).read_text().splitlines())
    assert codes == {"a": "P4", "b": "P4", "c": "P1", "d": "P1", "e": "xxx", "f": "Outgroup", "g": "P2", "h": "P2"}
    assert "Západ (W)" in Path(out["populations"]).read_text()
    assert run("Nowhere") != 0 and "no population 'Nowhere'" in (tmp_path / "log").read_text()


# --- Checkpoints: run them, then plan the rest again ---------------------------------------------


def test_workflow_continues_after_checkpoints(tmp_path, workdir):
    changes = {
        "relatedness_filtering": {"enabled": False},  # needs plink2
        "winpca": {"min_snps": 1, "window_size": 10},
        "gone2_currentne2_common": {"min_individuals": 2},
        "stairwayplot2": {"easysfs": {"min_individuals": 2, "project_to_n_diploids": 1}},
    }
    analyses = ["winpca", "gone2", "currentne2", "stairwayplot2", "relatedness"]
    cfg = config_file(tmp_path, changes, analyses)
    made = " ".join(
        f"results/test/{path}"
        for path in (
            "winpca/test.selected_contigs.txt",
            "gone2_currentne2_common/Site/test.gone2_currentne2_common_populations.tsv",
            "stairwayplot2/easysfs/Site/test.easysfs_populations.tsv",
            "relatedness_by_pop/test.populations.tsv",
        )
    )
    run = sh(f"snakemake -c2 -q --notemp --configfile {cfg} --rerun-triggers mtime -- {made}", workdir)
    assert run.returncode == 0, run.stdout + run.stderr
    plan = sh(f"snakemake -n --configfile {cfg} --rerun-triggers mtime", workdir)
    assert plan.returncode == 0, plan.stdout + plan.stderr
    for rule in ("winpca_pca", "gone2_run_seed", "easysfs_run", "relatedness_subset_vcf"):
        assert f"rule {rule}:" in plan.stdout + plan.stderr
    # Relatedness within a population uses only SNPs that vary there
    vcf = "results/test/relatedness_by_pop/vcf/test.Doc_BAR.vcf.gz"
    run = sh(f"snakemake -c2 -q --notemp --configfile {cfg} --rerun-triggers mtime -- {vcf}", workdir)
    assert run.returncode == 0, run.stdout + run.stderr
    counts = sh(f"bcftools query -f '%AC %AN\\n' {vcf}", workdir).stdout.split("\n")[:-1]
    assert counts and all(0 < int(row.split()[0]) < int(row.split()[1]) for row in counts)


# --- Filters ------------------------------------------------------------------------------------


def variant_filter(**settings):
    """bcftools expression that the workflow builds for these vcf_filtering settings."""
    text = (REPO / "workflow/rules/preprocessing.smk").read_text()
    code = text[text.index("def allele_count_expr") : text.index("# Helper function to get samples list")]
    scope = {"_vcf_filtering": lambda wildcards: settings}
    exec(code, scope)
    return scope["variant_filter_expr"](None)


GENOTYPES = {
    "singleton": "0/0 0/1 0/0 0/0 0/0",
    "two_copies": "0/0 0/1 0/1 0/0 0/0",
    "reference_is_rare": "1/1 1/1 0/1 1/1 1/1",
    "two_different_singletons": "0/0 0/1 0/2 0/0 0/0",
    "reference_absent": "1/1 1/1 1/2 1/1 1/1",
    "three_alleles": "0/0 1/1 2/2 1/2 0/1",
    "tetraploid_one_copy": "0/0/0/0 0/0/0/1 0/0/0/0 0/0/0/0 ./././.",
    "tetraploid_three_copies": "0/0/0/0 0/0/1/1 0/0/0/1 0/0/0/0 ./././.",
    "mixed_ploidy_two_copies": "0/0 0/0/1/1 0/0 0/0/0/0 ./.",
    "haploid_two_copies": "0 1 1 0 0",
    "many_missing": "0/1 0/1 ./. ./. ./.",
    "invariant": "0/0 0/0 0/0 0/0 0/0",
}


@pytest.mark.parametrize(
    "mac, maf, f_missing", [(1, 0, 1), (0, 0, 1), (1, 0.2, 1), (2, 0, 1), (1, 0, 0.5), (0, 0.1, 0.1)]
)
def test_variant_filter_counts_alleles_at_any_ploidy(tmp_path, mac, maf, f_missing):
    vcf = tmp_path / "in.vcf"
    header = '##fileformat=VCFv4.2\n##contig=<ID=1>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
    columns = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT a b c d e".replace(" ", "\t")
    rows, expected = [], set()
    for pos, (name, genotypes) in enumerate(GENOTYPES.items(), 1):
        calls = [g.split("/") for g in genotypes.split()]
        alleles = [a for call in calls for a in call if a != "."]
        minor = len(alleles) - max(alleles.count(a) for a in set(alleles))
        missing = sum("." in call for call in calls) / len(calls)
        if minor > mac and minor / len(alleles) >= maf and missing <= f_missing:
            expected.add(name)
        rows.append("\t".join(["1", str(pos), name, "A", "C,G" if "2" in alleles else "C", ".", ".", ".", "GT", *genotypes.split()]))
    vcf.write_text(header + columns + "\n" + "\n".join(rows) + "\n")
    (tmp_path / "samples").write_text("a\nb\nc\nd\ne\n")
    expr = variant_filter(mac=mac, maf=maf, f_missing=f_missing)
    run = sh(f"bcftools view -S {tmp_path}/samples -Ou {vcf} | bcftools view -i '{expr}' -Ou | bcftools query -f '%ID\\n'")
    assert set(run.stdout.split()) == expected, run.stderr


def test_filters_on_the_fixture(workdir):
    run = sh("bash .test/check_filters.sh", workdir)
    assert run.returncode == 0, run.stdout[-3000:] + run.stderr[-3000:]


def test_snp_alignment(tmp_path, workdir):
    """Same characters as the IUPAC genotypes of bcftools."""
    cfg = config_file(tmp_path, {"relatedness_filtering": {"enabled": False}}, ["rapidnj_snp"])
    fasta, vcf = "results/test/rapidnj-snp/test.snp.fasta", "results/test/filtered_data/test.analysis_snps.vcf.gz"
    run = sh(f"snakemake -c2 -q --notemp --configfile {cfg} -- {fasta}", workdir)
    assert run.returncode == 0, run.stdout + run.stderr
    lines = (workdir / fasta).read_text().split()
    sequences = dict(zip((name[1:] for name in lines[::2]), lines[1::2]))
    rows = [row.split() for row in sh(f"bcftools query -f '[%IUPACGT ]\\n' {vcf}", workdir).stdout.splitlines()]
    samples = sh(f"bcftools query -l {vcf}", workdir).stdout.split()
    expected = {n: "".join("N" if "." in g else g[0] for g in col) for n, col in zip(samples, zip(*rows))}
    assert sequences == expected


# --- Polyploids ------------------------------------------------------------------------------------


def small_vcf(path, *rows):
    """VCF with the samples a (4x), b (4x) and c (2x)."""
    header = '##fileformat=VCFv4.2\n##contig=<ID=1>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
    columns = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT a b c".replace(" ", "\t")
    lines = ["\t".join(["1", str(i + 1), ".", "A", "C", ".", ".", ".", "GT", *row.split()]) for i, row in enumerate(rows)]
    path.write_text(header + "\n".join([columns, *lines]) + "\n")
    return path


MIXED_PLOIDY = ("0/0/0/1 0/0/1/1 0/1", "1/1/1/1 ./././. 0/0")


def test_structure_file_has_one_row_per_allele_copy(tmp_path):
    vcf, out = small_vcf(tmp_path / "in.vcf", *MIXED_PLOIDY), tmp_path / "out.str"
    run = sh(f"python workflow/scripts/vcf_to_structure.py --vcf {vcf} --out {out} --ploidy 4")
    assert run.returncode == 0, run.stderr
    rows = [line.split() for line in out.read_text().splitlines()]
    assert [row[0] for row in rows] == list("aaaabbbbcccc")
    assert [row[2] for row in rows] == "1 1 1 2 1 1 2 2 1 2 -9 -9".split()
    assert [row[3] for row in rows] == "2 2 2 2 -9 -9 -9 -9 1 1 -9 -9".split()
    assert sh(f"python workflow/scripts/vcf_to_structure.py --vcf {vcf} --out {out} --ploidy 2").returncode != 0


def test_distances_use_the_ploidy_of_each_genotype(tmp_path):
    vcf = small_vcf(tmp_path / "in.vcf", *MIXED_PLOIDY)
    out = {name: str(tmp_path / name) for name in ("kosman", "euclidean", "avgsquared")}
    code = f"""
import runpy, builtins
from types import SimpleNamespace as N
builtins.snakemake = N(input=N(vcf={str(vcf)!r}), output=N(**{out!r}), log=[{str(tmp_path / "log")!r}])
runpy.run_path("workflow/scripts/calculate_genetic_distances.py")
"""
    run = subprocess.run(["python", "-c", code], cwd=REPO, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    k = [line.split("\t")[1:] for line in Path(out["kosman"]).read_text().splitlines()[1:]]
    # a = 0.25 and 1, b = 0.5 and missing, c = 0.5 and 0
    assert [float(k[i][j]) for i, j in ((0, 1), (0, 2), (1, 2))] == pytest.approx([0.25, 0.625, 0])
    e = [line.split("\t")[1:] for line in Path(out["euclidean"]).read_text().splitlines()[1:]]
    assert float(e[0][2]) == pytest.approx((0.5**2 + 2**2) ** 0.5)
    assert float(e[0][1]) == pytest.approx((0.5**2 + 1**2) ** 0.5)
