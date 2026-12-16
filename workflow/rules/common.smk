###############################################################################
## Shared helpers and up-front config validation.
##
## The original pipeline failed deep inside a Java call or a pandas traceback
## when a reference path was stale. Most of those paths are checked here instead,
## so `snakemake -n` reports them before anything runs.
###############################################################################

import os
import sys
from snakemake.exceptions import WorkflowError

## Directory containing this workflow (so the pipeline works from any cwd).
##
## Use workflow.basedir, NOT workflow.snakefile: while an include is being
## processed, workflow.snakefile points at the included file (rules/common.smk),
## so deriving paths from it yielded "<repo>/workflow/workflow/scripts".
## workflow.basedir is always the directory of the main Snakefile.
WORKFLOW_DIR = os.path.abspath(workflow.basedir)          # <repo>/workflow
REPO_ROOT = os.path.dirname(WORKFLOW_DIR)                 # <repo>
SCRIPTS = os.path.join(WORKFLOW_DIR, "scripts")           # <repo>/workflow/scripts

if not os.path.isfile(os.path.join(SCRIPTS, "DesignPrimeEditor.py")):
    raise WorkflowError(
        "Could not locate the workflow scripts directory (looked in {}). "
        "This usually means the repository layout has changed.".format(SCRIPTS))

## CRISPRDesigner.jar scores off-targets from a precomputed bitfile, which
## exists only for these builds.
GENOME_BUILDS = ("hg19", "mm9")


def _require(cfg, key, where):
    if key not in cfg or cfg[key] in (None, ""):
        raise WorkflowError(
            "Missing required config key '{}' under {}".format(key, where))
    return cfg[key]


def _check_file(path, label, extra=""):
    if not os.path.exists(path):
        raise WorkflowError(
            "{} not found:\n    {}\n"
            "Fix the path in your config file, or run scripts/download_references.sh "
            "to fetch the reference data.{}".format(label, path, extra))


def validate_skew_config(config):
    """Validate stage 06 inputs (post-sequencing pool QC)."""
    skew = config.get("skew", {})
    fastq_dir = skew.get("fastq_dir")
    bams = skew.get("bams") or []
    counts = skew.get("counts") or []

    if not fastq_dir and not bams and not counts:
        raise WorkflowError(
            "Pool skew QC is enabled but has no reads to work from.\n"
            "Set skew.fastq_dir to the directory of demultiplexed FASTQ files "
            "(plus skew.mapping_fasta, the FASTA of the designed oligos to "
            "align against).\n"
            "Alternatively, start further along with skew.bams, or with "
            "skew.counts files of the form '<count><TAB><name>'.")

    if fastq_dir:
        if not os.path.isdir(fastq_dir):
            raise WorkflowError(
                "skew.fastq_dir is not a directory:\n    {}".format(fastq_dir))
        mapping = skew.get("mapping_fasta")
        if not mapping:
            raise WorkflowError(
                "skew.fastq_dir is set, so the reads must be aligned to the "
                "pegRNA design, but skew.mapping_fasta is not set.\n"
                "Point it at the FASTA of the ordered oligos -- stage 05 writes "
                "one as <pool>.mapping.fa.")
        _check_file(mapping, "Skew mapping FASTA")

    for path in list(bams) + list(counts):
        _check_file(path, "Skew input")

    if skew.get("design"):
        _check_file(skew["design"], "Skew design table")
    else:
        ## Not fatal, but the resulting number means something narrower.
        sys.stderr.write(
            "[config] WARNING: skew.design is not set. Skew will be computed over\n"
            "         DETECTED oligos only and will exclude dropouts, which biases\n"
            "         it low. Point skew.design at the pool design table for the\n"
            "         pool-level number.\n")


## The R libraries CRISPRDesigner.jar's embedded efficacy-score script loads.
## Read out of the jar, so the list is complete:
##   unzip -p CRISPRDesigner.jar nextgen/editing/crispr/score/GuideEfficacyScore.class \
##     | strings | grep -oE 'library\([A-Za-z0-9._]+\)' | sort -u
V1_R_PACKAGES = ("e1071", "limma")


def _check_v1_r_dependencies():
    """Check Rscript and its two libraries before stage 02 burns an hour.

    The jar runs the off-target scan first and only then calls R. If R fails,
    the jar dies before writing filteredGuides.bed and the whole scan is lost,
    so this must be caught up front rather than diagnosed from the wreckage.
    """
    import shutil
    import subprocess

    if shutil.which("Rscript") is None:
        raise WorkflowError(
            "designer 'v1' needs Rscript on PATH: CRISPRDesigner.jar shells out "
            "to R for the on-target (SSC) score.\n"
            "    conda env create -f workflow/envs/pegrna-design.yml")

    missing = []
    for pkg in V1_R_PACKAGES:
        try:
            proc = subprocess.run(
                ["Rscript", "--vanilla", "-e",
                 "suppressMessages(library({}))".format(pkg)],
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        except OSError as exc:
            raise WorkflowError("could not run Rscript: {}".format(exc))
        if proc.returncode != 0:
            missing.append(pkg)

    if missing:
        raise WorkflowError(
            "designer 'v1' is missing R package(s): {}\n\n"
            "CRISPRDesigner.jar calls R for the on-target (SSC) score *after* "
            "the off-target scan. A missing package kills the jar before it "
            "writes filteredGuides.bed, so the entire scan (40-90 min per "
            "chunk) is discarded.\n\n"
            "Install the pinned environment:\n"
            "    conda env create -f workflow/envs/pegrna-design.yml".format(
                ", ".join(missing)))


def pegrna_designs(config):
    """Ordered list of (name, params) for stage 03.

    The published PPIF pool was not produced by a single stage-03 run. It
    selected from THREE, in priority order -- a 30 nt RT template, a 50 nt
    one, and a 50 nt one over leniently-filtered guides -- because the
    shorter/stricter passes cannot reach every edit. RT30 alone covers 315 of
    the 363 published variants; the cascade covers all 363.

    So `pegrna:` may carry a `designs:` list, each entry a name plus whatever
    parameters it overrides on the base block. Order is significant: stage 04
    prefers earlier entries. With no `designs:` key this returns the single
    base design, and the pipeline behaves exactly as before.
    """
    base = {k: v for k, v in config["pegrna"].items() if k != "designs"}
    designs = config["pegrna"].get("designs")
    if not designs:
        return [("pegRNAs", base)]

    out = []
    for i, d in enumerate(designs):
        if not isinstance(d, dict) or "name" not in d:
            raise WorkflowError(
                "pegrna['designs'][{}] must be a mapping with a 'name' key; "
                "got {!r}".format(i, d))
        merged = dict(base)
        merged.update({k: v for k, v in d.items() if k != "name"})
        out.append((str(d["name"]), merged))

    names = [n for n, _ in out]
    dupes = {n for n in names if names.count(n) > 1}
    if dupes:
        raise WorkflowError(
            "pegrna['designs'] has duplicate name(s): {}. Each design writes "
            "<name>.full.tsv, so names must be unique.".format(
                ", ".join(sorted(dupes))))
    bad = [n for n in names if "/" in n or n.startswith(".")]
    if bad:
        raise WorkflowError(
            "pegrna['designs'] name(s) not usable as filenames: {}".format(
                ", ".join(bad)))
    return out


def validate_config(config):
    """Fail fast, with an actionable message, on the mistakes that actually happen."""

    ## Post-sequencing QC only: none of the design inputs are required.
    if config.get("skew", {}).get("only", False):
        validate_skew_config(config)
        return

    if config.get("skew", {}).get("enabled", False):
        validate_skew_config(config)

    build = config.get("genome_build")
    if build not in GENOME_BUILDS:
        raise WorkflowError(
            "genome_build must be one of {} but is {!r}. The MIT specificity "
            "score used by CRISPRDesigner.jar is only available for these "
            "builds.".format(" / ".join(GENOME_BUILDS), build))

    refs = config.get("references", {})

    fasta = _require(refs, "genome_fasta", "references")
    _check_file(fasta, "Genome FASTA")
    if not os.path.exists(fasta + ".fai"):
        raise WorkflowError(
            "Genome FASTA is not indexed - no .fai next to it:\n    {}.fai\n"
            "Create it with:  samtools faidx {}".format(fasta, fasta))

    _check_file(_require(refs, "genome_sizes", "references"), "Genome sizes file")

    _check_v1_r_dependencies()
    _check_file(_require(refs, "off_target_bits", "references"),
                "Off-target bitfile",
                "\nThis file is ~1.4 GB and is not redistributed with the repo; "
                "see scripts/download_references.sh.")

    ## Pre-designed guide sets are optional, but a stale path here is a classic
    ## silent failure, so validate any that are configured.
    for name, entry in (refs.get("predesigned_guides") or {}).items():
        for key in ("guides", "regions"):
            _check_file(entry[key],
                        "Pre-designed guide set '{}' ({})".format(name, key))

    _check_file(_require(config, "regions", "top level"), "Regions BED (stage 02 input)")
    _check_file(_require(config, "edits", "top level"), "Edits table (stage 03 input)")

    ## The vector must actually exist in the cloning table, otherwise
    ## DesignPrimeEditor.py dies with an opaque pandas .item() error.
    peg = config.get("pegrna", {})
    vector = _require(peg, "vector", "pegrna")
    table = _require(peg, "vector_designs", "pegrna")
    _check_file(table, "Vector designs table")
    with open(table) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        names = [line.split("\t")[0] for line in fh if line.strip()]
    if vector not in names:
        raise WorkflowError(
            "Vector {!r} is not in {}.\nAvailable vectors:\n  {}".format(
                vector, table, "\n  ".join(sorted(names))))

    choice = config.get("select", {}).get("spacerChoice", "closest")
    if choice not in ("closest", "mixed"):
        raise WorkflowError(
            "select.spacerChoice must be 'closest' or 'mixed', got {!r}".format(choice))


def flag(cfg, key, flagname):
    """Render an argparse store_true flag only when the config value is truthy."""
    return flagname if cfg.get(key) else ""
