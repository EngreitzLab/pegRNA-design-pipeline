# pegRNA design pipeline

A single, reproducible Snakemake pipeline for designing pooled pegRNA libraries
for prime-editing variant screens.

---

## Pipeline

```
  regions.bed ──┐
                ├─> [02] design + score spacers ──> designGuides.txt
                │        CRISPRDesigner.jar — MIT specificity, hg19
                │
   edits.txt ───┼─> [03] design pegRNAs ────────> pegRNAs.full.tsv
                │        PBS / RT template / scaffold / cloning oligos
                │
                ├─> [04] select pegRNAs ────────> Variants.full.tsv
                │        N per variant, by spacer proximity
                │
                └─> [05] combine subpools ──────> pool.SequencesToOrder.txt
                         primer handles, pool padding

  ─── after synthesis, cloning and sequencing ──────────────────────────
  fastq + design ──> [06] pool skew QC ────────> pool.skew.tsv
                          trim, align, count; skew = p90/p10 of counts
```

Stage 01 — choosing regions and enumerating the edits you want — is
project-specific. The pipeline takes `regions` (BED) and `edits` (table), 
as inputs. A helper for the tiling-mutagenesis case is documented in
[docs/stage01_choose_regions.md](docs/stage01_choose_regions.md).

Stage 02 uses `CRISPRDesigner.jar`: NGG spacer enumeration plus an MIT
specificity score read from a precomputed off-target file. hg19 only

Stage 06 should be run after cloning and sequencing the pegRNA library. It
takes the demultiplexed FASTQ files and the pegRNA design, trims and aligns the
reads to the designed oligos, counts them, and reports the skew of the library.
See [docs/pool_skew.md](docs/pool_skew.md).

---

## Install

```bash
conda env create -f workflow/envs/pegrna-design.yml
conda activate pegrna-design
```

One environment covers every stage. `workflow/envs/pegrna-design.lock.txt`
pins exact builds if you need a byte-identical install.

Check it works. This downloads only chr10 (~40 MB) and takes about a minute:

```bash
./scripts/download_references.sh hg19 --test-chr10
./tests/run_regression.sh reference/hg19/chr10.fa
```

`tests/run_regression.sh` checks each stage. It is an installation check, 
not a full reproduction: it starts from a committed spacer table and so skips stage 02.

---

## Reproducing the published PPIF design

`config/config.PPIF-tiling.yaml` is the worked example: the PPIF tiling
design, with the exact parameters used for it.

```bash
./scripts/download_references.sh hg19 --test-chr10   # chr10 only, ~40 MB
snakemake --configfile config/config.PPIF-tiling.yaml -n
snakemake --configfile config/config.PPIF-tiling.yaml --cores 8
```

**You do not need the whole genome for this.** The PPIF promoter tile is on
chr10, and the jar only reads the chromosomes named in the regions BED, so
chr10 is the only sequence the design stages ever touch.

Measured against the committed stage-02 fixture, a chr10-only run returns the
identical 208 spacers — same coordinates, sequences and strands — with MIT
specificity scores agreeing to within 0.01% and no guide changing filter
status. The scores are not bit-identical; whether that is the chr10 FASTA,
the JVM, or run-to-run variation in the jar has not been established.

Budget a few hours; the stage-02 off-target scan dominates and parallelizes
with `--cores`.

### Reference data

`scripts/download_references.sh` fetches the genome from UCSC and derives
chrom.sizes:

| File | Download | On disk |
|---|---|---|
| `chr10.fa` (+ `.fai`), with `--test-chr10` | ~40 MB | ~135 MB |
| `male.hg19.fa` (+ `.fai`), full genome | ~900 MB | ~3.1 GB |
| `<build>.chrom.sizes` | — | 2 KB |

Use the full genome only to design outside chr10.

The off-target index is too large to script. Download it
[here](https://drive.google.com/drive/folders/1F5-v0KopsE7hshjwMbHEryXd2wkDdR2Q):

```
hg19.CRISPR.bit         Custom bit-compressed index for off-target scoring for hg19
mm9.CRISPR.sorted.bit   Custom bit-compressed index for off-target scoring for mm9
filteredGuides.210615Combined.bed.gz    Pre-designed and pre-scored gRNAs in a large
                        number of regions in the human genome (hg19), including all
                        gene promoters, GATA1 and MYC loci, and others.
regions.210615Combined.bed  Regions corresponding to the gRNAs designed above.
```

Only the `.bit` file for your build is required; put it at
`references.off_target_bits`. The last two are optional — set
`references.predesigned_guides` to reuse them and skip re-scoring regions
already done.

Same folder as
[EngreitzLab/CRISPRDesigner](https://github.com/EngreitzLab/CRISPRDesigner),
the upstream implementation of stage 02.

---

## Designing a new library

```bash
cp config/config.yaml config/my_project.yaml
$EDITOR config/my_project.yaml
snakemake --configfile config/my_project.yaml -n       # dry run first
snakemake --configfile config/my_project.yaml --cores 8
```

No target runs everything the config enables. To run one stage, name its
target — each pulls in the stages it depends on:

| Target | Stage | Produces |
|---|---|---|
| `guides` | 02 | scored spacers |
| `pegrnas` | 03 | every viable pegRNA per edit |
| `select` | 04 | the chosen pegRNA per variant |
| `pools` | 05 | the oligo order |
| `skew` | 06 | post-sequencing QC |

### Step by step

[`log.sh`](log.sh) is the same walkthrough as copy-pasteable commands.

**1. Install.** See [Install](#install). Then
`cp config/config.yaml config/my_project.yaml`.

**2. Choose regions and edits.** Project-specific, outside the workflow:
produce a regions BED and an edits table, and point `regions:` and `edits:`
at them. Recipes in
[docs/stage01_choose_regions.md](docs/stage01_choose_regions.md).

> The edits table needs a header row, and cannot be regenerated — the tiling
> helper draws substitutions with an unseeded RNG. Keep it.

**3. Design pegRNAs.** Set `pegrna:` — `vector`, PBS and RT template lengths
and GC minima, `maxUUcount`. Run `snakemake ... pegrnas`.

**4. Select one pegRNA per variant.** Set `select:` — `guidesPerVariant`,
`spacerChoice: closest`, and `strictPegRegions` to keep pegRNAs inside your
genotyping amplicons. Run `snakemake ... select`, then read
`04_SelectPegRNAs/Variants.core.tsv`.

> `spacerChoice: mixed` uses an unseeded RNG: its choices differ every run
> and cannot be reproduced.

**5. Combine subpools and order.** Set `pools:`, run `snakemake ... pools`.
Order `05_CombinePools/pool.SequencesToOrder.txt`. Keep `pool.design.txt` —
step 6 needs it.

**6. Pool skew QC**, after synthesis, cloning and sequencing. Set `skew:`
with `only: true` (skips the design stages, so no genome or edits table
needed) and run `snakemake ... skew`. See
[docs/pool_skew.md](docs/pool_skew.md).

---

## Outputs

Everything lands under `results_dir`, one directory per stage:

```
02_GuideDesign/     designGuides.txt      scored spacers that passed the filters
                    designGuides.bed      the same spacers, for a genome browser
03_DesignPrimeEditor/
                    <design>.core.tsv     every pegRNA designed, readable columns
                    <design>.full.tsv     the same rows, all 46 columns
                    <design>.full.bed         pegRNA footprints, for a browser
                    <design>.full.bedgraph    pegRNAs covering each variant
                    <design>.full.stats.pdf   QC plots for the design
                    <design>.<region>.*       the above per region,
                                              with splitOutputByRegion
04_SelectPegRNAs/   Variants.core.tsv     the chosen pegRNA(s) per variant
                    Variants.full.tsv     the same rows, all 48 columns
                    Variants.full.bed / .bedgraph / .stats.pdf, and the
                    same per-region split as stage 03
05_CombinePools/    pool.SequencesToOrder.txt  what you send to the synthesizer
                    pool.primersToOrder.txt    the subpool amplification primers
                    pool.design.txt            oligo -> subpool map, the input
                                               stage 06 needs after sequencing
                    pool.full.txt              every column, for the record
                    pool.subpools.txt          one line per subpool
                    pool.fa                    the oligos as FASTA; stage 06
                                               aligns reads against this
06_PoolSkew/        pool.skew.tsv         post-sequencing QC (see docs/pool_skew.md)
                    counts/<sample>.count.txt  reads per oligo
                    aligned/, trimmed/         BAMs and fastp reports
```

**Read the `.core.tsv` files.** `04_SelectPegRNAs/Variants.core.tsv` — the
final pegRNA per variant — is usually the one you want; stage 03's tables
hold every candidate and are long.

`.core.tsv` and `.full.tsv` hold the same rows in the same order; `.core.tsv`
just drops the columns that bury the useful ones. Nothing is recomputed.

### Columns in `.core.tsv`

| Column | Meaning |
|---|---|
| `pegID`, `variantName`, `region` | identifiers |
| `chr`, `variantStart`, `variantEnd`, `ref`, `alt` | the edit being installed |
| `guideStrand`, `guideStart`, `guideEnd`, `spacer` | the 20 nt spacer and where it binds |
| `editPositionRelativeToNick0Based` | **nick-to-edit distance**, in bp |
| `editOverlapsPam` | `True` if the edit disrupts the PAM |
| `primerBindingSite`, `pbsLength`, `pbsGCpct` | PBS |
| `rtTemplate`, `rtTemplateLength`, `rtLengthPastEdit`, `rtGCpct` | RT template |
| `uuCount`, `warningFlapEndsInG` | quality flags |
| `pegRNASequence` | **the full pegRNA**: spacer + scaffold + RT template + PBS |
| `CoreOligo` | the same pegRNA **with the cloning handles** |
| `source`, `priority` | stage 04 only: which design the pegRNA came from |

### What `.full.tsv` adds

PBS and RT template coordinates, the spacer again as `GuideSequence` and
`GuideSequenceMinusG`, the constant cloning handles (`LeftGA`, `RightGA`),
and two sets of cloning oligos:

- unprefixed (`SpacerOligoTop`, `ExtensionOligoTop`, …) — for the vector you
  set as `pegrna: vector:`
- `sgOpti.*` — the same oligos for the sgOpti scaffold

These two are the usual source of confusion: `pegRNASequence` and
`sgOpti.pegRNASequence` are **different scaffolds, not duplicates**. Use the
unprefixed columns unless you are cloning into sgOpti.

---

## Configuration

`config/config.yaml` is a documented template. The parameters that change the
designed pegRNAs are under `pegrna:` — PBS length, RT template length, GC
minima, UU count, and the cloning `vector`.

All of them are passed **explicitly** to the design script by the workflow.
None are left to script defaults. 

---

## Repository layout

```
log.sh            copy-pasteable walkthrough of the whole process
config/           configuration template
resources/        cloning vector and subpool primer tables
workflow/
  Snakefile       entry point
  rules/          one file per stage
  scripts/        design code (vendored) + CRISPRDesigner.jar
  envs/           conda environment + lockfile
scripts/          reference download helper
tests/            PPIF regression test and its fixtures
docs/             stage notes
  protocol_steps/ log.sh split one file per step, for the paper's figures
```

---

## Citation

If you use this pipeline, cite the STAR Protocols paper.
