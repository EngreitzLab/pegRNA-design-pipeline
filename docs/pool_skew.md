# Stage 06 — pool skew QC

After the pool is synthesised and cloned, sequence it and check how evenly the
pegRNAs are represented.

```
skew ratio = 90th percentile count / 10th percentile count
```

1.0 is a perfectly uniform pool. A skew ratio of < 3 is desirable.

The stage takes two things: the **demultiplexed FASTQ files** for each sample,
and the **pegRNA design** — a FASTA of the ordered oligos to align against,
plus the design table naming each oligo and its subpool.

```
fastq ──> trim (fastp) ──> align (bowtie2) ──> count ──> skew
             ▲                    ▲                        ▲
       max_len1/2          mapping_fasta              design table
```

Reads are aligned to the **designed oligos**, not to the genome, so each read
is assigned to the pegRNA it came from.

---

## Running it

Stage 06 is independent of the design stages. With `only: true` it needs no
genome FASTA, no off-target bitfile and no edits table:

```yaml
# config/my_skew.yaml
results_dir: results_skew
skew:
  enabled: true
  only: true

  fastq_dir: data/fastq
  mapping_fasta: results/05_CombinePools/pool.fa

  design: results/05_CombinePools/pool.design.txt
  id_column: OligoID
  subpool_column: subpool
```

```bash
snakemake -s workflow/Snakefile skew --configfile config/my_skew.yaml --cores 4
```

> Put the `skew` target **before** `--configfile`; `--configfile` takes a list
> and will otherwise swallow it as a second config file.

### Inputs

**FASTQ files.** One paired set per sample, already demultiplexed. The sample
name is the part of the R1 filename before Illumina's `_S<n>_`, so
`P153_S14_L001_R1_001.fastq.gz` becomes sample `P153`. Set `r1_tag`/`r2_tag`
if your files are not named `_R1_`/`_R2_`.

**Mapping FASTA.** The full ordered oligo sequences, one record per oligo, the
record name matching the `OligoID` in the design table. Stage 05 writes this as
`results/05_CombinePools/pool.fa`.

**Design table.** The stage-05 design table, which supplies the complete list
of intended oligos and their subpool assignments. See the two sections below —
both matter more than anything else on this page.

### Trimming

Reads are trimmed before alignment, and this is not optional housekeeping. An
untrimmed read runs past the variable region into constant vector sequence,
and `--very-sensitive-local` will then soft-clip it onto the wrong oligo. Read
1 is cut to the spacer, read 2 to at most the extension:

```yaml
  trim:
    max_len1: 30
    max_len2: 80
    average_qual: 28
```

### Starting further along

If the reads are already aligned or counted, skip the earlier steps:

```yaml
  bams: [aligned/rep1.bam, aligned/rep2.bam]     # or
  counts: [counts/rep1.count.txt]                 # '<count><TAB><name>'
```

The script can also be called directly:

```bash
python workflow/scripts/CalculatePoolSkew.py \
    --counts counts/*.count.txt \
    --design results/05_CombinePools/pool.design.txt \
    --subpool-column subpool \
    --out results/06_PoolSkew/pool
```

---

## The subpool is the unit, not the pool

**Read this before `--design`, because it dominates it.**

A pool is normally ordered as several subpools, each with its own PCR primer
pair. Each sequencing sample amplifies **one** subpool. A skew taken over the
whole design table therefore averages the subpool you amplified together with
all the ones you did not, which show up as near-total dropout.

The published PPIF sample `P153` makes the point. Run it against the whole
1988-oligo variant-EFFECTS pool and against its own subpools:

| scope | n_designed | detected | skew |
|---|---|---|---|
| whole pool (`__ALL__`) | 1987 | 749 (37.7%) | **inf** |
| `PPIF_promoter-optiScaffold-pegRNAsgOptiGibson` | 132 | 132 (100%) | **2.60** |
| `PPIF_promoter-pegRNAsgOptiGibsonOrigScaffold` | 132 | 132 (100%) | **8.94** |

The pool-level `inf` is an artefact. 97.98% of P153's reads are in the first
subpool and 1.87% in the second — 99.85% in the two PPIF promoter subpools,
exactly as the PCR intended. Both have **zero** dropout.

Read depth matters when interpreting the two. This amplicon targeted the
optiScaffold subpool, so its 2.60 is measured on ~1.05 M reads and is the
real number. The OrigScaffold subpool saw only ~20 k reads across 132 oligos,
about 150 each, and its 8.94 reflects that sampling noise rather than a
skewed library. Judge a subpool's skew only when the sample actually
amplified it.

So pass `subpool_column` (or `--subpool-column`) whenever the design has
subpools, and read the subpool rows:

```yaml
skew:
  design: results/05_CombinePools/pool.design.txt
  id_column: OligoID
  subpool_column: subpool          # the stage-05 column name
```

Output then carries a `subpool` column: one row per subpool, plus a
pool-level row labelled `__ALL__`. The extra columns `subpool_reads` and
`pct_of_aligned` tell you which subpool a sample actually amplified — if the
subpool you intended is not the one holding ~all the reads, the PCR primers
were wrong, and that is worth knowing before you read the skew at all.

### Validation

`tests/run_regression.sh` replays sample P153 from the published pool and
checks every subpool against the values recorded for that library in 2021.
All seven reproduce exactly, along with the designed and undetected counts:

| subpool | skew | designed | undetected |
|---|---|---|---|
| PPIF_promoter-optiScaffold-pegRNAsgOptiGibson | 2.5973 | 132 | 0 |
| PPIF_promoter-pegRNAsgOptiGibsonOrigScaffold | 8.9437 | 132 | 0 |
| PPIF_enhancer-optiScaffold-pegRNAsgOptiGibson | 7.0000 | 105 | 8 |
| Hek3-optiScaffold-pegRNAsgOptiGibson | 2.3500 | 114 | 70 |
| IL2RA_enhancer-optiScaffold-pegRNAsgOptiGibson | 2.0000 | 126 | 84 |
| PPIF_neg_ctrl-optiScaffold-pegRNAsgOptiGibson | 2.2500 | 126 | 90 |
| IL2RA_promoter-optiScaffold-pegRNAsgOptiGibson | 1.5000 | 111 | 75 |

Those are `skew_detected` values. Only the two PPIF_promoter subpools were
amplified by this sample; the rest are near-empty by design, and their tidy
skew ratios are computed over the handful of oligos that were detected. The
design-anchored `skew` column reports `inf` for them, which is the honest
answer. Read `pct_of_aligned` first to see which subpool a sample actually
targeted.

That test starts from the recorded count files. Starting instead from the
original P153 FASTQs and running the whole stage gives numbers that are close
but not identical:

| | from the 2021 counts | from the 2021 FASTQs |
|---|---|---|
| aligned reads | 1,085,060 | 1,085,060 |
| PPIF_promoter-optiScaffold | 2.5973 | 2.5646 |
| PPIF_promoter-OrigScaffold | 8.9437 | 8.7398 |

The read yield is identical, so trimming and the align/no-align decision agree
exactly. What differs is *which* oligo about 1.3% of reads are assigned to.
Many pegRNAs in a pool share a spacer or a scaffold and differ by a few bases,
so a read can align equally well to several of them, and bowtie2 breaks those
ties with a hash of the read that changes between versions. The effect is
small and one-directional: we detect 122 oligos the 2021 run did not, carrying
296 reads between them (median 2 reads each).

Within a fixed bowtie2 version the result is exactly reproducible — two
independent runs of this stage produce byte-identical count files. Install
from `workflow/envs/pegrna-design.lock.txt` to pin the version.

---

## Always pass `--design`

**This is the one thing that can make the number meaningless.**

The counts file only contains oligos with at least one read. Oligos that
dropped out of the pool entirely are simply *absent* from the file — so a skew
computed from counts alone is taken over the oligos you recovered, and silently
ignores the ones you lost.

A worked example, 100 designed oligos of which 20 dropped out completely:

| | n_designed | n_detected | n_undetected | p10 | p90 | **skew** |
|---|---|---|---|---|---|---|
| without `--design` | – | 80 | *invisible* | 92.0 | 108.0 | **1.17** |
| with `--design` | 100 | 80 | 20 | 0.0 | 107.1 | **inf** |

Without the design table a 20%-dropout pool reports skew 1.17, which looks
excellent. With it, the same data reports `inf` and `n_undetected: 20`.

The pipeline warns when `skew.design` is unset, and reports both numbers when
it is set (`skew` over all designed oligos, `skew_detected` over observed ones
only).

---

## Output

`results/06_PoolSkew/pool.skew.tsv` — one row per sample:

| Column | Meaning |
|---|---|
| `total_reads` / `aligned_reads` / `unaligned_reads` | read accounting (unaligned = the `*` row) |
| `pct_aligned` | low values suggest a wrong reference or trimming problem |
| `n_designed` / `n_detected` / `n_undetected` / `pct_detected` | coverage of the design (needs `--design`) |
| `n_low_count` | oligos at or below `low_count_threshold` reads |
| `reads_not_in_design` | aligned references absent from the design table — a mismatch warning |
| `p10` / `p50` / `p90` | count percentiles over all designed oligos |
| **`skew`** | **the headline number**, p90/p10 over all designed oligos |
| `skew_detected`, `p10_detected`, `p90_detected` | the same over detected oligos only |

`results/06_PoolSkew/pool.counts.tsv` — oligo × sample count matrix, zero-filled,
for comparing replicates.

Intermediates are kept under `results/06_PoolSkew/`: `aligned/<sample>.bam`
(+ index, + unaligned reads), `counts/<sample>.count.txt`, and the fastp
HTML/JSON reports under `trimmed/`.

No plots are produced; the numbers go straight into a table.
