# Stage 01 — choosing regions and edits

Stage 01 is **not** part of the Snakemake workflow. It is the project-specific
step where you decide what to target. The pipeline consumes its two outputs:

| Config key | File | Format |
|---|---|---|
| `regions` | BED | `chr` `start` `end` `name` — where stage 02 looks for spacers |
| `edits` | TSV **with a header** | `chr` `start` `end` `name` `ref` `alt` `region` — the edits to design pegRNAs for |

> The edits table needs a header row, even though the upstream Broad
> documentation says it should not.

Two patterns cover most designs.

---

## Pattern A — tiling mutagenesis

Used for the published PPIF design. `CreateVariantTable.py` walks a region in
fixed-size windows and emits a substitution for each.

```bash
# regions for spacer design: amplicons, padded
bedtools slop -b 500 -g hg19.chrom.sizes -i amplicons.bed \
  | bedtools sort -i stdin | bedtools merge -i stdin -c 4 -o first \
  > regions.bed

# the edit table: 5 bp tiles, each replaced by 3 of 12 fixed substitutions
SUBS="AACCC,AGCCA,CAGTC,CCCTT,CGCCG,CTCAG,GAGGC,GCAGC,GGGAA,GTGCA,TCGGT,TTGGG"
python workflow/scripts/CreateVariantTable.py \
  --input       editRegions.bed \
  --genomeFasta reference/hg19/male.hg19.fa \
  --output      edits.tile5.txt \
  --window 5 --offset 5 \
  --substitute "$SUBS" --substituteN 3
```

> **Warning — this is not reproducible.** `--substituteN` and `--randomBalanced`
> select substitutions with an unseeded RNG, so every run gives a different
> edit table. **Keep the generated table as a primary artifact**; it cannot be
> regenerated once lost.

Other useful modes:

| Flag | Effect |
|---|---|
| `--mutagenesis` | every base → A/T/C/G (use `--window 1 --offset 1`) |
| `--replaceWithN` | replace each window with Ns |
| `--reverse` | scramble by reversing the window |
| `--randomBalanced N` | N random ≥50% GC replacements per window (unseeded) |

## Pattern B — a defined variant list

For GWAS variants or model-nominated variants, write the edits table directly
and derive the spacer-search regions by padding:

```bash
sed 1d variants.txt \
  | bedtools slop -b 50 -g hg19.chrom.sizes -i stdin \
  | cut -f 1-3,7 | sort | uniq \
  > regions.bed
```

50 bp of padding is the usual choice: a spacer must sit close enough to the
edit for the RT template to reach it.

---

## Restricting spacers away from genotyping primers

If the screen is read out by amplicon sequencing, keep pegRNAs from overlapping
the gDNA primers:

```bash
bedtools slop -b -14 -g hg19.chrom.sizes -i amplicons.bed > guideRegions.bed
bedtools intersect -a designGuides.bed -b guideRegions.bed -f 1.0 > designGuides.filtered.bed
```

`-f 1.0` requires the spacer to fall entirely inside the allowed region.

---

## The PPIF test case

`tests/data/PPIF_tiling/` holds the stage-01 products of the 2021
variant-EFFECTS PPIF tiling design, subset to the PPIF promoter tile:

```
PPIF.guideRegions.bed     1 region    (chr10, PPIF promoter)
PPIF.tile5.edits.txt      132 edits   (5 bp tiles x 3 substitutions)
expected/designGuides.txt 208 spacers (stage 02 output, MIT specificity > 50)
expected/RT30.PPIF_promoter_original_set1.tsv
                          312 pegRNAs, the stage-03 design as published
expected/Variants.closest.tsv
                          120 pegRNAs, one per variant (stage 04)
```

These are committed because, as above, the edit table cannot be regenerated.
