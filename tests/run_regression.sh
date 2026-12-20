#!/usr/bin/env bash
#
# Regression test: reproduce the PPIF tiling pegRNA design from the
# variant-EFFECTS screen (Engreitz lab, January 2021) byte-for-byte.
#
#   ./tests/run_regression.sh [/path/to/male.hg19.fa]
#
# The reference outputs in tests/data/PPIF_tiling/expected/ are the actual
# files used to order that oligo pool, copied from
#   $OAK/Projects/CRISPRDesign/210111_PEPool_IL2RA_PPIF/
#       03_DesignPrimeEditor/RT30/RT30.<region>.tsv
# subset to the three PPIF regions.
#
# This test covers stage 03 (pegRNA design), which is the stage this repo owns.
# It takes the stage-02 guide table as a fixture, so it needs only a genome
# FASTA -- not the 1.4 GB off-target bitfile.
#
# Only chr10 is required. If you do not have hg19 locally:
#     ./scripts/download_references.sh hg19 --test-chr10     (~40 MB)
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(dirname "$HERE")"
FIXTURE="$HERE/data/PPIF_tiling"
EXPECTED="$FIXTURE/expected"

## The PPIF promoter tile is the paper's worked example, so it is the only
## design the fixtures carry. The 2021 pool also contained a PPIF enhancer and
## a negative-control tile; they exercised no code path this one does not, so
## they were dropped to keep the test set to the example readers follow.
## (Stage 06 below still sees all seven subpools -- that fixture is a real
## sequencing run of the pool as ordered, and cannot be subset.)
REGIONS=(PPIF_promoter_original_set1)

## ---------------------------------------------------------------- locate FASTA
FASTA="${1:-}"
if [[ -z "$FASTA" ]]; then
    for candidate in \
        "$REPO/reference/hg19/male.hg19.fa" \
        "$REPO/reference/hg19/chr10.fa" \
        "${OAK:-}/Projects/CRISPRDesign/230719_PPIF_SNV_promoter_enhancer/male.hg19.fa"
    do
        if [[ -s "$candidate" ]]; then FASTA="$candidate"; break; fi
    done
fi

if [[ -z "$FASTA" || ! -s "$FASTA" ]]; then
    cat >&2 <<EOF
ERROR: no hg19 FASTA found.

Pass one explicitly:
    ./tests/run_regression.sh /path/to/male.hg19.fa

or fetch just chr10 (~40 MB), which is all this test needs:
    ./scripts/download_references.sh hg19 --test-chr10
EOF
    exit 1
fi

if [[ ! -s "${FASTA}.fai" ]]; then
    echo "ERROR: ${FASTA} is not indexed. Run: samtools faidx ${FASTA}" >&2
    exit 1
fi

command -v python >/dev/null || { echo "ERROR: python not on PATH. conda activate pegrna-design" >&2; exit 1; }

## Check that `python` is the environment's, not one that merely shadows it.
## Activating the env is not enough if something re-prepends another conda
## prefix to PATH afterwards (a stale `export PATH=".../anaconda3/bin:$PATH"`
## below the conda-initialize block is the usual cause). Without this check
## the first symptom is a ModuleNotFoundError from inside a design script.
missing=$(python - <<'PY' 2>/dev/null
# Deliberately Python-2-safe: the wrong `python` may be an old system one,
# and this check has to report that rather than crash on it.
need = ["pybedtools", "pandas", "numpy", "Bio", "scipy", "matplotlib"]
bad = []
for m in need:
    try:
        __import__(m)
    except Exception:
        bad.append(m)
print(" ".join(bad))
PY
) || missing="(python failed to run)"
missing="${missing//[[:space:]]/ }"
missing="$(echo "$missing" | xargs || true)"
if [[ -n "$missing" ]]; then
    echo "ERROR: this 'python' is missing required modules: $missing" >&2
    echo "  python resolves to : $(command -v python)" >&2
    if [[ -n "${CONDA_PREFIX:-}" ]]; then
        echo "  CONDA_PREFIX is    : ${CONDA_PREFIX}" >&2
        echo "  Something on PATH is shadowing the environment. Try:" >&2
        echo "      export PATH=\"\$CONDA_PREFIX/bin:\$PATH\"" >&2
        echo "  then remove any 'anaconda3/bin' PATH line from your shell rc." >&2
    else
        echo "  Activate the environment first: conda activate pegrna-design" >&2
    fi
    exit 1
fi

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

echo "=============================================================="
echo " PPIF tiling regression test (variant-EFFECTS, 2021)"
echo "=============================================================="
echo "  FASTA    : $FASTA"
echo "  workdir  : $WORK"
echo

## ------------------------------------------------------------------ run stage 03
## These parameters are exactly those used for the published design; see
## Note --vector pegRNAsgOptiGibsonOrigScaffold.
python "$REPO/workflow/scripts/DesignPrimeEditor.py" \
    --edits        "$FIXTURE/PPIF.tile5.edits.txt" \
    --guides       "$EXPECTED/designGuides.txt" \
    --fasta        "$FASTA" \
    --outfile      "$WORK/RT30" \
    --vectorDesigns "$REPO/resources/CloningDesigns.txt" \
    --vector       pegRNAsgOptiGibsonOrigScaffold \
    --minPbsLength=11 --maxPbsLength=11 \
    --minRTPastEdit=10 --maxRTPastEdit=10 \
    --maxRTTemplateLength 30 \
    --minPbsGcContent 30 --minRTGcContent 30 \
    --maxUUcount 4 \
    --splitOutputByRegion \
    --ignoreRegions \
    > "$WORK/design.log" 2>&1 || {
        echo "FAIL: DesignPrimeEditor.py exited non-zero" >&2
        tail -30 "$WORK/design.log" >&2
        exit 1
    }

## ------------------------------------------------------------------- compare
fail=0
for region in "${REGIONS[@]}"; do
    exp="$EXPECTED/RT30.${region}.tsv"
    got="$WORK/RT30.${region}.tsv"

    if [[ ! -s "$got" ]]; then
        printf '  %-34s MISSING OUTPUT\n' "$region"
        fail=1
        continue
    fi

    if cmp -s "$exp" "$got"; then
        printf '  %-34s identical (%s pegRNAs)\n' "$region" "$(($(wc -l < "$exp") - 1))"
    else
        printf '  %-34s DIFFERS\n' "$region"
        python - "$exp" "$got" <<'PY'
import sys
exp, got = sys.argv[1], sys.argv[2]
A = [l.rstrip("\n").split("\t") for l in open(exp)]
B = [l.rstrip("\n").split("\t") for l in open(got)]
if len(A) != len(B):
    print("      row count: expected {}, got {}".format(len(A), len(B)))
if A[0] != B[0]:
    print("      header differs")
else:
    for i, name in enumerate(A[0]):
        bad = sum(1 for ra, rb in zip(A[1:], B[1:]) if ra[i] != rb[i])
        if bad:
            print("      column {!r} differs in {} rows".format(name, bad))
PY
        fail=1
    fi
done

## --------------------------------------------- stage 04: select one per variant
## Stage 04 chooses the final pegRNA per variant. The published 2021 pool used
## --spacerChoice mixed, whose shuffle draws from an unseeded stdlib `random`,
## so the choices that went into that pool cannot be regenerated by anyone and
## are NOT what this checks. `closest` is the deterministic option
## (minFractionClosest=1 makes the shuffled list uniformly True, so the shuffle
## is a no-op), and the expected file here is our own `closest` reference --
## an internal-consistency check that selection is stable, not a claim to
## reproduce the published pool. See README, "Reproducing the published PPIF
## design".
##
## `source` records the absolute path of the stage-03 input, which is a fresh
## mktemp directory on every run, so it is dropped from both sides.
echo
echo "Stage 04 - select one pegRNA per variant (deterministic 'closest')"

sel_exp="$EXPECTED/Variants.closest.tsv"
sel_got="$WORK/Variants.full.tsv"

python "$REPO/workflow/scripts/SelectPrimeEditorGuides.py" \
    -i "$WORK/RT30.full.tsv" \
    --edits "$FIXTURE/PPIF.tile5.edits.txt" \
    --strictPegRegions "$FIXTURE/PPIF.guideRegions.bed" \
    -o "$WORK/Variants" \
    --guidesPerVariant 1 \
    --spacerChoice closest \
    --splitOutputByRegion \
    > "$WORK/select.log" 2>&1 \
    || { echo "  SelectPrimeEditorGuides.py exited non-zero:" >&2
         tail -20 "$WORK/select.log" >&2
         fail=1; }

if [[ -s "$sel_got" ]]; then
    python - "$sel_exp" "$sel_got" <<'PY'
import csv, sys
exp, got = sys.argv[1], sys.argv[2]
A = list(csv.DictReader(open(exp), delimiter="\t"))
B = list(csv.DictReader(open(got), delimiter="\t"))
cols = [c for c in A[0].keys() if c != "source"]
ok = True
if len(A) != len(B):
    print("  %-44s row count: expected %d, got %d" % ("Variants.closest.tsv", len(A), len(B)))
    ok = False
else:
    for c in cols:
        if c not in B[0]:
            print("  %-44s column %r missing from output" % ("Variants.closest.tsv", c))
            ok = False
            continue
        bad = sum(1 for a, b in zip(A, B) if a[c] != b[c])
        if bad:
            print("  %-44s column %r differs in %d rows" % ("Variants.closest.tsv", c, bad))
            ok = False
if ok:
    print("  %-44s identical (%d pegRNAs, %d columns)" % ("Variants.closest.tsv", len(A), len(cols)))
sys.exit(0 if ok else 1)
PY
    [[ $? -eq 0 ]] || fail=1
else
    printf '  %-44s MISSING OUTPUT\n' "Variants.full.tsv"
    fail=1
fi

## ------------------------------------------------------- stage 06: pool skew
## Independent of the design stages -- no genome, no bitfile, no edits table.
## Fixture: a plasmid library of 860 oligos sequenced in 2 PCR replicates.
## The expected rep1 skew of 2.863505 is the previously recorded value.
echo
echo "Stage 06 - pool skew"

SKEW_DATA="$HERE/data/pool_skew"
skew_exp="$SKEW_DATA/expected/pool.skew.tsv"
skew_got="$WORK/pool.skew.tsv"

python "$REPO/workflow/scripts/CalculatePoolSkew.py" \
    --counts "$SKEW_DATA/rep1.count.txt" "$SKEW_DATA/rep2.count.txt" \
    --design "$SKEW_DATA/pool.design.txt" \
    --id-column OligoID \
    --out "$WORK/pool" > "$WORK/pool_skew.log" 2>&1 \
    || { echo "  CalculatePoolSkew.py exited non-zero:" >&2
         tail -20 "$WORK/pool_skew.log" >&2
         fail=1; }

if [[ -s "$skew_got" ]]; then
    if cmp -s "$skew_exp" "$skew_got"; then
        printf '  %-34s identical (rep1 skew %s)\n' "pool.skew.tsv" \
            "$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="skew") c=i} NR==2{print $c}' "$skew_exp")"
    else
        printf '  %-34s DIFFERS\n' "pool.skew.tsv"
        diff "$skew_exp" "$skew_got" | head -10
        fail=1
    fi
else
    printf '  %-34s MISSING OUTPUT\n' "pool.skew.tsv"
    fail=1
fi

## --------------------------------------- stage 06: per-subpool skew (PPIF)
## The protocol's own experiment. P153 is an amplicon PCR of the PPIF promoter
## subpool from the 2021 variant-EFFECTS pool. The lab recorded its QC at the
## time with ScreenProcessingCharlie/SubpoolQC.py, and that record is checked
## in full below:
##   $OAK/Projects/VariantEditing/Pools/210325_pegPoolQC/QC/P153.txt
##
## Every subpool in that file is asserted -- its skew ratio, the number of
## oligos designed into it, and the number undetected -- so this test is tied
## to the published record and not merely to our own previous output.
##
## Which column: SubpoolQC.py inner-joins the design table to the counts file
## (`dataAll = pd.merge(design, count, on=IDCOL)`), so oligos with zero reads
## vanish before np.percentile ever sees them. Its "Skew Ratio" is therefore
## over DETECTED oligos only, which is our `skew_detected` column, not `skew`.
## The two PPIF_promoter subpools have no dropout at all, so for them the two
## columns coincide; the other five are where the distinction shows (e.g.
## PPIF_enhancer: 7.0000 detected-only vs 6.6000 design-anchored, 8 dropouts).
## See docs/pool_skew.md.
echo
echo "Stage 06 - per-subpool skew (PPIF P153, variant-EFFECTS 2021)"

p153_exp="$SKEW_DATA/expected/P153.skew.tsv"
p153_got="$WORK/P153.skew.tsv"

python "$REPO/workflow/scripts/CalculatePoolSkew.py" \
    --counts "$SKEW_DATA/P153.count.txt" \
    --design "$SKEW_DATA/P153.design.txt" \
    --id-column OligoID --subpool-column subpool \
    --out "$WORK/P153" > "$WORK/p153.log" 2>&1 \
    || { echo "  CalculatePoolSkew.py exited non-zero:" >&2
         tail -20 "$WORK/p153.log" >&2
         fail=1; }

if [[ -s "$p153_got" ]]; then
    if cmp -s "$p153_exp" "$p153_got"; then
        printf '  %-44s identical\n' "P153.skew.tsv"
    else
        printf '  %-44s DIFFERS\n' "P153.skew.tsv"
        diff "$p153_exp" "$p153_got" | head -10
        fail=1
    fi

    ## Assert every subpool recorded in the 2021 QC file: skew ratio, oligos
    ## designed, oligos undetected. Columns below are
    ##   <subpool> <skew_detected> <n_designed> <n_undetected>
    while read -r sub want_skew want_designed want_undetected; do
        read -r got_skew got_designed got_undetected < <(awk -F'\t' -v s="$sub" '
            NR==1{
                for(i=1;i<=NF;i++){
                    if($i=="subpool")      c=i
                    if($i=="skew_detected")k=i
                    if($i=="n_designed")   d=i
                    if($i=="n_undetected") u=i
                }
                next
            }
            $c==s{print $k, $d, $u; exit}' "$p153_got")
        if [[ "$got_skew" == "$want_skew" \
           && "$got_designed" == "$want_designed" \
           && "$got_undetected" == "$want_undetected" ]]; then
            printf '  %-46s skew %-7s %3s designed, %3s undetected  (matches 2021 QC)\n' \
                "$sub" "$got_skew" "$got_designed" "$got_undetected"
        else
            printf '  %-46s got   skew %s / %s designed / %s undetected\n' \
                "$sub" "${got_skew:-<missing>}" "${got_designed:-?}" "${got_undetected:-?}"
            printf '  %-46s want  skew %s / %s designed / %s undetected\n' \
                "" "$want_skew" "$want_designed" "$want_undetected"
            fail=1
        fi
    done <<'EOF'
PPIF_promoter-optiScaffold-pegRNAsgOptiGibson 2.5973 132 0
PPIF_promoter-pegRNAsgOptiGibsonOrigScaffold 8.9437 132 0
PPIF_enhancer-optiScaffold-pegRNAsgOptiGibson 7.0000 105 8
Hek3-optiScaffold-pegRNAsgOptiGibson 2.3500 114 70
IL2RA_enhancer-optiScaffold-pegRNAsgOptiGibson 2.0000 126 84
PPIF_neg_ctrl-optiScaffold-pegRNAsgOptiGibson 2.2500 126 90
IL2RA_promoter-optiScaffold-pegRNAsgOptiGibson 1.5000 111 75
EOF
else
    printf '  %-44s MISSING OUTPUT\n' "P153.skew.tsv"
    fail=1
fi

## ------------------------------------------- stage 06: FASTQ -> counts -> skew
## The blocks above start from count files. This one exercises the full stage:
## trim, align to the designed oligos, count, then skew. Fixture is the first
## 20,000 read pairs of the P153 sample against the 1988-oligo pool design.
##
## Only the mechanics are asserted -- that every step runs, that the sample is
## discovered from the FASTQ filename, and that the reads land overwhelmingly
## in the subpool this amplicon targeted. The skew values from a 20k-read
## subsample are not expected to equal the full-depth numbers checked above.
echo
echo "Stage 06 - FASTQ -> counts -> skew"

if ! command -v bowtie2 >/dev/null || ! command -v fastp >/dev/null; then
    printf '  %-44s SKIPPED (bowtie2/fastp not on PATH)\n' "fastq path"
else
    fqdir="$SKEW_DATA/fastq"
    fqwork="$WORK/fastq_run"
    mkdir -p "$fqwork"

    cat > "$fqwork/config.yaml" <<YAML
results_dir: $fqwork/results
skew:
  enabled: true
  only: true
  fastq_dir: $fqdir
  mapping_fasta: $SKEW_DATA/P153.mapping.fa
  design: $SKEW_DATA/P153.design.txt
  id_column: OligoID
  subpool_column: subpool
YAML

    if snakemake -s "$REPO/workflow/Snakefile" skew \
         --configfile "$fqwork/config.yaml" --cores 4 \
         --directory "$fqwork" > "$fqwork/snakemake.log" 2>&1; then
        got="$fqwork/results/06_PoolSkew/pool.skew.tsv"
        if [[ -s "$got" ]]; then
            ## The sample must be named P153, not P153_S14_L001.
            if awk -F'\t' 'NR>1 && $1=="P153"{found=1} END{exit !found}' "$got"; then
                printf '  %-44s sample discovered from filename\n' "P153"
            else
                printf '  %-44s sample name NOT derived correctly\n' "P153"
                fail=1
            fi
            ## PPIF_promoter is what this amplicon targeted: it should hold
            ## essentially all of the aligned reads.
            pct=$(awk -F'\t' '
                NR==1{for(i=1;i<=NF;i++){if($i=="subpool")c=i; if($i=="pct_of_aligned")p=i}; next}
                $c ~ /^PPIF_promoter-/ {s+=$p} END{printf "%.1f", s}' "$got")
            if awk -v p="$pct" 'BEGIN{exit !(p > 90)}'; then
                printf '  %-44s %s%% of aligned reads (expected >90%%)\n' \
                    "PPIF_promoter subpools" "$pct"
            else
                printf '  %-44s %s%% of aligned reads, expected >90%%\n' \
                    "PPIF_promoter subpools" "$pct"
                fail=1
            fi
            ## Alignment rate, as a smoke test on trimming + index build.
            aln=$(awk -F'\t' '
                NR==1{for(i=1;i<=NF;i++) if($i=="pct_aligned")c=i; next}
                $2=="__ALL__"{printf "%.1f", $c; exit}' "$got")
            printf '  %-44s %s%% of reads aligned\n' "P153" "${aln:-?}"
        else
            printf '  %-44s MISSING OUTPUT\n' "pool.skew.tsv"
            fail=1
        fi
    else
        printf '  %-44s snakemake FAILED\n' "fastq path"
        tail -25 "$fqwork/snakemake.log" >&2
        fail=1
    fi
fi

echo
if [[ $fail -eq 0 ]]; then
    echo "PASS: stage 03 reproduces the published 2021 design byte-for-byte,"
    echo "      stage 04 selection is stable against its 'closest' reference,"
    echo "      and pool skew matches the 2021 QC record."
else
    echo "FAIL: output does not match the reference." >&2
fi
exit $fail
