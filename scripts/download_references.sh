#!/usr/bin/env bash
#
# Fetch the reference data the pegRNA design pipeline needs.
#
#   ./scripts/download_references.sh hg19        # default
#   ./scripts/download_references.sh mm9
#   REFDIR=/path/to/refs ./scripts/download_references.sh hg19
#
# Downloads are skipped if the target already exists, so this is safe to re-run.
#
# Sizes (hg19): genome FASTA ~900 MB compressed / ~3.1 GB unpacked,
#               off-target bitfile ~1.4 GB. Budget ~5 GB of free space.
#
set -euo pipefail

BUILD="${1:-hg19}"
MODE="${2:-full}"
REFDIR="${REFDIR:-reference}"
DEST="${REFDIR}/${BUILD}"

log()  { printf '[refs] %s\n' "$*"; }
die()  { printf '[refs] ERROR: %s\n' "$*" >&2; exit 1; }

have() { command -v "$1" >/dev/null 2>&1; }

fetch() {
    # fetch <url> <destination>
    local url="$1" dest="$2"
    if [[ -s "$dest" ]]; then
        log "already present, skipping: $dest"
        return 0
    fi
    log "downloading $(basename "$dest")"
    mkdir -p "$(dirname "$dest")"
    # Download to a temporary name so an interrupted run never leaves a
    # truncated file that a later run would treat as complete.
    if have curl; then
        curl -fSL --retry 3 -o "${dest}.part" "$url"
    elif have wget; then
        wget -q --show-progress --tries=3 -O "${dest}.part" "$url"
    else
        die "neither curl nor wget is available"
    fi
    mv "${dest}.part" "$dest"
}

for tool in samtools; do
    have "$tool" || die "'$tool' not found. Activate the environment first:
    conda activate pegrna-design"
done

case "$BUILD" in
  hg19|mm9) ;;
  *) die "unsupported build '$BUILD' (expected hg19 or mm9: the off-target
    bitfile used by stage 02 exists only for those builds)" ;;
esac

mkdir -p "$DEST"
log "reference directory: $DEST"

UCSC="https://hgdownload.soe.ucsc.edu/goldenPath/${BUILD}/bigZips"

###############################################################################
## 0. Test mode: chr10 only, which is all the PPIF regression test needs.
###############################################################################
if [[ "$MODE" == "--test-chr10" ]]; then
    [[ "$BUILD" == "hg19" ]] || die "--test-chr10 only applies to hg19"
    CHR="${DEST}/chr10.fa"
    fetch "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr10.fa.gz" \
          "${CHR}.gz"
    if [[ ! -s "$CHR" ]]; then
        log "decompressing chr10.fa.gz"
        gunzip -c "${CHR}.gz" > "${CHR}.part"
        mv "${CHR}.part" "$CHR"
    fi
    [[ -s "${CHR}.fai" ]] || { log "indexing chr10.fa"; samtools faidx "$CHR"; }
    # chrom.sizes must match the FASTA actually in use: bedtools takes its sort
    # order from it, so a genome-wide sizes file against a chr10-only FASTA
    # would order records by chromosomes that are not there.
    CHRSIZES="${DEST}/hg19.chrom.sizes"
    if [[ ! -s "$CHRSIZES" ]]; then
        log "writing $(basename "$CHRSIZES") from the chr10 index"
        cut -f1,2 "${CHR}.fai" > "$CHRSIZES"
    fi
    log "chr10-only reference ready: $CHR"
    log "sizes: $CHRSIZES"
    log "run the regression test with:  ./tests/run_regression.sh $CHR"
    exit 0
fi

###############################################################################
## 1. Genome FASTA + index
###############################################################################

if [[ "$BUILD" == "hg19" ]]; then
    # The published variant-EFFECTS designs used the male hg19 assembly
    # (chrY present, no chrM haplotypes). Keep that exact assembly so guide
    # coordinates and off-target counts stay comparable.
    FASTA="${DEST}/male.hg19.fa"
    fetch "${UCSC}/male.hg19.fa.gz" "${FASTA}.gz"
else
    FASTA="${DEST}/${BUILD}.fa"
    fetch "${UCSC}/${BUILD}.fa.gz" "${FASTA}.gz"
fi

if [[ ! -s "$FASTA" ]]; then
    log "decompressing $(basename "${FASTA}.gz") (this takes a few minutes)"
    gunzip -c "${FASTA}.gz" > "${FASTA}.part"
    mv "${FASTA}.part" "$FASTA"
fi

if [[ ! -s "${FASTA}.fai" ]]; then
    log "indexing $(basename "$FASTA")"
    samtools faidx "$FASTA"
fi

###############################################################################
## 2. Chromosome sizes
###############################################################################
SIZES="${DEST}/${BUILD}.chrom.sizes"
if [[ ! -s "$SIZES" ]]; then
    # Derive from the .fai rather than downloading, so the sizes file always
    # matches the FASTA actually in use. bedtools uses this for sort order.
    log "writing $(basename "$SIZES") from the FASTA index"
    cut -f1,2 "${FASTA}.fai" > "$SIZES"
fi

###############################################################################
## 3. Designer-specific references
###############################################################################
cat <<EOF

[refs] Done with the genome for ${BUILD}:
         FASTA  : ${FASTA}
         index  : ${FASTA}.fai
         sizes  : ${SIZES}

EOF

if [[ "$BUILD" == "hg19" ]]; then BITFILE="hg19.CRISPR.bit"; else BITFILE="mm9.CRISPR.sorted.bit"; fi

cat <<EOF
[refs] STILL REQUIRED -- too large to script. For non-Engreitz Lab users,
       large input files can be downloaded here:

         https://drive.google.com/drive/folders/1F5-v0KopsE7hshjwMbHEryXd2wkDdR2Q

         hg19.CRISPR.bit         Custom bit-compressed index for off-target
                                 scoring for hg19
         mm9.CRISPR.sorted.bit   Custom bit-compressed index for off-target
                                 scoring for mm9
         filteredGuides.210615Combined.bed.gz
                                 Pre-designed and pre-scored gRNAs in a large
                                 number of regions in the human genome (hg19),
                                 including all gene promoters, GATA1 and MYC
                                 loci, and others.
         regions.210615Combined.bed
                                 Regions corresponding to the gRNAs above.

       Required for ${BUILD}:
         ${DEST}/${BITFILE}

       The last two are optional: set predesigned_guides in the config to
       reuse them, or leave it {} to re-score everything.

EOF

log "update the paths under 'references:' in your config file to match."
