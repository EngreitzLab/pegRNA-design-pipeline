SIZES=reference/hg19/hg19.chrom.sizes
FASTA=reference/hg19/chr10.fa

# regions for spacer design: the amplicon, padded by 500 bp
bedtools slop -b 500 -g $SIZES -i amplicons.bed \
  | bedtools sort -i stdin | bedtools merge -i stdin -c 4 -o first \
  > PPIF.guideRegions.bed

# the edits: walk the region in 5 bp tiles, replacing each tile with 3 of
# 12 fixed substitutions
SUBS="AACCC,AGCCA,CAGTC,CCCTT,CGCCG,CTCAG,GAGGC,GCAGC,GGGAA,GTGCA,TCGGT,TTGGG"
python workflow/scripts/CreateVariantTable.py \
  --input       editRegions.bed \
  --genomeFasta $FASTA \
  --output      PPIF.tile5.edits.txt \
  --window 5 --offset 5 \
  --substitute "$SUBS" --substituteN 3

# WARNING: --substituteN draws substitutions with an unseeded RNG, so this
# table cannot be regenerated. Keep it as a primary artifact.
