###########################################################################
## STAR Protocols: designing a pooled pegRNA library for a prime-editing
## variant screen
##
## Worked example: tiling mutagenesis of the PPIF promoter (chr10), the
## design used in the variant-EFFECTS screen.
##
## This log file lists the commands that need to be modified for a new
## project, and is meant to be run by copy/pasting each block sequentially
## into your shell.
##
## Each block below is numbered to match a step in the protocol text.
###########################################################################


###########################################################################
## STEP 1 - install the pipeline and fetch the reference data
###########################################################################
# >>> SCREENSHOT 1 >>>
# clone repository, build and activate env
git clone https://github.com/EngreitzLab/pegRNA-design-pipeline.git
cd pegRNA-design-pipeline
conda env create -f workflow/envs/pegrna-design.yml
conda activate pegrna-design

# fetch the genome. --test-chr10 gets chr10 only (41 MB), which is all the
# PPIF example needs; drop it to fetch the whole of hg19 (900 MB).
./scripts/download_references.sh hg19 --test-chr10

# the off-target index is too large to script: download hg19.CRISPR.bit
# from the Drive folder linked in the README and put it here
ls reference/hg19/hg19.CRISPR.bit

# check the install: redesigns the PPIF pegRNAs and compares them to the
# published output
./tests/run_regression.sh reference/hg19/chr10.fa

# start a config for this project
cp config/config.yaml config/my_project.yaml
# <<< SCREENSHOT 1 <<<


###########################################################################
## STEP 2 - choose the regions to target and enumerate the edits
##
## Stage 01 is project-specific and sits outside the workflow. It produces
## the pipeline's two inputs: a BED of regions to find spacers in, and a
## table of the edits to install. See docs/stage01_choose_regions.md.
###########################################################################
# >>> SCREENSHOT 2 >>>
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
# <<< SCREENSHOT 2 <<<


###########################################################################
## STEP 3 - design pegRNAs
##
## Stage 02 finds and scores spacers; stage 03 builds a pegRNA for every
## edit from every usable spacer. The design parameters that used to be
## command-line flags now live in the config file, so that the exact
## parameters of a design are recorded with it.
###########################################################################
# >>> SCREENSHOT 3 >>>
# in config/my_project.yaml:
#
#   regions: PPIF.guideRegions.bed
#   edits:   PPIF.tile5.edits.txt
#
#   pegrna:
#     vector: pegRNAsgOptiGibsonOrigScaffold
#     vector_designs: resources/CloningDesigns.txt
#     minPbsLength: 11            # primer binding site
#     maxPbsLength: 11
#     minPbsGcContent: 30
#     minRTPastEdit: 10           # reverse transcriptase template
#     maxRTPastEdit: 10
#     maxRTTemplateLength: 30
#     minRTGcContent: 30
#     maxUUcount: 4               # Pol III termination risk
#     ignoreRegions: true

# dry run first: prints the jobs without running them
snakemake --configfile config/my_project.yaml -n

# design and score the spacers, then build the pegRNAs
snakemake --configfile config/my_project.yaml --cores 8 pegrnas
# <<< SCREENSHOT 3 <<<


###########################################################################
## STEP 4 - select one pegRNA per variant
##
## Stage 03 designs every viable pegRNA; stage 04 picks the one to order.
###########################################################################
# >>> SCREENSHOT 4 >>>
# in config/my_project.yaml:
#
#   select:
#     enabled: true
#     guidesPerVariant: 1
#     spacerChoice: closest       # nearest spacer; deterministic
#     splitOutputByRegion: true
#     strictPegRegions: PPIF.guideRegions.bed

snakemake --configfile config/my_project.yaml --cores 8 select

# the chosen pegRNAs, in readable columns:
head results/04_SelectPegRNAs/Variants.core.tsv
# <<< SCREENSHOT 4 <<<


###########################################################################
## STEP 5 - combine subpools into one oligo order
###########################################################################
# >>> SCREENSHOT 5 >>>
# in config/my_project.yaml:
#
#   pools:
#     enabled: true
#     config: config/CombinePoolsConfig.txt
#     fill_to_oligo_pool_size: 7500     # smallest Agilent pool

snakemake --configfile config/my_project.yaml --cores 8 pools

# what you send to the synthesis vendor:
head results/05_CombinePools/pool.SequencesToOrder.txt
# <<< SCREENSHOT 5 <<<


###########################################################################
## STEP 6 (optional) - pool skew QC, after synthesis and sequencing
##
## Run this once the library has been cloned and sequenced. It needs no
## genome and no edits table: skew: {only: true} loads stage 06 alone.
###########################################################################
# >>> SCREENSHOT 6 >>>
# in config/my_skew.yaml:
#
#   skew:
#     enabled: true
#     only: true
#     fastq_dir: data/fastq
#     mapping_fasta: results/05_CombinePools/pool.mapping.fa
#     design: results/05_CombinePools/pool.design.txt
#     subpool_column: subpool

snakemake --configfile config/my_skew.yaml --cores 4 skew

# skew ratio = 90th percentile count / 10th percentile count,
# one row per subpool. Below ~10 is the usual rule of thumb.
cat results/06_PoolSkew/pool.skew.tsv
# <<< SCREENSHOT 6 <<<
