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
